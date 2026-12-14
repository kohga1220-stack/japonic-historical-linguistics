"""第3フェーズ 09: BEAST2 の 2 チェーンの収束診断と樹の要約。

入力 (1 解析 = 1 XML につき 2 チェーン以上)
  --chains DIR1 DIR2 ...  各チェーンの出力フォルダ (<name>.log と <name>.trees を含む)
  --name   NAME           ファイル名の基部 (XML 名から .xml を除いたもの)
  --burnin 0.1            各チェーン先頭から捨てる割合
  --ref NAME=PATH ...     RF 比較の参照樹 (Newick)。既定は第1フェーズの NJ 樹

出力 results/phase3/<tag>/eval/<name>/
  ess.csv            パラメータ別 ESS (チェーン別・結合)。ESS は Tracer と同じ自己相関時間の推定
                     (隣接ラグ対の自己相関和が負になる直前で打ち切る初期正値列)
  clade_compare.csv  クレード事後確率のチェーン別値と差 (いずれかのチェーンで 0.01 以上のクレード)
  mcc.tre            MCC 樹 (結合サンプル中でクレード事後確率の対数和が最大の樹)。
                     節の高さ = そのクレードを含む樹での高さの中央値、[&posterior=..] 付き
  rf.csv             MCC 樹と参照樹の Robinson–Foulds 距離 (無根 split、共通タクソン)
  summary.json       最小 ESS (とそのパラメータ)、クレード差の最大値と平均 (ASDSF, 0.1 以上のクレード)、
                     判定 (ESS >= 200 かつ 最大差 <= 0.1 → pass)
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from phase3_common import (Node, clades, node_heights, parse_newick, read_beast_trees, rel, rf,  # noqa: E402
                           to_newick)

ROOT = Path(__file__).resolve().parents[1]
ESS_MIN, PSRF_MAX, CLADE_DIFF_MAX = 200.0, 1.05, 0.1


def psrf(chains: list[np.ndarray]) -> float:
    """Gelman-Rubin R-hat (PSRF)。2チェーン未満・定数列・標本不足は nan。"""
    m = len(chains)
    if m < 2:
        return float("nan")
    n = min(len(c) for c in chains)
    if n < 4:
        return float("nan")
    arr = np.vstack([np.asarray(c[:n], dtype=float) for c in chains])
    if np.allclose(arr, arr[0, 0]):
        return float("nan")
    w = float(np.mean(np.var(arr, axis=1, ddof=1)))
    if w <= 0.0:
        return float("nan")
    b = float(n * np.var(np.mean(arr, axis=1), ddof=1))
    v_hat = ((n - 1.0) / n) * w + (1.0 / n) * b
    return float(math.sqrt(max(v_hat / w, 0.0)))


def compare_prior_posterior(prior_df: pd.DataFrame, post_df: pd.DataFrame) -> pd.DataFrame:
    """共通連続パラメータの prior vs posterior 比較表を生成する。"""
    common = [c for c in post_df.columns if c != "Sample" and c in prior_df.columns]
    rows = []
    for p in common:
        pr = prior_df[p].dropna().to_numpy(dtype=float)
        po = post_df[p].dropna().to_numpy(dtype=float)
        if len(pr) < 4 or len(po) < 4:
            continue
        if np.allclose(pr, pr[0]) and np.allclose(po, po[0]):
            continue
        pr_med, pr_lo, pr_hi = float(np.median(pr)), float(np.quantile(pr, 0.025)), float(np.quantile(pr, 0.975))
        po_med, po_lo, po_hi = float(np.median(po)), float(np.quantile(po, 0.025)), float(np.quantile(po, 0.975))
        pr_w = pr_hi - pr_lo
        po_w = po_hi - po_lo
        shrink = round(1.0 - po_w / pr_w, 4) if pr_w > 0 else float("nan")
        inter = max(0.0, min(pr_hi, po_hi) - max(pr_lo, po_lo))
        union = max(pr_hi, po_hi) - min(pr_lo, po_lo)
        overlap = round(inter / union, 4) if union > 0 else float("nan")
        rows.append({
            "parameter": p,
            "prior_median": round(pr_med, 6), "prior_q025": round(pr_lo, 6), "prior_q975": round(pr_hi, 6),
            "post_median": round(po_med, 6), "post_q025": round(po_lo, 6), "post_q975": round(po_hi, 6),
            "prior_width95": round(pr_w, 6), "post_width95": round(po_w, 6),
            "width_shrinkage": shrink, "interval_overlap": overlap,
        })
    return pd.DataFrame(rows)


def ess(x: np.ndarray) -> float:
    """Tracer 方式の ESS (サンプル数単位)。定数列は nan。"""
    x = np.asarray(x, dtype=float)
    n = len(x)
    if n < 4 or np.allclose(x, x[0]):
        return float("nan")
    x = x - x.mean()
    max_lag = min(n - 1, 2000)
    f = np.fft.rfft(x, n=2 * n)
    acov = np.fft.irfft(f * np.conj(f))[:max_lag + 1] / n
    rho = acov / acov[0]
    s = 0.0
    for lag in range(1, max_lag, 2):
        pair = rho[lag] + rho[lag + 1]
        if pair < 0:
            break
        s += pair
    act = 1 + 2 * s if s > 0 else 1.0
    # 上の和は (rho1+rho2)+(rho3+rho4)+... 。ACT = 1 + 2 Σ rho_k
    return float(n / act)


def read_log(path: Path, burnin: float) -> pd.DataFrame:
    d = pd.read_csv(path, sep="\t", comment="#")
    return d.iloc[int(len(d) * burnin):].reset_index(drop=True)


def tree_sample(path: Path, burnin: float) -> list[Node]:
    nws = read_beast_trees(path)
    return [parse_newick(s) for s in nws[int(len(nws) * burnin):]]


def clade_heights(t: Node) -> dict[frozenset, float]:
    h = node_heights(t)
    out = {}

    def rec(x) -> frozenset:
        if not x.children:
            s = frozenset([x.name])
        else:
            s = frozenset().union(*[rec(c) for c in x.children])
        out[s] = h[id(x)]
        return s
    rec(t)
    return out


def mcc(trees: list[Node]) -> tuple[Node, dict, int]:
    taxa = sorted(trees[0].leaves())
    allt = frozenset(taxa)
    cs = [clades(t, taxa) for t in trees]
    freq = Counter(c for s in cs for c in s)
    n = len(trees)
    scores = [math.fsum(math.log(freq[c] / n) for c in s) for s in cs]  # fsum: 和の順序に依存しない
    best = int(np.argmax(scores))
    heights = defaultdict(list)
    for t in trees:
        for c, h in clade_heights(t).items():
            heights[c].append(h)
    tgt = trees[best]

    def rebuild(x: Node) -> tuple[Node, frozenset]:
        y = Node(x.name)
        if not x.children:
            s = frozenset([x.name])
        else:
            kids = [rebuild(c) for c in x.children]
            for k, _ in kids:
                k.parent = y
                y.children.append(k)
            s = frozenset().union(*[ks for _, ks in kids])
        y.attrs["height"] = float(np.median(heights[s])) if heights[s] else 0.0
        if y.children:
            y.attrs["posterior"] = 1.0 if s == allt else freq[s] / n
        return y, s
    root, _ = rebuild(tgt)
    for x in root.iter():
        if x.parent is not None:
            x.length = max(x.parent.attrs["height"] - x.attrs["height"], 0.0)
    return root, {c: freq[c] / n for c in freq}, best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chains", nargs="+", type=Path, required=True)
    ap.add_argument("--name", required=True)
    ap.add_argument("--burnin", type=float, default=0.1)
    ap.add_argument("--ref", nargs="*", default=[f"nj_phase1={ROOT / 'results/language_tree/nj_tree.nwk'}"])
    ap.add_argument("--prior-log", type=Path, default=None, help="prior-only の .log (指定時は prior_vs_posterior.csv を出力)")
    ap.add_argument("--prereg", type=Path, default=None, help="事前登録 JSON (docs/phase3_repilot_preregistration.json)")
    ap.add_argument("--chain-length", type=int, default=None, help="外挿計算用の実チェーン長 (未指定時はログ最終 Sample)")
    ap.add_argument("--tag", default="main_seed42")
    args = ap.parse_args()
    out = ROOT / "results" / "phase3" / args.tag / "eval" / args.name
    out.mkdir(parents=True, exist_ok=True)

    logs = [read_log(c / f"{args.name}.log", args.burnin) for c in args.chains]
    # 全トレース監査 (burn-in 前の若い山 TreeHeight < 2500 BP の最終出現点・burn-in 余裕幅・4分位推移)
    trace_audit_rows = []
    for idx_c, c in enumerate(args.chains):
        raw_df = pd.read_csv(c / f"{args.name}.log", sep="\t", comment="#")
        max_s = int(raw_df["Sample"].max()) if "Sample" in raw_df.columns else len(raw_df)
        burnin_cut = int(max_s * args.burnin)
        th_c = next((col for col in raw_df.columns if "treeheight" in col.lower()), None)
        last_young = None
        margin = None
        post_young_frac = None
        if th_c is not None and "Sample" in raw_df.columns:
            ymask = raw_df[th_c] < 2500.0
            if ymask.any():
                last_young = int(raw_df.loc[ymask, "Sample"].max())
                margin = burnin_cut - last_young
            post_sub = raw_df[raw_df["Sample"] >= burnin_cut]
            post_young_frac = float((post_sub[th_c] < 2500.0).mean()) if len(post_sub) else None
        q_n = len(raw_df)
        q_ll = [round(float(raw_df["likelihood"].iloc[int(q_n * a):int(q_n * b)].mean()), 2)
                for a, b in ((0.0, 0.25), (0.25, 0.5), (0.5, 0.75), (0.75, 1.0))] if "likelihood" in raw_df.columns else []
        trace_audit_rows.append({
            "chain_index": idx_c + 1,
            "chain_dir": c.name,
            "max_sample": max_s,
            "burnin_cutoff_sample": burnin_cut,
            "last_young_mode_sample_TH_lt_2500": last_young,
            "margin_to_burnin_steps": margin,
            "post_burnin_young_frac": round(post_young_frac, 6) if post_young_frac is not None else None,
            "likelihood_q1_mean": q_ll[0] if len(q_ll) == 4 else None,
            "likelihood_q2_mean": q_ll[1] if len(q_ll) == 4 else None,
            "likelihood_q3_mean": q_ll[2] if len(q_ll) == 4 else None,
            "likelihood_q4_mean": q_ll[3] if len(q_ll) == 4 else None,
        })
    pd.DataFrame(trace_audit_rows).to_csv(out / "chain_trace_audit.csv", index=False)
    params = [c for c in logs[0].columns if c != "Sample" and all(c in d for d in logs)]
    rows = []
    for p in params:
        r = {"parameter": p}
        arrs = [d[p].to_numpy(dtype=float) for d in logs]
        for i, arr in enumerate(arrs):
            r[f"ess_chain{i + 1}"] = ess(arr)
            r[f"mean_chain{i + 1}"] = float(np.mean(arr))
        r["ess_combined"] = float(np.nansum([r[f"ess_chain{i + 1}"] for i in range(len(logs))]))
        r["psrf"] = psrf(arrs)
        rows.append(r)
    E = pd.DataFrame(rows)
    E.to_csv(out / "ess.csv", index=False)
    ess_cols = [c for c in E.columns if c.startswith("ess_chain")]
    per_chain_min = E[ess_cols].min(axis=1)
    min_idx = int(per_chain_min.idxmin())
    psrf_valid = E["psrf"].dropna()
    max_psrf = float(psrf_valid.max()) if len(psrf_valid) else None
    max_psrf_param = str(E.loc[psrf_valid.idxmax(), "parameter"]) if len(psrf_valid) else None

    prior_cmp_summary = None
    pvp = None
    if args.prior_log is not None and args.prior_log.exists():
        prior_df = read_log(args.prior_log, args.burnin)
        post_comb = pd.concat(logs, ignore_index=True)
        pvp = compare_prior_posterior(prior_df, post_comb)
        pvp.to_csv(out / "prior_vs_posterior.csv", index=False)
        prior_cmp_summary = {
            "prior_log": rel(args.prior_log),
            "n_params_compared": int(len(pvp)),
            "treeheight": pvp[pvp["parameter"].str.lower().str.contains("treeheight")].to_dict(orient="records"),
        }

    samples = [tree_sample(c / f"{args.name}.trees", args.burnin) for c in args.chains]
    taxa = sorted(samples[0][0].leaves())
    freqs = []
    for trees in samples:
        cnt = Counter(c for t in trees for c in clades(t, taxa))
        freqs.append({c: v / len(trees) for c, v in cnt.items()})
    allc = set().union(*freqs)
    crow = []
    for c in allc:
        f = [fr.get(c, 0.0) for fr in freqs]
        if max(f) >= 0.01:
            crow.append({"clade": ";".join(sorted(c)), "size": len(c), **{f"p_chain{i + 1}": v for i, v in enumerate(f)},
                         "max_diff": max(f) - min(f)})
    C = pd.DataFrame(crow).sort_values(["max_diff", "size", "clade"], ascending=[False, True, True])
    C.to_csv(out / "clade_compare.csv", index=False)
    big = C[C[[c for c in C.columns if c.startswith("p_chain")]].max(axis=1) >= 0.1]

    combined = [t for s in samples for t in s]
    tree, post, best = mcc(combined)
    (out / "mcc.tre").write_text(to_newick(tree, attrs=True) + "\n")

    rf_rows = []
    for spec in args.ref or []:
        nm, path = spec.split("=", 1)
        if Path(path).exists():
            ref = parse_newick(Path(path).read_text())
            rf_rows.append({"reference": nm, "path": rel(path), **rf(tree, ref)})
    pd.DataFrame(rf_rows).to_csv(out / "rf.csv", index=False)

    max_diff = float(C.max_diff.max()) if len(C) else 0.0
    psrf_ok = (max_psrf is None) or (max_psrf < PSRF_MAX)

    # 事前登録基準の評価 (--prereg 指定時、v2.1 対応)
    prereg_eval = None
    if args.prereg is not None and args.prereg.exists():
        pr = json.loads(args.prereg.read_text(encoding="utf-8"))
        # 追記 (amendments) がある場合は最新の active_criteria を参照、無ければトップレベルを参照
        active = pr.get("active_criteria") or pr
        go = active["go_criteria_repilot_to_production"]
        prod = active["production_pass_criteria"]

        core_rows = []
        for cc_spec in pr["core_clades"]:
            key = frozenset(cc_spec["taxa"])
            ps = [fr.get(key, 0.0) for fr in freqs]
            core_rows.append({
                "clade_name": cc_spec["name"],
                "size": len(key),
                **{f"p_chain{i + 1}": v for i, v in enumerate(ps)},
                "max_diff": max(ps) - min(ps),
            })
        CC = pd.DataFrame(core_rows)
        CC.to_csv(out / "core_clades.csv", index=False)
        core_max_diff = float(CC["max_diff"].max()) if len(CC) else 0.0

        # 事後 TreeHeight 95% CI (全チェーン結合・burnin 後) — 参考指標のみ (ゲート対象外)
        comb_logs = pd.concat(logs, ignore_index=True)
        th_col = next((col for col in comb_logs.columns if "treeheight" in col.lower()), None)
        th_lo, th_med, th_hi = (None, None, None)
        if th_col is not None:
            th_vals = comb_logs[th_col].to_numpy(dtype=float)
            th_lo = float(np.quantile(th_vals, 0.025))
            th_med = float(np.median(th_vals))
            th_hi = float(np.quantile(th_vals, 0.975))

        # 必要ステップ数外挿 (安全係数 1.5 適用)
        chain_len = args.chain_length
        if chain_len is None and "Sample" in logs[0].columns:
            chain_len = int(logs[0]["Sample"].max())
        min_ess_val = float(per_chain_min.min())
        safety_factor = float(go.get("extrapolation_safety_factor", 1.5))
        raw_extrap_steps = (float(chain_len) * (ESS_MIN / min_ess_val)) if (chain_len and min_ess_val > 0) else float("inf")
        safe_extrap_steps = raw_extrap_steps * safety_factor
        max_steps_cap = float(go["max_extrapolated_steps_for_ess200"])
        steps_ok = safe_extrap_steps <= max_steps_cap
        rec_prod_len = None
        if steps_ok and math.isfinite(safe_extrap_steps):
            rec_prod_len = int(min(max_steps_cap, max(20_000_000, math.ceil(safe_extrap_steps / 5_000_000) * 5_000_000)))

        # PSRF 判定 (再パイロット < 1.05 と 本番 < 1.01 を厳密に分離)
        repilot_psrf_max = float(go["max_psrf"])
        prod_psrf_max = float(prod["max_psrf"])
        repilot_psrf_ok = (max_psrf is None) or (max_psrf < repilot_psrf_max)
        prod_psrf_ok = (max_psrf is None) or (max_psrf < prod_psrf_max)

        # コア・クレード判定
        core_ok = core_max_diff <= float(go["core_clades_max_diff"])

        # width_shrinkage 判定 (v2.2 D3 案3-1: ゲートは非境界パラメータ、TreeHeight WS は dating_reference 側で TH_ws_valid 判定)
        ws_min = float(go.get("prior_vs_posterior_min_width_shrinkage", 0.10))
        ws_targets = list(go.get("width_shrinkage_params", ["deathRate.SDollo"]))
        ws_vals: dict[str, float | None] = {}
        th_ws_val: float | None = None
        if pvp is None or len(pvp) == 0:
            ws_pass = False
            ws_status = "FAIL_MISSING_PRIOR_LOG"
        else:
            pvp_map = {str(r["parameter"]).lower(): float(r["width_shrinkage"]) for _, r in pvp.iterrows()}
            for k, v in pvp_map.items():
                if "treeheight" in k:
                    th_ws_val = None if math.isnan(v) else v
                    break
            for tp in ws_targets:
                val = pvp_map.get(tp.lower())
                if val is None and tp.lower() == "treeheight":
                    val = th_ws_val
                ws_vals[tp] = None if (val is None or math.isnan(val)) else val
            present_vals = [v for v in ws_vals.values() if v is not None]
            if len(present_vals) == len(ws_targets) and all(v > ws_min for v in present_vals):
                ws_pass = True
                ws_status = "PASS"
            elif len(present_vals) < len(ws_targets):
                ws_pass = False
                ws_status = "FAIL_MISSING_TARGET_PARAM"
            else:
                ws_pass = False
                ws_status = "FAIL_BELOW_THRESHOLD"

        # 年代判定は参考指標のみ (Go/No-Go ゲートには含めない)。境界張り付き時は TH_ws_valid=false
        ref_cfg = active.get("dating_reference_thresholds") or go
        lo_ref = float(ref_cfg.get("root_height_lower_bound_min_bp", 1350.0))
        hi_ref = float(ref_cfg.get("root_height_upper_bound_max_bp", 5900.0))
        pinned_lo = (th_lo is not None) and (th_lo < lo_ref)
        pinned_hi = (th_hi is not None) and (th_hi > hi_ref)
        dating_ok_ref = (th_lo is not None and th_hi is not None and not pinned_lo and not pinned_hi)
        if th_ws_val is None:
            th_ws_valid = None
            th_ws_note = "prior-only ログ未提供のため算出不可"
        elif pinned_lo or pinned_hi:
            th_ws_valid = False
            th_ws_note = "境界張り付きによる見かけの幅縮小のため無効 (TH_ws_valid=false)"
        else:
            th_ws_valid = bool(th_ws_val > ws_min)
            th_ws_note = "境界非張り付き (有効参考値)"

        prereg_eval = {
            "preregistration_version": pr.get("preregistration_version"),
            "chain_length": chain_len,
            "safety_factor": safety_factor,
            "raw_extrapolated_steps_for_ess200": raw_extrap_steps,
            "safe_extrapolated_steps_for_ess200": safe_extrap_steps,
            "extrapolated_steps_pass": bool(steps_ok),
            "recommended_production_chain_length": rec_prod_len,
            "core_max_clade_diff": core_max_diff,
            "core_clades_pass": bool(core_ok),
            "repilot_psrf_threshold": repilot_psrf_max,
            "repilot_psrf_pass": bool(repilot_psrf_ok),
            "production_psrf_threshold": prod_psrf_max,
            "production_psrf_pass": bool(prod_psrf_ok),
            "width_shrinkage_threshold": ws_min,
            "width_shrinkage_params": ws_targets,
            "width_shrinkage_values": ws_vals,
            "width_shrinkage_status": ws_status,
            "width_shrinkage_pass": bool(ws_pass),
            "repilot_go": bool(steps_ok and repilot_psrf_ok and core_ok and ws_pass),
            "production_pass_core": bool(min_ess_val >= float(prod["min_ess_per_chain"]) and prod_psrf_ok and core_ok and ws_pass),
            "dating_reference": {
                "role": "REFERENCE_ONLY_NOT_A_GATE",
                "treeheight_ci95_bp": [th_lo, th_med, th_hi],
                "lower_bound_ref_bp": lo_ref,
                "upper_bound_ref_bp": hi_ref,
                "pinned_lower": bool(pinned_lo),
                "pinned_upper": bool(pinned_hi),
                "dating_interpretable_ref": bool(dating_ok_ref),
                "treeheight_width_shrinkage": th_ws_val,
                "TH_ws_valid": th_ws_valid,
                "TH_ws_note": th_ws_note,
            },
        }

    summary = {
        "name": args.name, "chains": [rel(c) for c in args.chains], "burnin": args.burnin,
        "n_samples_per_chain": [len(d) for d in logs], "n_trees_per_chain": [len(s) for s in samples],
        "min_ess": float(per_chain_min.min()), "min_ess_parameter": E.parameter[min_idx],
        "max_psrf": max_psrf, "max_psrf_parameter": max_psrf_param,
        "max_clade_diff": max_diff,
        "asdsf_ge_0.1": float(big.max_diff.mean()) if len(big) else 0.0,
        "n_clades_compared": int(len(C)), "mcc_source_index": best,
        "mcc_log_clade_credibility": math.fsum(math.log(post[c]) for c in clades(tree, taxa)),
        "root_height_median": tree.attrs.get("height"),
        "rf": rf_rows,
        "prior_vs_posterior": prior_cmp_summary,
        "trace_audit": trace_audit_rows,
        "prereg_eval": prereg_eval,
        "pass": bool(per_chain_min.min() >= ESS_MIN and psrf_ok and max_diff <= CLADE_DIFF_MAX),
        "criteria": {"min_ess": ESS_MIN, "max_psrf": PSRF_MAX, "max_clade_diff": CLADE_DIFF_MAX},
    }
    (out / "summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2, default=float) + "\n")
    print(json.dumps({k: summary[k] for k in ("name", "min_ess", "min_ess_parameter", "max_psrf",
                                              "max_psrf_parameter", "max_clade_diff",
                                              "asdsf_ge_0.1", "root_height_median", "pass")}, ensure_ascii=False))


if __name__ == "__main__":
    main()
