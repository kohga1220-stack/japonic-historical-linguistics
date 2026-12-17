"""S2 順序 3: M1 × Dataset C 機械判定・評価スクリプト（S2 仕様 v1 §2.2–§2.9 準拠）。

2 鎖 × 10M（burn-in 25%）の .log / .trees を読み込み、
1. 関門（ESS>=200, PSRF<1.01, M1–M3, K4 鎖間差<=0.10, 鎖間判定一致）
2. K1a / K1b / K2 / K3 / K4
3. K5 事後予測チェック（500 組、M1 の FLC classicalRate を OJ/MJ 末端枝へ適用）
を評価し JSON を出力する。関門未達は「NOT_EVALUABLE（判定不能）」とし延長しない。
年代値は検査用の記述に留め、年代主張は行わない。
"""
from __future__ import annotations

import argparse
import json
import math
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import RYUKYU, write_json  # noqa: E402
import importlib.util  # noqa: E402

_k5_spec = importlib.util.spec_from_file_location("k5_sim", Path(__file__).resolve().parent / "12_k5_sdollo_ppc_simulator.py")
k5_sim = importlib.util.module_from_spec(_k5_spec)
_k5_spec.loader.exec_module(k5_sim)

HISTORICAL = {"OldJapanese", "MiddleJapanese"}


def calc_ess(x: np.ndarray) -> float:
    x = np.asarray(x, dtype=float)
    n = len(x)
    if n < 4:
        return float("nan")
    x = x - x.mean()
    v = float(np.dot(x, x) / n)
    if v <= 0.0:
        return float("nan")
    f = np.fft.rfft(x, 2 * n)
    ac = np.fft.irfft(f * np.conj(f))[:n] / (v * n)
    s = 0.0
    for k in range(1, n):
        if ac[k] <= 0.0:
            break
        s += float(ac[k])
    return float(n / (1.0 + 2.0 * s))


def calc_psrf(chains: list[np.ndarray]) -> float:
    """Gelman-Rubin potential scale reduction factor (R-hat)."""
    m = len(chains)
    n = min(len(c) for c in chains)
    if m < 2 or n < 4:
        return float("nan")
    arr = np.stack([np.asarray(c[:n], dtype=float) for c in chains], axis=0)
    means = arr.mean(axis=1)
    vars_ = arr.var(axis=1, ddof=1)
    W = float(vars_.mean())
    B = float(n * means.var(ddof=1))
    if W <= 0.0:
        return 1.0 if B == 0.0 else float("inf")
    var_hat = ((n - 1.0) / n) * W + (1.0 / n) * B
    return float(math.sqrt(var_hat / W))


def calc_hpd95(x: np.ndarray, alpha: float = 0.95) -> list[float]:
    xs = np.sort(np.asarray(x, dtype=float))
    n = len(xs)
    k = int(math.floor(alpha * n))
    widths = xs[k:] - xs[: n - k]
    i = int(np.argmin(widths))
    return [round(float(xs[i]), 2), round(float(xs[i + k]), 2)]


def summarize_vec(x: np.ndarray) -> dict[str, object]:
    xa = np.asarray(x, dtype=float)
    hpd = calc_hpd95(xa)
    return {
        "median": round(float(np.median(xa)), 2),
        "hpd95": hpd,
        "hpd95_width": round(float(hpd[1] - hpd[0]), 2),
        "q025_q975": [round(float(np.quantile(xa, 0.025)), 2), round(float(np.quantile(xa, 0.975)), 2)],
    }


def extract_tree_metrics(trees_path: Path, burnin_frac: float = 0.25) -> tuple[dict[str, str], list[tuple[int, str]], dict[str, np.ndarray], dict[str, float]]:
    trans, trees = k5_sim.parse_nexus_trees(trees_path, burnin_frac)
    oj_list, mj_list, tk_list, hok_list = [], [], [], []
    tk_lt_oj = 0
    k4_cnt = 0
    mj_out_cnt = 0
    oj_mj_sis_cnt = 0
    oj_out_cnt = 0

    for _, nwk in trees:
        nodes = k5_sim.parse_newick_tree(nwk, trans)
        # Depth from root
        depths = [0.0] * len(nodes)
        bfs = [0]
        for u in bfs:
            for c in nodes[u].children:
                depths[c] = depths[u] + nodes[c].length
                bfs.append(c)

        # Postorder tip sets
        clades: list[frozenset[str]] = [frozenset()] * len(nodes)
        tip_depths: dict[str, float] = {}
        for u in reversed(bfs):
            if nodes[u].name is not None:
                clades[u] = frozenset([nodes[u].name])
                tip_depths[nodes[u].name] = depths[u]
            else:
                s = set()
                for c in nodes[u].children:
                    s.update(clades[c])
                clades[u] = frozenset(s)

        ext_d = [d for nm, d in tip_depths.items() if nm not in HISTORICAL]
        top = float(np.median(ext_d))
        H = lambda d: top - d

        all_taxa = clades[0]
        m46 = all_taxa - RYUKYU - HISTORICAL - {"Hachijyo"}

        # MRCA helper
        def mrca_node(target: frozenset[str]) -> int:
            best_u = 0
            best_sz = len(all_taxa) + 1
            for u, cl in enumerate(clades):
                if target <= cl and len(cl) < best_sz:
                    best_u = u
                    best_sz = len(cl)
            return best_u

        oj_h = H(tip_depths["OldJapanese"])
        mj_h = H(tip_depths["MiddleJapanese"])
        tk_u = mrca_node(frozenset({"Tokyo", "Kyoto"}))
        tk_h = H(depths[tk_u])
        hok_u = next(u for u, nd in enumerate(nodes) if nd.name == "Hokkaido")
        hok_p = nodes[hok_u].parent
        hok_h = H(depths[hok_p]) if hok_p is not None else H(depths[hok_u])

        m46_u = mrca_node(m46)
        mj_u = next(u for u, nd in enumerate(nodes) if nd.name == "MiddleJapanese")
        mj_p = nodes[mj_u].parent
        mj_out = "MiddleJapanese" not in clades[m46_u]
        oj_out = "OldJapanese" not in clades[m46_u]
        sis = (mj_p is not None) and (clades[mj_p] == frozenset(HISTORICAL))

        oj_list.append(oj_h)
        mj_list.append(mj_h)
        tk_list.append(tk_h)
        hok_list.append(hok_h)
        if tk_h < oj_h:
            tk_lt_oj += 1
        if mj_out:
            mj_out_cnt += 1
        if oj_out:
            oj_out_cnt += 1
        if sis:
            oj_mj_sis_cnt += 1
        if mj_out and sis:
            k4_cnt += 1

    N = len(trees)
    vecs = {
        "OJ_tip_bp": np.array(oj_list, dtype=float),
        "MJ_tip_bp": np.array(mj_list, dtype=float),
        "K2_TokyoKyoto_MRCA_bp": np.array(tk_list, dtype=float),
        "K3_Hokkaido_parent_bp": np.array(hok_list, dtype=float),
    }
    probs = {
        "K2_P_TK_younger_than_OJ": round(tk_lt_oj / N, 4),
        "K4_P_MJ_outside_M46_and_sister_OJ": round(k4_cnt / N, 4),
        "P_MJ_outside_M46": round(mj_out_cnt / N, 4),
        "P_OJ_MJ_sister": round(oj_mj_sis_cnt / N, 4),
        "P_OJ_outside_M46": round(oj_out_cnt / N, 4),
    }
    return trans, trees, vecs, probs


def eval_mode_m1_m3(log_df: pd.DataFrame, burnin_frac: float = 0.25) -> dict[str, object]:
    n = len(log_df)
    b_idx = int(n * burnin_frac)
    burnin_step = int(log_df["Sample"].iloc[b_idx])
    post = log_df.iloc[b_idx:]
    th_post = post["TreeHeight"].to_numpy(float)
    ll_post = post["likelihood"].to_numpy(float)
    post_mean_ll = float(ll_post.mean())

    m1_pass = bool((th_post >= 2000.0).all())
    n_young_post = int((th_post < 2000.0).sum())

    # M3: first step S after which 100-sample rolling mean of likelihood >= post_mean_ll - 10 AND TreeHeight >= 2000
    ll_all = log_df["likelihood"].to_numpy(float)
    th_all = log_df["TreeHeight"].to_numpy(float)
    steps_all = log_df["Sample"].to_numpy(int)
    roll = pd.Series(ll_all).rolling(100, min_periods=1).mean().to_numpy(float)
    cond = (roll >= post_mean_ll - 10.0) & (th_all >= 2000.0)
    bad_idx = np.where(~cond)[0]
    if len(bad_idx) == 0:
        s_idx = 0
    elif bad_idx[-1] + 1 < len(steps_all):
        s_idx = int(bad_idx[-1] + 1)
    else:
        s_idx = len(steps_all) - 1
    settle_step = int(steps_all[s_idx])
    m3_pass = bool(settle_step <= 0.8 * burnin_step)
    return {
        "n_samples_total": n,
        "last_sample": int(steps_all[-1]),
        "burnin_step": burnin_step,
        "post_mean_likelihood": round(post_mean_ll, 3),
        "M1_old_mode_pass": m1_pass,
        "M1_n_post_below_2000bp": n_young_post,
        "M3_settle_step": settle_step,
        "M3_threshold_step": int(0.8 * burnin_step),
        "M3_pass": m3_pass,
    }


def simulate_sdollo_m1(
    nodes: list,
    mu: float,
    classical_rate: float,
    n_cols: int,
    miss_pattern: np.ndarray,
    taxon_idx: dict[str, int],
    rng: np.random.Generator,
) -> np.ndarray:
    """M1 (FLC StrictCladeModel) SDollo シミュレーション:
    OldJapanese / MiddleJapanese 末端枝の有効枝長を L * classical_rate として計算。
    """
    n_nodes = len(nodes)
    n_taxa = len(taxon_idx)
    eff_len = np.array(
        [
            nd.length * classical_rate if nd.name in HISTORICAL else nd.length
            for nd in nodes
        ],
        dtype=float,
    )
    eff_len[0] = 0.0
    weights = eff_len.copy()
    weights[0] = 1.0 / mu  # 根のクロック速度は 1.0 なので平衡根重みは 1/mu
    cdf = np.cumsum(weights / weights.sum())
    cdf[-1] = 1.0

    bfs = [0]
    for u in bfs:
        bfs.extend(nodes[u].children)
    tip_pairs = [(nd.idx, taxon_idx[nd.name]) for nd in nodes if nd.name is not None]

    collected = []
    got = 0
    batch = 4096
    while got < n_cols:
        birth_branch = np.searchsorted(cdf, rng.random(batch))
        rem_len = rng.random(batch) * eff_len[birth_branch]
        survive_birth = rng.random(batch) < np.exp(-mu * rem_len)
        alive = np.zeros((n_nodes, batch), dtype=bool)
        alive[birth_branch, np.arange(batch)] = survive_birth
        for u in bfs:
            au = alive[u]
            if not au.any():
                continue
            for c in nodes[u].children:
                p_surv = math.exp(-mu * eff_len[c])
                alive[c] |= au & (rng.random(batch) < p_surv)
        mat = np.zeros((n_taxa, batch), dtype=np.int8)
        for ti, row_i in tip_pairs:
            mat[row_i] = alive[ti]
        m_idx = rng.integers(0, miss_pattern.shape[1], size=batch)
        mat[miss_pattern[:, m_idx]] = -1
        keep = (mat == 1).any(axis=0)
        if keep.any():
            kept = mat[:, keep]
            collected.append(kept)
            got += kept.shape[1]
    return np.concatenate(collected, axis=1)[:, :n_cols]


def eval_condition(
    condition: str,
    run_dirs: list[Path],
    burnin_frac: float,
    run_k5: bool,
    k5_nsim: int,
    k5_seed: int,
) -> dict[str, object]:
    per_chain = []
    pooled_trees: list[tuple[dict[str, str], int, str, float, float]] = []
    log_params = ["likelihood", "TreeHeight", "deathRate.SDollo", "classicalRate"]
    tree_params = ["OJ_tip_bp", "MJ_tip_bp", "K2_TokyoKyoto_MRCA_bp", "K3_Hokkaido_parent_bp"]

    chain_series: dict[str, list[np.ndarray]] = {p: [] for p in log_params + tree_params}

    for rdir in run_dirs:
        log_path = next(rdir.glob("*.log"))
        trees_path = next(rdir.glob("*.trees"))
        df = pd.read_csv(log_path, sep="\t", comment="#")
        mode_res = eval_mode_m1_m3(df, burnin_frac)
        b_idx = int(len(df) * burnin_frac)
        post = df.iloc[b_idx:]

        trans, trees, tvecs, tprobs = extract_tree_metrics(trees_path, burnin_frac)
        ess_map = {}
        for p in log_params:
            vals = post[p].to_numpy(float)
            chain_series[p].append(vals)
            ess_map[p] = round(calc_ess(vals), 2)
        for p in tree_params:
            vals = tvecs[p]
            chain_series[p].append(vals)
            ess_map[p] = round(calc_ess(vals), 2)

        mu_map = dict(zip(df["Sample"], df["deathRate.SDollo"]))
        cr_map = dict(zip(df["Sample"], df["classicalRate"]))
        for st, nwk in trees:
            pooled_trees.append((trans, st, nwk, float(mu_map[st]), float(cr_map[st])))

        # Per-chain K diagnostics
        k_diag = {
            "OJ_tip_bp": summarize_vec(tvecs["OJ_tip_bp"]),
            "MJ_tip_bp": summarize_vec(tvecs["MJ_tip_bp"]),
            "K2_TokyoKyoto_MRCA_bp": summarize_vec(tvecs["K2_TokyoKyoto_MRCA_bp"]),
            "K3_Hokkaido_parent_bp": summarize_vec(tvecs["K3_Hokkaido_parent_bp"]),
            "classicalRate": summarize_vec(post["classicalRate"].to_numpy(float)),
            **tprobs,
        }
        per_chain.append(
            {
                "run_dir": rdir.name,
                "n_trees_used": len(trees),
                "mode": mode_res,
                "ess": ess_map,
                "min_ess": round(min(ess_map.values()), 2),
                "k_diagnostics": k_diag,
            }
        )

    # Gate checks across 2 chains
    psrf_map = {p: round(calc_psrf(chain_series[p]), 5) for p in log_params + tree_params}
    max_psrf = max(psrf_map.values())
    min_ess_all = min(c["min_ess"] for c in per_chain)

    ll_means = [c["mode"]["post_mean_likelihood"] for c in per_chain]
    ll_med = float(np.median(ll_means))
    m2_max_dev = max(abs(m - ll_med) for m in ll_means)
    m2_pair_diff = abs(ll_means[0] - ll_means[1]) if len(ll_means) == 2 else 0.0
    m2_pass = bool(m2_max_dev <= 5.0)
    m1_all_pass = all(c["mode"]["M1_old_mode_pass"] for c in per_chain)
    m3_all_pass = all(c["mode"]["M3_pass"] for c in per_chain)

    k4_vals = [c["k_diagnostics"]["K4_P_MJ_outside_M46_and_sister_OJ"] for c in per_chain]
    k4_diff = round(abs(k4_vals[0] - k4_vals[1]), 4) if len(k4_vals) == 2 else 0.0
    k4_diff_pass = bool(k4_diff <= 0.10)

    gate_checks = {
        "ess_ge_200": bool(min_ess_all >= 200.0),
        "psrf_lt_1_01": bool(max_psrf < 1.01),
        "M1_old_mode": m1_all_pass,
        "M2_same_plateau": m2_pass,
        "M3_settle_step": m3_all_pass,
        "K4_inter_chain_diff_le_0_10": k4_diff_pass,
    }
    gate_pass = all(gate_checks.values())

    # Pooled summaries
    pooled_oj = np.concatenate(chain_series["OJ_tip_bp"])
    pooled_mj = np.concatenate(chain_series["MJ_tip_bp"])
    pooled_tk = np.concatenate(chain_series["K2_TokyoKyoto_MRCA_bp"])
    pooled_hok = np.concatenate(chain_series["K3_Hokkaido_parent_bp"])
    pooled_cr = np.concatenate(chain_series["classicalRate"])
    n_tot = len(pooled_oj)

    pooled_k2_p = round(float(np.mean(pooled_tk < pooled_oj)), 4)
    pooled_k4_p = round(float(np.mean(k4_vals)), 4)

    pooled_summary = {
        "n_trees_used": n_tot,
        "OJ_tip_bp": summarize_vec(pooled_oj),
        "MJ_tip_bp": summarize_vec(pooled_mj),
        "K2_TokyoKyoto_MRCA_bp": summarize_vec(pooled_tk),
        "K2_P_TK_younger_than_OJ": pooled_k2_p,
        "K3_Hokkaido_parent_bp": summarize_vec(pooled_hok),
        "K4_P_MJ_outside_M46_and_sister_OJ": pooled_k4_p,
        "classicalRate": summarize_vec(pooled_cr),
    }

    # Raw K evaluations (recorded for diagnostics; official verdict becomes NOT_EVALUABLE if gate_pass is False)
    def eval_k1a(mj_sum: dict) -> str:
        lo, hi = mj_sum["hpd95"]
        med = mj_sum["median"]
        w = mj_sum["hpd95_width"]
        overlap = (lo <= 650.0) and (hi >= 350.0)
        med_ok = 200.0 <= med <= 900.0
        w_ok = w <= 910.0
        if overlap and med_ok and w_ok:
            return "PASS"
        if overlap and med_ok and not w_ok:
            return "NOT_EVALUABLE_NO_INFO"
        return "FAIL"

    def eval_k2(tk_sum: dict, p_lt: float) -> str:
        return "PASS" if (tk_sum["median"] <= 800.0 and p_lt >= 0.975) else "FAIL"

    def eval_k3(hok_sum: dict) -> str:
        return "PASS" if (hok_sum["median"] <= 500.0) else "FAIL"

    def eval_k4(k4_p: float) -> str:
        return "PASS" if (k4_p <= 0.50) else "FAIL"

    raw_verdicts: dict[str, object] = {}
    if condition == "M1_C_K1a_MJwide":
        c_v = [eval_k1a(c["k_diagnostics"]["MJ_tip_bp"]) for c in per_chain]
        raw_verdicts["K1a_per_chain"] = c_v
        raw_verdicts["K1a_pooled_raw"] = eval_k1a(pooled_summary["MJ_tip_bp"]) if len(set(c_v)) == 1 else "NOT_EVALUABLE_CHAIN_SPLIT"
    else:
        c_k2 = [eval_k2(c["k_diagnostics"]["K2_TokyoKyoto_MRCA_bp"], c["k_diagnostics"]["K2_P_TK_younger_than_OJ"]) for c in per_chain]
        c_k3 = [eval_k3(c["k_diagnostics"]["K3_Hokkaido_parent_bp"]) for c in per_chain]
        c_k4 = [eval_k4(c["k_diagnostics"]["K4_P_MJ_outside_M46_and_sister_OJ"]) for c in per_chain]
        raw_verdicts["K2_per_chain"] = c_k2
        raw_verdicts["K2_pooled_raw"] = eval_k2(pooled_summary["K2_TokyoKyoto_MRCA_bp"], pooled_k2_p) if len(set(c_k2)) == 1 else "NOT_EVALUABLE_CHAIN_SPLIT"
        raw_verdicts["K3_per_chain"] = c_k3
        raw_verdicts["K3_pooled_raw"] = eval_k3(pooled_summary["K3_Hokkaido_parent_bp"]) if len(set(c_k3)) == 1 else "NOT_EVALUABLE_CHAIN_SPLIT"
        raw_verdicts["K4_per_chain"] = c_k4
        raw_verdicts["K4_pooled_raw"] = eval_k4(pooled_k4_p) if len(set(c_k4)) == 1 else "NOT_EVALUABLE_CHAIN_SPLIT"

    # K5 PPC (only for main condition when requested)
    k5_res = None
    if run_k5:
        obs_arr, taxa, ti = k5_sim.load_observed_dataset_c()
        miss_pat = obs_arr < 0
        n_cols = obs_arr.shape[1]
        calc = k5_sim.K5StatsCalculator(taxa, ti)
        obs_stats = calc.compute(obs_arr)

        rng = np.random.default_rng(k5_seed)
        pick = rng.choice(len(pooled_trees), size=k5_nsim, replace=False)
        sim_rows = []
        for ix in pick:
            trans, _, nwk, mu, cr = pooled_trees[int(ix)]
            nodes = k5_sim.parse_newick_tree(nwk, trans)
            mat = simulate_sdollo_m1(nodes, mu, cr, n_cols, miss_pat, ti, rng)
            sim_rows.append(calc.compute(mat))
        sdf = pd.DataFrame(sim_rows)
        st_out = {}
        outside = []
        for k, v in obs_stats.items():
            x = sdf[k].to_numpy(float)
            lo, hi = np.quantile(x, [0.025, 0.975])
            pr = float((x < v).mean() + 0.5 * (x == v).mean())
            inside = bool(lo <= v <= hi)
            if not inside:
                outside.append(k)
            st_out[k] = {
                "obs": round(float(v), 4),
                "sim_q025": round(float(lo), 4),
                "sim_median": round(float(np.median(x)), 4),
                "sim_q975": round(float(hi), 4),
                "ppp_lower_tail": round(pr, 4),
                "inside_95": inside,
            }
        k5_res = {
            "n_sims": k5_nsim,
            "seed": k5_seed,
            "stats": st_out,
            "K5_n_outside": outside,
            "K5_raw_pass": len(outside) == 0,
        }
        raw_verdicts["K5_raw"] = "PASS" if k5_res["K5_raw_pass"] else "FAIL"

    # Official verdicts respecting gate_pass
    official_verdicts = {}
    for k, v in raw_verdicts.items():
        if k.endswith("_per_chain"):
            continue
        base_k = k.replace("_pooled_raw", "").replace("_raw", "")
        official_verdicts[base_k] = v if gate_pass else "NOT_EVALUABLE"

    return {
        "condition": condition,
        "burnin_fraction": burnin_frac,
        "dating_policy": "NO_DATED_CLAIMS (all age/height values are diagnostic K-test quantities only)",
        "no_extension_policy": True,
        "gate_pass": gate_pass,
        "gate_checks": gate_checks,
        "min_ess_all_chains": min_ess_all,
        "max_psrf": max_psrf,
        "psrf_by_param": psrf_map,
        "M2_max_dev_from_median": round(m2_max_dev, 3),
        "M2_pair_diff": round(m2_pair_diff, 3),
        "K4_inter_chain_diff": k4_diff,
        "per_chain": per_chain,
        "pooled_summary": pooled_summary,
        "raw_diagnostic_verdicts": raw_verdicts,
        "official_verdicts": official_verdicts,
        "K5_ppc": k5_res,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--condition", required=True)
    ap.add_argument("--run-dirs", nargs="+", type=Path, required=True)
    ap.add_argument("--burnin", type=float, default=0.25)
    ap.add_argument("--run-k5", action="store_true")
    ap.add_argument("--k5-nsim", type=int, default=500)
    ap.add_argument("--k5-seed", type=int, default=798)
    ap.add_argument("--out-json", type=Path, required=True)
    args = ap.parse_args()

    res = eval_condition(args.condition, args.run_dirs, args.burnin, args.run_k5, args.k5_nsim, args.k5_seed)
    write_json(args.out_json, res)
    print(json.dumps({
        "condition": res["condition"],
        "gate_pass": res["gate_pass"],
        "gate_checks": res["gate_checks"],
        "min_ess_all_chains": res["min_ess_all_chains"],
        "max_psrf": res["max_psrf"],
        "M2_pair_diff": res["M2_pair_diff"],
        "K4_inter_chain_diff": res["K4_inter_chain_diff"],
        "official_verdicts": res["official_verdicts"],
        "raw_diagnostic_verdicts": res["raw_diagnostic_verdicts"],
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
