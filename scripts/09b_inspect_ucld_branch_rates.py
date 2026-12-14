"""第3フェーズ 09b (D1): 正則化 UCLD 5M 再パイロットの枝ごと速度監査。

Drive の stage3a_C_sdollo_ucld_reg (seed 42 / 43) の .log・.trees および
matrix_C.tsv を読み込み、以下をローカル (Mac mini) で集計する:
  1. モード遷移点 (ucldStdev / TreeHeight / likelihood / BDSKY 率の急変 STATE) の特定
  2. 移行後サンプルからの全 59 末端枝・主要内部枝の速度 ([&rate=...]) 中央値・IQR・95% CI
  3. matrix_C.tsv の変種別単一地点固有語彙数 (singleton)・欠測率との突合・Spearman 相関
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DERIVED, ROOT, RYUKYU, write_json  # noqa: E402

DEFAULT_UCLD_DIR = Path(
    "/Users/mitsuhashikouga/Library/CloudStorage/GoogleDrive-kohga1220@gmail.com/"
    "マイドライブ/comp-hist-ling/phase3_beast2/repilot_5M_v2_seed42/stage3a_C_sdollo_ucld_reg"
)
HISTORICAL = {"OldJapanese", "MiddleJapanese"}


def detect_transition(log_path: Path) -> dict:
    """ucldStdev > 1.15 かつ BDSKY.birthRate > 0.10 へ急変した最初の STATE を特定する。"""
    df = pd.read_csv(log_path, sep="\t", comment="#")
    mask_post = (df["ucldStdev"] > 1.15) & (df["BDSKY.birthRate"] > 0.10)
    idx = np.flatnonzero(mask_post.to_numpy())
    if len(idx) == 0:
        trans_state = int(df["Sample"].iloc[len(df) // 2])
        pre = df.iloc[: len(df) // 2]
        post = df.iloc[len(df) // 2 :]
    else:
        first_i = int(idx[0])
        trans_state = int(df["Sample"].iloc[first_i])
        pre = df.iloc[int(len(df) * 0.05) : first_i]
        # 遷移完了後の定常区間として trans_state + 200,000 以降を post 集計
        post = df[df["Sample"] >= trans_state + 200_000]
        if len(post) < 100:
            post = df.iloc[first_i:]

    def summ(sub: pd.DataFrame) -> dict:
        if len(sub) == 0:
            return {}
        return {
            "n_samples": int(len(sub)),
            "TreeHeight_med": round(float(sub["TreeHeight"].median()), 1),
            "ucldStdev_med": round(float(sub["ucldStdev"].median()), 4),
            "likelihood_med": round(float(sub["likelihood"].median()), 1),
            "BDSKY_birth_med": round(float(sub["BDSKY.birthRate"].median()), 6),
            "BDSKY_death_med": round(float(sub["BDSKY.deathRate"].median()), 6),
            "deathRate_SDollo_med": round(float(sub["deathRate.SDollo"].median()), 6),
        }

    return {
        "transition_state": trans_state,
        "post_eval_start_state": int(post["Sample"].iloc[0]),
        "pre_transition": summ(pre),
        "post_transition": summ(post),
    }


def parse_translate(lines) -> dict[str, str]:
    trans: dict[str, str] = {}
    in_tr = False
    for line in lines:
        s = line.strip()
        if not in_tr:
            if s.lower() == "translate":
                in_tr = True
            continue
        if s == ";":
            break
        m = re.match(r"^(\d+)\s+([^,;]+)[,;]?$", s)
        if m:
            trans[m.group(1)] = m.group(2).strip("'\"")
        if s.endswith(";"):
            break
    return trans


def parse_newick_rates(nwk: str, trans: dict[str, str]) -> tuple[dict[str, tuple[float, float]], dict[frozenset[str], tuple[float, float]]]:
    """Newick + [&rate=...] を高速パースし、(末端枝 {taxon: (rate, len)}, 内部枝 {clade: (rate, len)}) を返す。"""
    # トークン化: '(', ')', ',', ';', メタデータ '[...]', 数値/ラベル, ':'
    term_rates: dict[str, tuple[float, float]] = {}
    int_rates: dict[frozenset[str], tuple[float, float]] = {}

    i = 0
    n = len(nwk)
    stack: list[list[frozenset[str]]] = []

    def read_meta_and_len(pos: int) -> tuple[float | None, float | None, int]:
        rate = None
        blen = None
        if pos < n and nwk[pos] == "[":
            end = nwk.find("]", pos)
            if end != -1:
                meta = nwk[pos + 1 : end]
                m = re.search(r"rate=([0-9.eE+-]+)", meta)
                if m:
                    rate = float(m.group(1))
                pos = end + 1
        if pos < n and nwk[pos] == ":":
            pos += 1
            start = pos
            while pos < n and nwk[pos] not in ",);[":
                pos += 1
            try:
                blen = float(nwk[start:pos])
            except ValueError:
                blen = None
        return rate, blen, pos

    while i < n:
        ch = nwk[i]
        if ch == "(":
            stack.append([])
            i += 1
        elif ch == ",":
            i += 1
        elif ch == ")":
            children = stack.pop()
            clade = frozenset().union(*children)
            i += 1
            # 内部ノードラベルがあれば飛ばす
            while i < n and nwk[i] not in "[,:);":
                i += 1
            rate, blen, i = read_meta_and_len(i)
            if rate is not None and blen is not None:
                int_rates[clade] = (rate, blen)
            if stack:
                stack[-1].append(clade)
        elif ch == ";":
            break
        elif ch.isspace():
            i += 1
        else:
            start = i
            while i < n and nwk[i] not in "[,:);":
                i += 1
            tok = nwk[start:i].strip("'\"")
            taxon = trans.get(tok, tok)
            rate, blen, i = read_meta_and_len(i)
            if rate is not None and blen is not None:
                term_rates[taxon] = (rate, blen)
            if stack:
                stack[-1].append(frozenset([taxon]))
    return term_rates, int_rates


def extract_chain_rates(trees_path: Path, min_state: int, stride: int, target_clades: dict[str, frozenset[str]]) -> tuple[dict, dict, int]:
    term_vals: dict[str, list[tuple[float, float]]] = {}
    int_vals: dict[str, list[tuple[float, float]]] = {k: [] for k in target_clades}
    n_trees = 0

    with trees_path.open("r", encoding="utf-8") as fh:
        header_lines = []
        seen_translate = False
        for line in fh:
            header_lines.append(line)
            s = line.strip()
            if s.lower() == "translate":
                seen_translate = True
            elif seen_translate and (s == ";" or s.endswith(";")):
                break
        trans = parse_translate(header_lines)
        if len(trans) != 59:
            raise RuntimeError(f"Expected 59 taxa in Translate block, got {len(trans)}")

        idx = 0
        for line in fh:
            if not line.startswith("tree STATE_"):
                continue
            m = re.match(r"tree STATE_(\d+)\s*=\s*(?:\[&R\]\s*)?(\(.*)", line)
            if not m:
                continue
            st = int(m.group(1))
            if st < min_state:
                continue
            idx += 1
            if (idx - 1) % stride != 0:
                continue
            tr, ir = parse_newick_rates(m.group(2), trans)
            for t, val in tr.items():
                term_vals.setdefault(t, []).append(val)
            for cname, cset in target_clades.items():
                if cset in ir:
                    int_vals[cname].append(ir[cset])
            n_trees += 1
    return term_vals, int_vals, n_trees


def matrix_taxon_stats(matrix_path: Path) -> tuple[pd.DataFrame, int]:
    M = pd.read_csv(matrix_path, sep="\t", index_col=0, dtype=str)
    is1 = (M == "1").to_numpy()
    isq = (M == "?").to_numpy()
    col_sums = is1.sum(axis=0)
    singleton_mask = col_sums == 1
    n_total_singletons = int(singleton_mask.sum())
    rows = []
    for idx, taxon in enumerate(M.index):
        reg = "historical" if taxon in HISTORICAL else ("hachijyo" if taxon == "Hachijyo" else ("ryukyu" if taxon in RYUKYU else "mainland"))
        rows.append({
            "taxon": taxon,
            "region": reg,
            "n_singletons": int((is1[idx] & singleton_mask).sum()),
            "n_present": int(is1[idx].sum()),
            "frac_missing": round(float(isq[idx].mean()), 4),
        })
    return pd.DataFrame(rows), n_total_singletons


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ucld-dir", type=Path, default=DEFAULT_UCLD_DIR)
    ap.add_argument("--matrix-tsv", type=Path, default=DERIVED / "phase3" / "main_seed42" / "matrix_C.tsv")
    ap.add_argument("--out-dir", type=Path, default=ROOT / "results" / "phase3" / "repilot_v2_seed42" / "ucld_rate_audit")
    ap.add_argument("--stride", type=int, default=2, help="移行後ツリーの間引き間隔 (既定 2: 約 1,000〜2,000 樹/チェーン)")
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    mstats, n_total_singletons = matrix_taxon_stats(args.matrix_tsv)
    all_taxa = set(mstats["taxon"])
    target_clades = {
        "Ryukyuan_10": frozenset(RYUKYU),
        "Northern_Ryukyuan_2": frozenset({"Naze", "Okinawa"}),
        "Southern_Ryukyuan_8": frozenset(RYUKYU - {"Naze", "Okinawa"}),
        "Miyako_4": frozenset({"Hirara", "Ikema", "Irafu", "Tarama"}),
        "Yaeyama_3": frozenset({"Hateruma", "Ishigaki", "Taketomi"}),
        "Yaeyama_Yonaguni_4": frozenset({"Hateruma", "Ishigaki", "Taketomi", "Yonaguni"}),
        "Non_Ryukyuan_49": frozenset(all_taxa - RYUKYU),
        "All_Excl_OldJapanese_58": frozenset(all_taxa - {"OldJapanese"}),
        "Mainland_Modern_Excl_Hachijyo_46": frozenset(all_taxa - RYUKYU - {"Hachijyo", "OldJapanese", "MiddleJapanese"}),
    }

    transitions = {}
    chain_term = {}
    chain_int = {}
    chain_ntrees = {}
    for s in (42, 43):
        cdir = args.ucld_dir / f"chain_seed{s}"
        tr_info = detect_transition(cdir / "stage3a_C_sdollo_ucld_reg.log")
        transitions[f"seed{s}"] = tr_info
        tv, iv, nt = extract_chain_rates(
            cdir / "stage3a_C_sdollo_ucld_reg.trees",
            min_state=tr_info["post_eval_start_state"],
            stride=args.stride,
            target_clades=target_clades,
        )
        chain_term[s] = tv
        chain_int[s] = iv
        chain_ntrees[s] = nt
        print(f"[seed{s}] transition_state={tr_info['transition_state']:,}, "
              f"post_start={tr_info['post_eval_start_state']:,}, parsed_trees={nt}")

    # 末端枝集計
    term_rows = []
    for _, r in mstats.iterrows():
        t = r["taxon"]
        r42 = np.array([x[0] for x in chain_term[42].get(t, [])], dtype=float)
        r43 = np.array([x[0] for x in chain_term[43].get(t, [])], dtype=float)
        b42 = np.array([x[1] for x in chain_term[42].get(t, [])], dtype=float)
        b43 = np.array([x[1] for x in chain_term[43].get(t, [])], dtype=float)
        rc = np.concatenate([r42, r43])
        bc = np.concatenate([b42, b43])
        term_rows.append({
            "taxon": t,
            "region": r["region"],
            "n_singletons": r["n_singletons"],
            "frac_missing": r["frac_missing"],
            "rate_med_combined": round(float(np.median(rc)), 4),
            "rate_iqr_combined": round(float(np.quantile(rc, 0.75) - np.quantile(rc, 0.25)), 4),
            "rate_q025": round(float(np.quantile(rc, 0.025)), 4),
            "rate_q975": round(float(np.quantile(rc, 0.975)), 4),
            "rate_med_seed42": round(float(np.median(r42)), 4),
            "rate_med_seed43": round(float(np.median(r43)), 4),
            "branch_len_med_yr": round(float(np.median(bc)), 1),
        })
    T = pd.DataFrame(term_rows).sort_values("rate_med_combined", ascending=False).reset_index(drop=True)
    T.to_csv(args.out_dir / "terminal_branch_rates.csv", index=False)

    # 内部枝集計
    int_rows = []
    for cname in target_clades:
        v42 = [x[0] for x in chain_int[42][cname]]
        v43 = [x[0] for x in chain_int[43][cname]]
        b42 = [x[1] for x in chain_int[42][cname]]
        b43 = [x[1] for x in chain_int[43][cname]]
        vc = np.array(v42 + v43, dtype=float)
        bc = np.array(b42 + b43, dtype=float)
        int_rows.append({
            "clade": cname,
            "freq_seed42": round(len(v42) / chain_ntrees[42], 4),
            "freq_seed43": round(len(v43) / chain_ntrees[43], 4),
            "rate_med_combined": round(float(np.median(vc)), 4) if len(vc) else None,
            "rate_iqr_combined": round(float(np.quantile(vc, 0.75) - np.quantile(vc, 0.25)), 4) if len(vc) else None,
            "branch_len_med_yr": round(float(np.median(bc)), 1) if len(bc) else None,
        })
    I = pd.DataFrame(int_rows)
    I.to_csv(args.out_dir / "key_internal_branch_rates.csv", index=False)

    # 相関・地域別集計
    rho_c, p_c = stats.spearmanr(T["rate_med_seed42"], T["rate_med_seed43"])
    rho_sing, p_sing = stats.spearmanr(T["rate_med_combined"], T["n_singletons"])
    rho_miss, p_miss = stats.spearmanr(T["rate_med_combined"], T["frac_missing"])
    reg_summ = T.groupby("region").agg(
        n_taxa=("taxon", "count"),
        rate_med_median=("rate_med_combined", "median"),
        rate_med_max=("rate_med_combined", "max"),
        singletons_sum=("n_singletons", "sum"),
        singletons_mean=("n_singletons", "mean"),
    ).round(4).to_dict(orient="index")

    summary = {
        "n_total_singletons_matrix_C": n_total_singletons,
        "trees_parsed": chain_ntrees,
        "transitions": transitions,
        "chain_rate_spearman": {"rho": round(float(rho_c), 4), "p": float(p_c)},
        "rate_vs_singletons_spearman": {"rho": round(float(rho_sing), 4), "p": float(p_sing)},
        "rate_vs_missing_spearman": {"rho": round(float(rho_miss), 4), "p": float(p_miss)},
        "region_summary": reg_summ,
        "top10_fastest_terminal_branches": T.head(10)[["taxon", "region", "rate_med_combined", "n_singletons", "frac_missing", "branch_len_med_yr"]].to_dict(orient="records"),
        "bottom5_slowest_terminal_branches": T.tail(5)[["taxon", "region", "rate_med_combined", "n_singletons", "frac_missing", "branch_len_med_yr"]].to_dict(orient="records"),
    }
    write_json(args.out_dir / "ucld_transition_summary.json", summary)

    print("\n=== Top 12 Fastest Terminal Branches (post-transition UCLD) ===")
    print(T.head(12)[["taxon", "region", "rate_med_combined", "rate_med_seed42", "rate_med_seed43", "n_singletons", "frac_missing", "branch_len_med_yr"]].to_string(index=False))
    print("\n=== Key Internal Branches ===")
    print(I.to_string(index=False))
    print(f"\nChain42 vs Chain43 Spearman: rho={rho_c:.4f} (p={p_c:.2e})")
    print(f"Rate vs Singletons Spearman: rho={rho_sing:.4f} (p={p_sing:.2e}) | total singletons={n_total_singletons}")
    print(f"Rate vs Missing    Spearman: rho={rho_miss:.4f} (p={p_miss:.2e})")
    print("Region summary:", json.dumps(reg_summ, ensure_ascii=False))


if __name__ == "__main__":
    main()
