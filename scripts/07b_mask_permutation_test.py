"""第3フェーズ 07b: 借用マスクによる Delta score / Q-residual 変化の無作為マスク参照分布検証 (H1対応)。

評価メモ (2026-12-12) H1 の指摘:
  「C - A の Delta 差（琉球10変種で -0.0106、3B語彙で -0.0072）が偶然の幅を超えているか、
   同数の語形を同じ地域・変種分布から無作為にマスクした参照分布（1,000回）と比較すべき」

方法:
  - 対象サブセット:
    1. ryukyu_10 (琉球10変種: A_ryukyu vs C_ryukyu)
    2. stage3b_lex_9 (Stage 3B 語彙 9変種: A_3B_lex vs C_3B_lex)
  - 観測マスクで A → C において '1' から '?' に変わったセル数を変種ごとに数え、
    各変種で同数の '1' セルを無作為に選んで '?' に置き換える操作を N=1,000 回 (seed=42) 反復する。
  - 各反復で欠測除外 Jaccard 距離 → 全四つ組の Delta score (Holland et al. 2002) と
    Q-residual (Gray et al. 2010) を計算し、観測された変化量 (C - A) の片側経験 p 値
    (P(null_diff <= obs_diff)) および 95% 参照区間を算出する。

出力:
  results/phase3/main_seed42/neighbornet/mask_permutation_test.json
  results/phase3/main_seed42/neighbornet/mask_permutation_test.csv
"""
from __future__ import annotations

import argparse
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

from common import DERIVED, ROOT, RYUKYU, write_json


def jaccard_dist_matrix(mat: np.ndarray) -> np.ndarray:
    """mat: (n_taxa, n_cols) with values 1 (present), 0 (absent), -1 (missing)."""
    n = mat.shape[0]
    pres = (mat == 1)
    obs = (mat != -1)
    D = np.zeros((n, n), dtype=float)
    for i in range(n):
        for j in range(i + 1, n):
            both = obs[i] & obs[j]
            pi, pj = pres[i] & both, pres[j] & both
            n11 = int((pi & pj).sum())
            denom = int((pi | pj).sum())
            d = 0.0 if denom == 0 else 1.0 - n11 / denom
            D[i, j] = D[j, i] = d
    return D


def delta_and_q(D: np.ndarray) -> tuple[float, float]:
    n = D.shape[0]
    tri = D[np.triu_indices(n, 1)]
    mean_d = float(tri.mean())
    Dn = D / mean_d if mean_d > 0 else D
    deltas = []
    qs = []
    for a, b, c, d in combinations(range(n), 4):
        s1, s2, s3 = sorted((D[a, b] + D[c, d], D[a, c] + D[b, d], D[a, d] + D[b, c]))
        deltas.append(0.0 if s3 == s1 else (s3 - s2) / (s3 - s1))
        n1, n2, n3 = sorted((Dn[a, b] + Dn[c, d], Dn[a, c] + Dn[b, d], Dn[a, d] + Dn[b, c]))
        qs.append((n3 - n2) ** 2)
    return float(np.mean(deltas)), float(np.mean(qs))


def encode_matrix(df: pd.DataFrame) -> np.ndarray:
    arr = np.full(df.shape, -1, dtype=np.int8)
    s = df.astype(str).to_numpy()
    arr[s == "1"] = 1
    arr[s == "0"] = 0
    return arr


def run_permutation(name: str, df_a: pd.DataFrame, df_c: pd.DataFrame, n_perm: int, seed: int) -> dict:
    # Align columns (A and C share the same 677 columns, subset to active columns in A)
    cols = [c for c in df_a.columns if c in df_c.columns and (df_a[c].astype(str) == "1").any()]
    A = encode_matrix(df_a[cols])
    C = encode_matrix(df_c[cols])

    # Identify exact cells masked from '1' in A to '?' (-1) in C per taxon
    masked_cells = (A == 1) & (C == -1)
    per_taxon_k = masked_cells.sum(axis=1)
    total_masked_cells = int(per_taxon_k.sum())

    dA, qA = delta_and_q(jaccard_dist_matrix(A))
    dC, qC = delta_and_q(jaccard_dist_matrix(C))
    obs_dd = dC - dA
    obs_dq = qC - qA

    rng = np.random.default_rng(seed)
    ones_idx = [np.where(A[i] == 1)[0] for i in range(A.shape[0])]

    null_dd = np.empty(n_perm, dtype=float)
    null_dq = np.empty(n_perm, dtype=float)
    for r in range(n_perm):
        M = A.copy()
        for i, k in enumerate(per_taxon_k):
            if k > 0 and len(ones_idx[i]) >= k:
                chosen = rng.choice(ones_idx[i], size=int(k), replace=False)
                M[i, chosen] = -1
        dM, qM = delta_and_q(jaccard_dist_matrix(M))
        null_dd[r] = dM - dA
        null_dq[r] = qM - qA

    # One-sided empirical p-value: proportion of null diffs <= observed diff (more negative = stronger tree-likeness improvement)
    p_delta = float((np.sum(null_dd <= obs_dd) + 1) / (n_perm + 1))
    p_q = float((np.sum(null_dq <= obs_dq) + 1) / (n_perm + 1))

    return {
        "subset": name,
        "n_taxa": int(A.shape[0]),
        "n_cols": int(A.shape[1]),
        "n_masked_cells": total_masked_cells,
        "n_perm": n_perm,
        "seed": seed,
        "delta_A": round(dA, 6),
        "delta_C": round(dC, 6),
        "obs_delta_diff": round(obs_dd, 6),
        "null_delta_diff_mean": round(float(null_dd.mean()), 6),
        "null_delta_diff_sd": round(float(null_dd.std(ddof=1)), 6),
        "null_delta_diff_q025": round(float(np.quantile(null_dd, 0.025)), 6),
        "null_delta_diff_q975": round(float(np.quantile(null_dd, 0.975)), 6),
        "p_value_delta_le": round(p_delta, 4),
        "q_A": round(qA, 6),
        "q_C": round(qC, 6),
        "obs_q_diff": round(obs_dq, 6),
        "null_q_diff_mean": round(float(null_dq.mean()), 6),
        "null_q_diff_q025": round(float(np.quantile(null_dq, 0.025)), 6),
        "null_q_diff_q975": round(float(np.quantile(null_dq, 0.975)), 6),
        "p_value_q_le": round(p_q, 4),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="main_seed42")
    ap.add_argument("--n-perm", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    der = DERIVED / "phase3" / args.tag
    out_dir = ROOT / "results" / "phase3" / args.tag / "neighbornet"
    df_a = pd.read_csv(der / "matrix_A.tsv", sep="\t", index_col=0)
    df_c = pd.read_csv(der / "matrix_C.tsv", sep="\t", index_col=0)
    df_3b_c = pd.read_csv(der / "matrix_3B_lex.tsv", sep="\t", index_col=0)

    ryu = [t for t in df_a.index if t in RYUKYU]
    taxa_3b = list(df_3b_c.index)

    res = [
        run_permutation("ryukyu_10", df_a.loc[ryu], df_c.loc[ryu], args.n_perm, args.seed),
        run_permutation("stage3b_lex_9", df_a.loc[taxa_3b], df_c.loc[taxa_3b], args.n_perm, args.seed),
    ]

    write_json(out_dir / "mask_permutation_test.json", {"tag": args.tag, "results": res})
    pd.DataFrame(res).to_csv(out_dir / "mask_permutation_test.csv", index=False)
    print(pd.DataFrame(res)[["subset", "n_masked_cells", "delta_A", "delta_C", "obs_delta_diff",
                             "null_delta_diff_mean", "null_delta_diff_q025", "p_value_delta_le",
                             "obs_q_diff", "p_value_q_le"]].to_string(index=False))


if __name__ == "__main__":
    main()
