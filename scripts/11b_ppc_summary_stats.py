"""発見志向解析 S1-4 (V2 事後予測チェック PPC) 統計量モジュールおよび観測値算出。

設計書 4 章 V2 で定義された 7 種の PPC 統計量を、任意の二値同源マトリクス (taxa x cognate_sets, '0'/'1'/'?')
から同一手順で算出する再利用可能モジュール。S2 以降の 500 回事後予測シミュレーションで直接 import して使用する。

7 種の統計量:
  1. 地点ごとの単独集合数 (singleton counts) および地域別合計
  2. 古典語 (OldJapanese・MiddleJapanese) のみが共有し現代 57 変種にない集合数
  3. 地点間語彙距離行列（共有観測列での Jaccard/非同源距離）と観測距離との相関用ベクトル
  4. 本土 46 地点・琉球 10 地点の層別 Delta score（四つ組樹状性、Holland et al. 2002）
  5. 概念ごとの同源集合数 K の分布（平均・標準偏差・中央値・最大）
  6. OldJapanese–Kyoto 語彙距離
  7. MiddleJapanese–Tokyo 語彙距離

あわせて、S2 モデル検証で使う 3 データ版 (C, C-12, C-12-10) の観測値ベースラインを算出・保存する。
"""
from __future__ import annotations

import itertools
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DERIVED, ROOT, RYUKYU, load_leejaponic, write_json  # noqa: E402
from phase3_common import presence_matrix  # noqa: E402

HISTORICAL = {"OldJapanese", "MiddleJapanese"}
CLASSICAL_ONLY_12 = {
    "125_toflow", "132_thou", "135_twenty", "166_onehundred",
    "188_lake", "199_if", "32_tochoose", "60_liver",
    "63_sharp", "76_fifty", "88_tosqueeze", "97_onethousand",
}


def pairwise_hamming_dist(M: pd.DataFrame) -> pd.DataFrame:
    """'0'/'1'/'?' 行列から共有非欠測サイト上の正規化不一致距離 (Hamming) を計算する。"""
    taxa = list(M.index)
    arr = M.to_numpy()
    is1 = arr == "1"
    is0 = arr == "0"
    obs = is1 | is0
    n = len(taxa)
    D = np.zeros((n, n), dtype=float)
    for i in range(n):
        for j in range(i + 1, n):
            both = obs[i] & obs[j]
            denom = int(both.sum())
            if denom == 0:
                d = np.nan
            else:
                # 1-0 不一致または Jaccard 的な非同源度: ここでは観測された '1' のうち共有されない割合
                union1 = int((both & (is1[i] | is1[j])).sum())
                inter1 = int((both & is1[i] & is1[j]).sum())
                d = 1.0 - (inter1 / union1) if union1 > 0 else 0.0
            D[i, j] = D[j, i] = d
    return pd.DataFrame(D, index=taxa, columns=taxa)


def delta_score(D: np.ndarray, max_quartets: int = 20000, seed: int = 42) -> float:
    """Holland et al. (2002) の平均 Delta score。変種数が多い場合は決定的サンプリングで高速計算。"""
    n = D.shape[0]
    if n < 4:
        return float("nan")
    total_q = (n * (n - 1) * (n - 2) * (n - 3)) // 24
    if total_q <= max_quartets:
        quartets = list(itertools.combinations(range(n), 4))
    else:
        rng = np.random.default_rng(seed)
        quartets = [tuple(sorted(rng.choice(n, size=4, replace=False))) for _ in range(max_quartets)]
    deltas = []
    for a, b, c, d in quartets:
        s1 = D[a, b] + D[c, d]
        s2 = D[a, c] + D[b, d]
        s3 = D[a, d] + D[b, c]
        vals = sorted([s1, s2, s3])
        denom = vals[2] - vals[0]
        if denom > 0 and not np.isnan(denom):
            deltas.append((vals[2] - vals[1]) / denom)
    return float(np.mean(deltas)) if deltas else float("nan")


def compute_ppc_stats(M: pd.DataFrame, concept_of_col: dict[str, str] | None = None) -> dict:
    """二値マトリクス M (taxa x cols) から V2 の 7 統計量を算出する。"""
    taxa = list(M.index)
    is1 = (M == "1").to_numpy()
    col_sums = is1.sum(axis=0)
    singleton_mask = col_sums == 1
    singletons_per_taxon = {t: int((is1[i] & singleton_mask).sum()) for i, t in enumerate(taxa)}

    # 古典語のみ共有集合数 (OJ=1 & MJ=1 & 現代57変種すべて != 1)
    idx_map = {t: i for i, t in enumerate(taxa)}
    if "OldJapanese" in idx_map and "MiddleJapanese" in idx_map:
        extant_idx = [i for i, t in enumerate(taxa) if t not in HISTORICAL]
        oj1 = is1[idx_map["OldJapanese"]]
        mj1 = is1[idx_map["MiddleJapanese"]]
        ext_any1 = is1[extant_idx].any(axis=0)
        n_classical_only_shared = int((oj1 & mj1 & ~ext_any1).sum())
    else:
        n_classical_only_shared = None

    # 距離行列と特定ペア距離
    D_df = pairwise_hamming_dist(M)
    d_oj_kyoto = float(D_df.loc["OldJapanese", "Kyoto"]) if ("OldJapanese" in D_df.index and "Kyoto" in D_df.index) else None
    d_mj_tokyo = float(D_df.loc["MiddleJapanese", "Tokyo"]) if ("MiddleJapanese" in D_df.index and "Tokyo" in D_df.index) else None

    # 層別 Delta score (本土現代 46 / 琉球 10)
    m46_taxa = [t for t in taxa if t not in RYUKYU and t not in HISTORICAL and t != "Hachijyo"]
    ryu_taxa = [t for t in taxa if t in RYUKYU]
    delta_m46 = delta_score(D_df.loc[m46_taxa, m46_taxa].to_numpy())
    delta_ryu = delta_score(D_df.loc[ryu_taxa, ryu_taxa].to_numpy())

    # 概念ごとの同源集合数 K の分布
    k_stats = None
    if concept_of_col is not None:
        present_cols = [c for c, s in zip(M.columns, col_sums) if s > 0]
        k_counts = pd.Series([concept_of_col[c] for c in present_cols if c in concept_of_col]).value_counts()
        k_stats = {
            "n_concepts_with_data": int(len(k_counts)),
            "K_mean": round(float(k_counts.mean()), 4),
            "K_sd": round(float(k_counts.std()), 4),
            "K_median": float(k_counts.median()),
            "K_max": int(k_counts.max()),
        }

    return {
        "n_taxa": len(taxa),
        "n_cols": int(M.shape[1]),
        "total_singletons": int(singleton_mask.sum()),
        "singletons_ryukyu_sum": int(sum(singletons_per_taxon[t] for t in ryu_taxa)),
        "singletons_mainland46_sum": int(sum(singletons_per_taxon[t] for t in m46_taxa)),
        "singletons_hachijyo": singletons_per_taxon.get("Hachijyo"),
        "singletons_historical_sum": int(sum(singletons_per_taxon.get(t, 0) for t in HISTORICAL)),
        "n_classical_only_shared_sets": n_classical_only_shared,
        "dist_OJ_Kyoto": round(d_oj_kyoto, 4) if d_oj_kyoto is not None else None,
        "dist_MJ_Tokyo": round(d_mj_tokyo, 4) if d_mj_tokyo is not None else None,
        "delta_mainland46": round(delta_m46, 4),
        "delta_ryukyu10": round(delta_ryu, 4),
        "concept_K_distribution": k_stats,
    }


def main() -> None:
    out_dir = ROOT / "results" / "discovery_s1"
    out_dir.mkdir(parents=True, exist_ok=True)
    df, _ = load_leejaponic()
    df["ID"] = df["ID"].astype(str)
    mask = pd.read_csv(DERIVED / "phase3" / "main_seed42" / "borrowing_mask.tsv", sep="\t", dtype={"Form_ID": str})
    masked_ids = set(mask.loc[mask["mask"], "Form_ID"])
    taxa = sorted(df["Language_ID"].unique())

    # 3 データ版: C, C-12 (古典語のみ 12 概念除外), C-12-10 (さらに古典語のみ共有 10 列除外)
    def make_col_map(sub_df: pd.DataFrame, M: pd.DataFrame) -> dict[str, str]:
        c2p = dict(zip(sub_df["cogid"].astype(str), sub_df["Parameter_ID"].astype(str)))
        u_cogs = sorted(sub_df.loc[~sub_df["ID"].isin(masked_ids), "cogid"].unique())
        if len(u_cogs) == len(M.columns):
            return {c: c2p[str(u)] for c, u in zip(M.columns, u_cogs)}
        return {c: c2p[str(c).split("_")[-1]] for c in M.columns if str(c).split("_")[-1] in c2p}

    M_c, _ = presence_matrix(df, "cogid", taxa, masked_ids)
    map_c = make_col_map(df, M_c)

    df_c12 = df[~df["Parameter_ID"].isin(CLASSICAL_ONLY_12)].copy()
    M_c12, _ = presence_matrix(df_c12, "cogid", taxa, masked_ids)
    map_c12 = make_col_map(df_c12, M_c12)

    # C-12-10: 古典語のみ共有列を除去
    is1_c12 = (M_c12 == "1").to_numpy()
    idx_map = {t: i for i, t in enumerate(M_c12.index)}
    ext_idx = [i for i, t in enumerate(M_c12.index) if t not in HISTORICAL]
    class_shared_mask = is1_c12[idx_map["OldJapanese"]] & is1_c12[idx_map["MiddleJapanese"]] & ~is1_c12[ext_idx].any(axis=0)
    M_c12_10 = M_c12.loc[:, ~class_shared_mask].copy()

    obs = {
        "C": compute_ppc_stats(M_c, map_c),
        "C_minus_12": compute_ppc_stats(M_c12, map_c12),
        "C_minus_12_minus_10": compute_ppc_stats(M_c12_10, map_c12),
    }
    write_json(out_dir / "s1_4_ppc_observed_baselines.json", obs)
    print(json.dumps(obs, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
