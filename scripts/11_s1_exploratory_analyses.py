"""発見志向解析 S1（安価な探索）: leejaponic 単独での全地点スクリーニング・語彙版 D 統計・空間回帰・並べ替え検定。

封印済み確認データ (NichiRyuuLex) は一切読み込まない (V7 厳守)。
すべての結果は探索的 (exploratory) として results/discovery_s1/ に保存する。

実装内容:
  1. S1-1 残存スクリーニング (Q1' 八丈・Q3 九州):
     全 47 本土地点（現代本土 46 + 八丈）について、琉球と共有し古典語 (OJ/MJ) にない語数 E_X、
     さらに他の本土地点にもない語数 E_X_unique、観測概念数・割合・パーセンタイルを算出。
  2. S1-2 語彙版 D 統計 (ABBA–BABA) + 概念単位ブロック・ジャックナイフ (Q3 + V5 負の対照):
     P1=Kyoto (感度: Tokyo), P2=九州 7 地点 / 八丈 / 負の対照東北 6 地点,
     P3=Naze / Okinawa / Hirara / Ishigaki / Yonaguni, O=OldJapanese。
     さらに WOLD 借用率 (低借用 vs 高借用) 層別の ABBA/BABA 偏りを集計。
  3. S1-3 空間回帰 + 並べ替え検定 1,000 回 (Q3・Q5・V5):
     - Q3: E_X (および率) ~ log(dist_kyoto + 1) + log(dist_kagoshima + 1)
     - Q5 (方言周圏論): 上代語残存率 ~ log(dist_center + 1) を全 46 本土地点中心で総当たりし、
       京都中心の順位 (上位 5% 判定) と 1,000 回ラベル並べ替え帰無分布を算出。
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DERIVED, ROOT, RYUKYU, load_leejaponic, write_json  # noqa: E402

OUT_DIR = ROOT / "results" / "discovery_s1"
HISTORICAL = {"OldJapanese", "MiddleJapanese"}
KYUSHU = ["Kagoshima", "Miyazaki", "Kumamoto", "Oita", "Nagasaki", "Saga", "Fukuoka"]
TOHOKU_NEG = ["Aomori", "Akita", "Iwate", "Miyagi", "Yamagata", "Fukushima"]
RYUKYU_P3 = ["Naze", "Okinawa", "Hirara", "Ishigaki", "Yonaguni"]


def haversine_km(lat1: float, lon1: float, lat2: float, lon2: float) -> float:
    r = 6371.0
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp = math.radians(lat2 - lat1)
    dl = math.radians(lon2 - lon1)
    a = math.sin(dp / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2 * r * math.asin(math.sqrt(a))


def load_masked_cognate_sets() -> tuple[pd.DataFrame, dict[tuple[str, str], set[int]], pd.DataFrame, pd.DataFrame]:
    """Dataset C（16 語形マスク適用）の (Language_ID, Parameter_ID) -> set[cogid] を構築する。"""
    df, _ = load_leejaponic()
    df["ID"] = df["ID"].astype(str)
    mask_tsv = DERIVED / "phase3" / "main_seed42" / "borrowing_mask.tsv"
    mask = pd.read_csv(mask_tsv, sep="\t", dtype={"Form_ID": str})
    masked_ids = set(mask.loc[mask["mask"], "Form_ID"])
    df_c = df[~df["ID"].isin(masked_ids)].copy()

    cog_map: dict[tuple[str, str], set[int]] = {}
    for (lang, param), g in df_c.groupby(["Language_ID", "Parameter_ID"]):
        cog_map[(str(lang), str(param))] = set(g["cogid"].astype(int))

    coords = pd.read_csv(ROOT / "data" / "leejaponic_coordinates.csv")
    wold = pd.read_csv(ROOT / "data" / "leejaponic_wold_borrowing.csv")
    return df_c, cog_map, coords, wold


def run_s1_1_retention_screening(cog_map: dict, coords: pd.DataFrame, wold: pd.DataFrame) -> pd.DataFrame:
    """S1-1: 全 47 本土地点（現代 46 + 八丈）の琉球超過共有 E_X・単独共有 E_X_unique・上代語残存率。"""
    classical_12 = set(wold.loc[wold["is_classical_only_12"], "ID"])
    concepts = sorted(c for c in wold["ID"].unique() if c not in classical_12)
    mainland_47 = sorted(t for t in coords["Language_ID"] if t not in RYUKYU and t not in HISTORICAL)
    ryukyu_10 = sorted(RYUKYU)

    # 概念ごとの琉球・古典語・本土全体（対象以外）の同源集合を前計算
    ryukyu_cogs = {c: set().union(*(cog_map.get((r, c), set()) for r in ryukyu_10)) for c in concepts}
    oj_cogs = {c: cog_map.get(("OldJapanese", c), set()) for c in concepts}
    mj_cogs = {c: cog_map.get(("MiddleJapanese", c), set()) for c in concepts}
    classical_cogs = {c: oj_cogs[c] | mj_cogs[c] for c in concepts}

    rows = []
    for x in mainland_47:
        other_m = [m for m in mainland_47 if m != x]
        n_obs = 0
        n_obs_oj = 0
        e_x = 0
        e_x_unique = 0
        oj_ret = 0
        for c in concepts:
            cx = cog_map.get((x, c), set())
            if not cx:
                continue
            n_obs += 1
            if oj_cogs[c]:
                n_obs_oj += 1
                if cx & oj_cogs[c]:
                    oj_ret += 1
            # 琉球と共有し、上代・中世日本語にはない同源集合
            shared_ryu_non_class = (cx & ryukyu_cogs[c]) - classical_cogs[c]
            if shared_ryu_non_class:
                e_x += 1
                other_cogs = set().union(*(cog_map.get((m, c), set()) for m in other_m))
                if shared_ryu_non_class - other_cogs:
                    e_x_unique += 1
        rows.append({
            "Language_ID": x,
            "is_hachijyo": x == "Hachijyo",
            "n_concepts_obs": n_obs,
            "E_X": e_x,
            "E_X_rate": round(e_x / n_obs, 5) if n_obs else np.nan,
            "E_X_unique": e_x_unique,
            "n_obs_with_OJ": n_obs_oj,
            "oj_retention_count": oj_ret,
            "oj_retention_rate": round(oj_ret / n_obs_oj, 5) if n_obs_oj else np.nan,
        })
    res = pd.DataFrame(rows).merge(coords, on="Language_ID", how="left")
    res["E_X_percentile"] = res["E_X"].rank(pct=True).round(4)
    res["E_X_unique_percentile"] = res["E_X_unique"].rank(pct=True).round(4)
    res = res.sort_values(["E_X", "E_X_unique"], ascending=[False, False]).reset_index(drop=True)
    res.to_csv(OUT_DIR / "s1_1_retention_screening.csv", index=False)
    return res


def lexical_d_stat(cog_map: dict, concepts: list[str], p1: str, p2: str, p3: str, o: str,
                   wold_map: dict[str, float]) -> dict:
    """語彙版 ABBA-BABA D 統計と概念単位ブロック・ジャックナイフ。
    各概念 c の全同源集合 k について二値 (0/1) 存在パターン (p1, p2, p3, o) を評価:
      ABBA: (0, 1, 1, 0) または (1, 0, 0, 1) -> P2 と P3 が派生/共有
      BABA: (1, 0, 1, 0) または (0, 1, 0, 1) -> P1 と P3 が派生/共有
    """
    per_c_abba = []
    per_c_baba = []
    used_concepts = []
    low_b_abba, low_b_baba = 0, 0
    high_b_abba, high_b_baba = 0, 0

    for c in concepts:
        s1, s2, s3, so = cog_map.get((p1, c)), cog_map.get((p2, c)), cog_map.get((p3, c)), cog_map.get((o, c))
        if not (s1 and s2 and s3 and so):
            continue
        all_k = s1 | s2 | s3 | so
        abba_c, baba_c = 0, 0
        for k in all_k:
            b1, b2, b3, bo = int(k in s1), int(k in s2), int(k in s3), int(k in so)
            if (b1 == 0 and b2 == 1 and b3 == 1 and bo == 0) or (b1 == 1 and b2 == 0 and b3 == 0 and bo == 1):
                abba_c += 1
            elif (b1 == 1 and b2 == 0 and b3 == 1 and bo == 0) or (b1 == 0 and b2 == 1 and b3 == 0 and bo == 1):
                baba_c += 1
        per_c_abba.append(abba_c)
        per_c_baba.append(baba_c)
        used_concepts.append(c)
        bs = wold_map.get(c, np.nan)
        if not np.isnan(bs):
            if bs <= 0.15:
                low_b_abba += abba_c
                low_b_baba += baba_c
            else:
                high_b_abba += abba_c
                high_b_baba += baba_c

    a = np.array(per_c_abba, dtype=float)
    b = np.array(per_c_baba, dtype=float)
    tot_a, tot_b = float(a.sum()), float(b.sum())
    denom = tot_a + tot_b
    d_val = (tot_a - tot_b) / denom if denom > 0 else np.nan

    # 概念単位ブロック・ジャックナイフ (leave-one-concept-out)
    n_c = len(a)
    jk = []
    for i in range(n_c):
        ai = tot_a - a[i]
        bi = tot_b - b[i]
        if ai + bi > 0:
            jk.append((ai - bi) / (ai + bi))
    jk_arr = np.array(jk, dtype=float)
    if len(jk_arr) > 1:
        m = len(jk_arr)
        jk_mean = jk_arr.mean()
        se = math.sqrt(((m - 1) / m) * np.sum((jk_arr - jk_mean) ** 2))
        z = d_val / se if se > 0 else np.nan
        pval = float(2 * (1 - stats.norm.cdf(abs(z)))) if not np.isnan(z) else np.nan
    else:
        se, z, pval = np.nan, np.nan, np.nan

    return {
        "P1": p1, "P2": p2, "P3": p3, "O": o,
        "n_concepts": n_c,
        "ABBA": int(tot_a), "BABA": int(tot_b),
        "D": round(d_val, 4) if not np.isnan(d_val) else None,
        "SE_jackknife": round(se, 4) if not np.isnan(se) else None,
        "Z": round(z, 3) if not np.isnan(z) else None,
        "p_value": round(pval, 5) if not np.isnan(pval) else None,
        "low_borrow_ABBA": low_b_abba, "low_borrow_BABA": low_b_baba,
        "high_borrow_ABBA": high_b_abba, "high_borrow_BABA": high_b_baba,
    }


def run_s1_2_d_statistics(cog_map: dict, wold: pd.DataFrame) -> pd.DataFrame:
    """S1-2: Q3（九州・琉球）＋八丈＋V5 負の対照（東北・琉球）の語彙版 D 統計。"""
    classical_12 = set(wold.loc[wold["is_classical_only_12"], "ID"])
    concepts = sorted(c for c in wold["ID"].unique() if c not in classical_12)
    wold_map = dict(zip(wold["ID"], wold["wold_borrowed_score"]))

    p2_groups = (
        [(t, "kyushu") for t in KYUSHU]
        + [("Hachijyo", "hachijyo")]
        + [(t, "tohoku_neg_ctrl") for t in TOHOKU_NEG]
    )
    rows = []
    for p1 in ("Kyoto", "Tokyo"):
        for p2, grp in p2_groups:
            for p3 in RYUKYU_P3:
                r = lexical_d_stat(cog_map, concepts, p1, p2, p3, "OldJapanese", wold_map)
                r["P2_group"] = grp
                rows.append(r)
    df = pd.DataFrame(rows)
    df.to_csv(OUT_DIR / "s1_2_lexical_d_statistics.csv", index=False)
    return df


def ols_two_pred(y: np.ndarray, x1: np.ndarray, x2: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """y ~ 1 + x1 + x2 の OLS 係数・t値・p値・R^2 を返す。"""
    X = np.column_stack([np.ones_like(y), x1, x2])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    yhat = X @ beta
    resid = y - yhat
    n, k = X.shape
    s2 = float(np.sum(resid ** 2) / (n - k))
    cov = s2 * np.linalg.inv(X.T @ X)
    se = np.sqrt(np.diag(cov))
    tvals = beta / se
    pvals = 2 * (1 - stats.t.cdf(np.abs(tvals), df=n - k))
    r2 = 1.0 - float(np.sum(resid ** 2) / np.sum((y - y.mean()) ** 2))
    return beta, tvals, pvals, r2


def run_s1_3_spatial_regressions(screen_df: pd.DataFrame, coords: pd.DataFrame, n_perm: int = 1000) -> dict:
    """S1-3: Q3 周辺性/接近回帰 + Q5 方言周圏論の全地点中心並べ替え検定 (V5, 1,000回)。"""
    rng = np.random.default_rng(42)
    m46 = screen_df[~screen_df["is_hachijyo"]].copy().reset_index(drop=True)
    y_ex = m46["E_X_rate"].to_numpy(dtype=float)
    x_kyoto = np.log1p(m46["dist_kyoto_km"].to_numpy(dtype=float))
    x_kago = np.log1p(m46["dist_kagoshima_km"].to_numpy(dtype=float))

    beta, tvals, pvals, r2 = ols_two_pred(y_ex, x_kyoto, x_kago)
    # 1,000 回ラベル並べ替え (V5)
    perm_b_kyoto = np.empty(n_perm)
    perm_b_kago = np.empty(n_perm)
    for i in range(n_perm):
        yp = rng.permutation(y_ex)
        bp, *_ = ols_two_pred(yp, x_kyoto, x_kago)
        perm_b_kyoto[i] = bp[1]
        perm_b_kago[i] = bp[2]
    p_perm_kyoto = float((np.abs(perm_b_kyoto) >= abs(beta[1])).mean())
    p_perm_kago = float((np.abs(perm_b_kago) >= abs(beta[2])).mean())

    # Q5 方言周圏論: 上代語残存率 ~ log(dist_center + 1) を全 46 本土地点中心で評価
    y_oj = m46["oj_retention_rate"].to_numpy(dtype=float)
    lats = m46["Latitude"].to_numpy(dtype=float)
    lons = m46["Longitude"].to_numpy(dtype=float)
    center_rows = []
    for i in range(len(m46)):
        dists = np.array([haversine_km(lats[j], lons[j], lats[i], lons[i]) for j in range(len(m46))])
        lx = np.log1p(dists)
        r_val, p_val = stats.pearsonr(lx, y_oj)
        slope = float(np.polyfit(lx, y_oj, 1)[0])
        center_rows.append({
            "center_taxon": m46.loc[i, "Language_ID"],
            "pearson_r": round(float(r_val), 4),
            "slope": round(slope, 5),
            "p_value": round(float(p_val), 5),
        })
    cdf = pd.DataFrame(center_rows).sort_values("pearson_r", ascending=False).reset_index(drop=True)
    cdf["rank_pos_r"] = np.arange(1, len(cdf) + 1)
    cdf["top_pct"] = (cdf["rank_pos_r"] / len(cdf)).round(4)
    cdf.to_csv(OUT_DIR / "s1_3_q5_center_sweep.csv", index=False)

    # 京都中心の 1,000 回並べ替え検定 (V5)
    kyoto_r = float(cdf.loc[cdf["center_taxon"] == "Kyoto", "pearson_r"].iloc[0])
    kyoto_rank = int(cdf.loc[cdf["center_taxon"] == "Kyoto", "rank_pos_r"].iloc[0])
    kyoto_top_pct = float(cdf.loc[cdf["center_taxon"] == "Kyoto", "top_pct"].iloc[0])
    perm_r_q5 = np.array([stats.pearsonr(x_kyoto, rng.permutation(y_oj))[0] for _ in range(n_perm)])
    p_perm_q5_kyoto = float((perm_r_q5 >= kyoto_r).mean())

    # Q3 の京都中心 vs 全地点中心並べ替えも確認 (E_X_rate ~ log(dist_center+1))
    q3_center_r = []
    for i in range(len(m46)):
        dists = np.array([haversine_km(lats[j], lons[j], lats[i], lons[i]) for j in range(len(m46))])
        r_val, _ = stats.pearsonr(np.log1p(dists), y_ex)
        q3_center_r.append((m46.loc[i, "Language_ID"], float(r_val)))
    q3_center_r.sort(key=lambda x: x[1], reverse=True)
    q3_kyoto_rank = next(idx + 1 for idx, (nm, _) in enumerate(q3_center_r) if nm == "Kyoto")

    out = {
        "n_mainland_modern": int(len(m46)),
        "n_permutations": n_perm,
        "Q3_regression_EX_rate_on_Kyoto_and_Kagoshima": {
            "R2": round(r2, 4),
            "beta_log_dist_kyoto": round(float(beta[1]), 5),
            "t_kyoto": round(float(tvals[1]), 3),
            "p_ols_kyoto": round(float(pvals[1]), 5),
            "p_perm_kyoto_2sided": round(p_perm_kyoto, 4),
            "beta_log_dist_kagoshima": round(float(beta[2]), 5),
            "t_kagoshima": round(float(tvals[2]), 3),
            "p_ols_kagoshima": round(float(pvals[2]), 5),
            "p_perm_kagoshima_2sided": round(p_perm_kago, 4),
            "kyoto_center_rank_for_EX_rate": q3_kyoto_rank,
            "top3_centers_for_EX_rate": [(nm, round(rv, 4)) for nm, rv in q3_center_r[:3]],
        },
        "Q5_dialect_concentric_OJ_retention": {
            "kyoto_pearson_r": kyoto_r,
            "kyoto_rank_of_46": kyoto_rank,
            "kyoto_top_pct": kyoto_top_pct,
            "p_perm_kyoto_1sided_pos": round(p_perm_q5_kyoto, 4),
            "top5_centers": cdf.head(5)[["center_taxon", "pearson_r", "p_value", "rank_pos_r"]].to_dict(orient="records"),
        },
    }
    write_json(OUT_DIR / "s1_3_spatial_regression_summary.json", out)
    return out


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    _, cog_map, coords, wold = load_masked_cognate_sets()

    screen_df = run_s1_1_retention_screening(cog_map, coords, wold)
    d_df = run_s1_2_d_statistics(cog_map, wold)
    sp = run_s1_3_spatial_regressions(screen_df, coords, n_perm=1000)

    # S1 Go 条件: 少なくとも一つの統計量が並べ替えの 95% 帰無を超えるか
    s1_go = (
        sp["Q3_regression_EX_rate_on_Kyoto_and_Kagoshima"]["p_perm_kyoto_2sided"] < 0.05
        or sp["Q3_regression_EX_rate_on_Kyoto_and_Kagoshima"]["p_perm_kagoshima_2sided"] < 0.05
        or sp["Q5_dialect_concentric_OJ_retention"]["p_perm_kyoto_1sided_pos"] < 0.05
    )

    # 要約サマリ出力
    hach = screen_df.loc[screen_df["Language_ID"] == "Hachijyo"].iloc[0]
    ky_sub = d_df[(d_df["P1"] == "Kyoto") & (d_df["P2_group"] == "kyushu")]
    to_sub = d_df[(d_df["P1"] == "Kyoto") & (d_df["P2_group"] == "tohoku_neg_ctrl")]
    ha_sub = d_df[(d_df["P1"] == "Kyoto") & (d_df["P2_group"] == "hachijyo")]

    summary = {
        "stage": "S1_EXPLORATORY_ON_LEEJAPONIC_ONLY",
        "sealed_nichiryuulex_touched": False,
        "s1_go_exceeds_95pct_perm_null": bool(s1_go),
        "S1_1_Hachijyo": {
            "E_X": int(hach["E_X"]), "E_X_rate": float(hach["E_X_rate"]),
            "E_X_percentile": float(hach["E_X_percentile"]),
            "E_X_unique": int(hach["E_X_unique"]), "E_X_unique_percentile": float(hach["E_X_unique_percentile"]),
        },
        "S1_1_top5_EX": screen_df.head(5)[["Language_ID", "E_X", "E_X_rate", "E_X_unique"]].to_dict(orient="records"),
        "S1_2_D_stat_Kyoto_ref": {
            "kyushu_max_Z": round(float(ky_sub["Z"].max()), 3),
            "kyushu_n_Z_ge_3": int((ky_sub["Z"] >= 3.0).sum()),
            "kyushu_n_total": int(len(ky_sub)),
            "kyushu_top3": ky_sub.sort_values("Z", ascending=False).head(3)[["P2", "P3", "ABBA", "BABA", "D", "Z", "low_borrow_ABBA", "low_borrow_BABA", "high_borrow_ABBA", "high_borrow_BABA"]].to_dict(orient="records"),
            "tohoku_neg_ctrl_max_abs_Z": round(float(to_sub["Z"].abs().max()), 3),
            "tohoku_neg_ctrl_n_absZ_ge_2": int((to_sub["Z"].abs() >= 2.0).sum()),
            "hachijyo_max_Z": round(float(ha_sub["Z"].max()), 3),
        },
        "S1_3_spatial": sp,
    }
    write_json(OUT_DIR / "s1_exploratory_summary.json", summary)
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
