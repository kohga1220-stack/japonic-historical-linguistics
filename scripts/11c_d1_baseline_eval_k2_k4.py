"""D1 旧設計基準値の機械評価:
  1. prior_only_seed201 (20M) の TreeHeight / deathRate.SDollo ESS >= 200 確認
  2. chain_seed101 / chain_seed102 (各 20M, burn-in 25%) の M1〜M3 (S 収束時点) 判定
  3. 設計書 4 章 V0 既知の答え検査 K2 (東京-京都 MRCA), K3 (北海道親ノード), K4 (中世語位置) の算出

※ 封印済み確認データ (NichiRyuuLex) は一切読み込まない。既存出力は読み取り専用で上書きしない。
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ROOT, RYUKYU, write_json  # noqa: E402
import importlib.util

_spec = importlib.util.spec_from_file_location("ev09", Path(__file__).resolve().parent / "09_evaluate_beast2_trees.py")
ev09 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ev09)

PROD_DRIVE = Path(
    "/Users/mitsuhashikouga/Library/CloudStorage/GoogleDrive-kohga1220@gmail.com/"
    "マイドライブ/comp-hist-ling/phase3_beast2/production_strict_4x20M_v2.3"
)
OUT_DIR = ROOT / "results" / "phase3" / "production_strict_101_102_v2.3"
HISTORICAL = {"OldJapanese", "MiddleJapanese"}


def check_m1_m3(log_path: Path, burnin_frac: float = 0.25) -> dict:
    df = pd.read_csv(log_path, sep="\t", comment="#")
    max_s = int(df["Sample"].max())
    burnin_step = int(max_s * burnin_frac)
    post = df[df["Sample"] >= burnin_step]
    ll_mean = float(post["likelihood"].mean())
    th_lt_2000 = int((post["TreeHeight"] < 2000.0).sum())
    m1_pass = th_lt_2000 == 0

    # M3: S = その時点以降、likelihood の直近100標本移動平均 >= (ll_mean - 10) かつ TreeHeight >= 2000 を保つ最初の step
    roll_ll = df["likelihood"].rolling(window=100, min_periods=100).mean().to_numpy()
    th_arr = df["TreeHeight"].to_numpy()
    ok_arr = (~np.isnan(roll_ll)) & (roll_ll >= (ll_mean - 10.0)) & (th_arr >= 2000.0)
    # 末尾から連続して True である区間の先頭を探す
    s_step = None
    if ok_arr[-1]:
        false_idx = np.flatnonzero(~ok_arr)
        first_ok = int(false_idx[-1] + 1) if len(false_idx) else 0
        s_step = int(df["Sample"].iloc[first_ok])
    m3_limit = int(0.8 * burnin_step)
    m3_pass = (s_step is not None) and (s_step <= m3_limit)

    ymask = df["TreeHeight"] < 2000.0
    young_end = int(df.loc[ymask, "Sample"].max()) if ymask.any() else None
    return {
        "max_sample": max_s,
        "burnin_step": burnin_step,
        "post_mean_likelihood": round(ll_mean, 2),
        "post_TreeHeight_med": round(float(post["TreeHeight"].median()), 1),
        "post_TreeHeight_ci95": [round(float(post["TreeHeight"].quantile(0.025)), 1), round(float(post["TreeHeight"].quantile(0.975)), 1)],
        "M1_pass": m1_pass,
        "post_TH_lt_2000_count": th_lt_2000,
        "young_mode_last_step_TH_lt_2000": young_end,
        "M3_S_step": s_step,
        "M3_limit_0.8x_burnin": m3_limit,
        "M3_pass": m3_pass,
    }


def eval_k2_k3_k4(trees_path: Path, burnin_frac: float = 0.25, stride: int = 5) -> dict:
    """burn-in 後の木から K2 (東京-京都 MRCA), K3 (北海道親高さ), K4 (中世語が本土外かつ上代語姉妹) を算出。"""
    trees = ev09.tree_sample(trees_path, burnin_frac)
    sub = trees[::stride]
    mrca_tk = []
    hokk_parent = []
    k4_hits = 0
    oj_mj_sisters = 0
    mj_outside_m46 = 0
    a_oj_list = []

    all_taxa = set(sub[0].leaves())
    m46 = all_taxa - RYUKYU - HISTORICAL - {"Hachijyo"}

    for t in sub:
        # 各ノードの高さ (root からの枝長差または葉からの距離) と葉集合を計算
        # ev09.tree_sample のノードは .length, .children, .name を持つ
        heights = {}
        leaves_map = {}

        def dfs(node):
            if not node.children:
                # 歴史変種以外は 0、上代/中世はルートからの相対高さで統一するため後で root-to-tip 変換
                leaves_map[node] = frozenset([node.name])
                return
            ls = set()
            for ch in node.children:
                dfs(ch)
                ls.update(leaves_map[ch])
            leaves_map[node] = frozenset(ls)

        dfs(t)
        # root からの距離を計算し、現代葉 (Tokyo 等) の root-to-tip 距離を TreeHeight とする
        dist_from_root = {t: 0.0}
        stack = [t]
        while stack:
            u = stack.pop()
            for ch in u.children:
                dist_from_root[ch] = dist_from_root[u] + float(ch.length or 0.0)
                stack.append(ch)
        # 現代葉の最大距離 = TreeHeight
        extant_dists = [dist_from_root[n] for n, ls in leaves_map.items() if len(ls) == 1 and next(iter(ls)) not in HISTORICAL]
        th = float(np.median(extant_dists))
        for n, d in dist_from_root.items():
            heights[n] = th - d

        # 上代語 tip 高さ
        oj_node = next(n for n, ls in leaves_map.items() if ls == frozenset(["OldJapanese"]))
        a_oj_list.append(heights[oj_node])

        # K2: Tokyo & Kyoto の最小共通祖先
        tk_nodes = [n for n, ls in leaves_map.items() if "Tokyo" in ls and "Kyoto" in ls]
        tk_mrca = min(tk_nodes, key=lambda n: len(leaves_map[n]))
        mrca_tk.append(heights[tk_mrca])

        # K3: Hokkaido の親ノード高さ
        hokk_node = next(n for n, ls in leaves_map.items() if ls == frozenset(["Hokkaido"]))
        hokk_parent.append(heights[hokk_node.parent])

        # K4: 中世語が本土現代 46 地点の MRCA の外にあり、かつ上代語と姉妹
        m46_nodes = [n for n, ls in leaves_map.items() if m46.issubset(ls)]
        m46_mrca = min(m46_nodes, key=lambda n: len(leaves_map[n]))
        is_mj_outside = "MiddleJapanese" not in leaves_map[m46_mrca]
        mj_node = next(n for n, ls in leaves_map.items() if ls == frozenset(["MiddleJapanese"]))
        is_sister = leaves_map[mj_node.parent] == frozenset(["OldJapanese", "MiddleJapanese"])
        if is_mj_outside:
            mj_outside_m46 += 1
        if is_sister:
            oj_mj_sisters += 1
        if is_mj_outside and is_sister:
            k4_hits += 1

    n = len(sub)
    tk_arr = np.array(mrca_tk)
    hk_arr = np.array(hokk_parent)
    oj_arr = np.array(a_oj_list)
    k2_med = float(np.median(tk_arr))
    k2_hi = float(np.quantile(tk_arr, 0.975))
    k3_med = float(np.median(hk_arr))
    k4_prob = k4_hits / n
    return {
        "n_trees_sampled": n,
        "K2_Tokyo_Kyoto_MRCA_med_bp": round(k2_med, 1),
        "K2_Tokyo_Kyoto_MRCA_ci95_bp": [round(float(np.quantile(tk_arr, 0.025)), 1), round(k2_hi, 1)],
        "K2_pass_(med<=800_and_hi<aOJ)": bool(k2_med <= 800.0 and k2_hi < float(np.median(oj_arr))),
        "K3_Hokkaido_parent_med_bp": round(k3_med, 1),
        "K3_Hokkaido_parent_ci95_bp": [round(float(np.quantile(hk_arr, 0.025)), 1), round(float(np.quantile(hk_arr, 0.975)), 1)],
        "K3_pass_(med<=500)": bool(k3_med <= 500.0),
        "K4_prob_MJ_outside_M46_and_sister_OJ": round(k4_prob, 4),
        "K4_prob_OJ_MJ_sister": round(oj_mj_sisters / n, 4),
        "K4_prob_MJ_outside_M46": round(mj_outside_m46 / n, 4),
        "K4_pass_(prob<=0.50)": bool(k4_prob <= 0.50),
    }


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # 1. prior_only_seed201 (20M) ESS 確認
    p_log = PROD_DRIVE / "prior_only_seed201" / "stage3a_C_sdollo_strict.log"
    p_df = ev09.read_log(p_log, 0.25)
    p_ess_th = float(ev09.ess(p_df["TreeHeight"].to_numpy(dtype=float)))
    p_ess_dr = float(ev09.ess(p_df["deathRate.SDollo"].to_numpy(dtype=float)))
    prior_check = {
        "log_path": str(p_log),
        "n_post_burnin": int(len(p_df)),
        "TreeHeight_ess": round(p_ess_th, 1),
        "deathRate_SDollo_ess": round(p_ess_dr, 1),
        "prior_ess_ge_200_pass": bool(p_ess_th >= 200.0 and p_ess_dr >= 200.0),
        "TreeHeight_med_ci95": [
            round(float(p_df["TreeHeight"].median()), 1),
            round(float(p_df["TreeHeight"].quantile(0.025)), 1),
            round(float(p_df["TreeHeight"].quantile(0.975)), 1),
        ],
    }

    # 2. M1-M3 と K2-K4 (seed 101, 102)
    chains_info = {}
    for s in (101, 102):
        cdir = PROD_DRIVE / f"chain_seed{s}"
        m_chk = check_m1_m3(cdir / "stage3a_C_sdollo_strict.log", 0.25)
        k_chk = eval_k2_k3_k4(cdir / "stage3a_C_sdollo_strict.trees", 0.25, stride=5)
        chains_info[f"seed{s}"] = {"mode_check": m_chk, "known_answer_K2_K4": k_chk}

    ll_diff_101_102 = abs(
        chains_info["seed101"]["mode_check"]["post_mean_likelihood"]
        - chains_info["seed102"]["mode_check"]["post_mean_likelihood"]
    )
    summary = {
        "purpose": "D1 old-design baseline check (seed 101-102 completed; seed 103-104 & sensitivity 6 not started per D1)",
        "prior_only_seed201_20M": prior_check,
        "M2_ll_diff_101_vs_102": round(ll_diff_101_102, 3),
        "M2_pass_(diff<=5.0)": bool(ll_diff_101_102 <= 5.0),
        "chains": chains_info,
    }
    write_json(OUT_DIR / "d1_baseline_seed101_102_k2_k4.json", summary)
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
