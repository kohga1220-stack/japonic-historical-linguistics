"""第2フェーズ 前段診断 (04):
1. 語長別 Type A / B / C 内訳 (lexstat@0.65, runs10000_seed42)
2. expert 判定由来 NJ 樹と Glottolog 参照樹 (grambank families.csv japo1237) の RF 比較
3. 概念 5 分割交差検証 (5-fold CV, seed=42) による閾値選択の楽観性定量化

入力:
    data/derived/autocog_runs10000_seed42.tsv
    results/phase1/runs10000_seed42/mismatch_details.csv
    results/phase1/glottocode_diagnosis.csv
    data/grambank/cldf/families.csv
    results/language_tree/nj_tree.nwk

出力:
    results/phase2/word_length_error_breakdown.csv
    results/phase2/quick_diagnostics_summary.json
"""
from __future__ import annotations

import argparse
from io import StringIO
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Phylo

from build_language_tree import canon, distance, neighbor_joining
from common import DERIVED, GRAMBANK, ROOT, _bcubed_arrays, f1, k_stratum, write_json

PHASE1_DIR = ROOT / "results" / "phase1"
PHASE2_DIR = ROOT / "results" / "phase2"
THRESHOLDS = [round(x, 2) for x in np.arange(0.30, 0.8001, 0.05)]
METHODS = ["lexstat", "sca", "edit-dist"]


def len_bin(n: int) -> str:
    if n <= 2:
        return "1-2"
    if n == 3:
        return "3"
    if n == 4:
        return "4"
    if n == 5:
        return "5"
    return "6+"


def diff_bin(d: int) -> str:
    return f"{d}" if d <= 2 else "3+"


# ------------------------------------------------------------------ 1. 語長別エラー内訳
def run_word_length_breakdown(df_auto: pd.DataFrame, mm: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """全同一概念内ペアと不一致ペアを語長 (min_len) 別に集計する。"""
    df_auto = df_auto.copy()
    df_auto["seg_len"] = df_auto["Segments"].map(lambda s: len(str(s).split()))

    # 全同一概念内ペアの min_len ビン・len_diff ビン分布
    total_by_min: dict[str, int] = {}
    total_by_diff: dict[str, int] = {}
    for _, g in df_auto.groupby("Parameter_ID", sort=True):
        lens = g["seg_len"].to_numpy()
        iu, ju = np.triu_indices(len(lens), 1)
        mins = np.minimum(lens[iu], lens[ju])
        diffs = np.abs(lens[iu] - lens[ju])
        for b, cnt in zip(*np.unique([len_bin(int(x)) for x in mins], return_counts=True)):
            total_by_min[b] = total_by_min.get(b, 0) + int(cnt)
        for b, cnt in zip(*np.unique([diff_bin(int(x)) for x in diffs], return_counts=True)):
            total_by_diff[b] = total_by_diff.get(b, 0) + int(cnt)

    mm = mm.copy()
    mm["len_a"] = mm["segments_a"].map(lambda s: len(str(s).split()))
    mm["len_b"] = mm["segments_b"].map(lambda s: len(str(s).split()))
    mm["min_len"] = np.minimum(mm["len_a"], mm["len_b"])
    mm["max_len"] = np.maximum(mm["len_a"], mm["len_b"])
    mm["len_diff"] = np.abs(mm["len_a"] - mm["len_b"])
    mm["min_len_bin"] = mm["min_len"].map(len_bin)
    mm["len_diff_bin"] = mm["len_diff"].map(diff_bin)

    bin_order = ["1-2", "3", "4", "5", "6+"]
    rows = []
    for b in bin_order:
        sub = mm[mm["min_len_bin"] == b]
        n_a = int((sub["type"] == "A").sum())
        n_b = int((sub["type"] == "B").sum())
        n_c = int((sub["type"] == "C").sum())
        n_mm = n_a + n_b + n_c
        n_tot = total_by_min.get(b, 0)
        rows.append({
            "grouping": "min_len",
            "bin": b,
            "total_pairs": n_tot,
            "mismatch_pairs": n_mm,
            "mismatch_rate": round(n_mm / n_tot, 4) if n_tot else 0.0,
            "type_A": n_a,
            "type_B": n_b,
            "type_C": n_c,
            "type_A_share": round(n_a / n_mm, 4) if n_mm else 0.0,
            "type_B_share": round(n_b / n_mm, 4) if n_mm else 0.0,
            "type_C_share": round(n_c / n_mm, 4) if n_mm else 0.0,
            "A_over_AB": round(n_a / (n_a + n_b), 4) if (n_a + n_b) else 0.0,
        })

    for b in ["0", "1", "2", "3+"]:
        sub = mm[mm["len_diff_bin"] == b]
        n_a = int((sub["type"] == "A").sum())
        n_b = int((sub["type"] == "B").sum())
        n_c = int((sub["type"] == "C").sum())
        n_mm = n_a + n_b + n_c
        n_tot = total_by_diff.get(b, 0)
        rows.append({
            "grouping": "len_diff",
            "bin": b,
            "total_pairs": n_tot,
            "mismatch_pairs": n_mm,
            "mismatch_rate": round(n_mm / n_tot, 4) if n_tot else 0.0,
            "type_A": n_a,
            "type_B": n_b,
            "type_C": n_c,
            "type_A_share": round(n_a / n_mm, 4) if n_mm else 0.0,
            "type_B_share": round(n_b / n_mm, 4) if n_mm else 0.0,
            "type_C_share": round(n_c / n_mm, 4) if n_mm else 0.0,
            "A_over_AB": round(n_a / (n_a + n_b), 4) if (n_a + n_b) else 0.0,
        })

    out_df = pd.DataFrame(rows)
    summary = {
        "n_total_pairs": int(sum(total_by_min.values())),
        "n_mismatch_pairs": int(len(mm)),
        "mean_min_len_by_type": {
            t: round(float(mm.loc[mm["type"] == t, "min_len"].mean()), 3)
            for t in ("A", "B", "C")
        },
        "mean_len_diff_by_type": {
            t: round(float(mm.loc[mm["type"] == t, "len_diff"].mean()), 3)
            for t in ("A", "B", "C")
        },
        "by_min_len": out_df[out_df["grouping"] == "min_len"].to_dict(orient="records"),
    }
    return out_df, summary


# ------------------------------------------------------------------ 2. NJ 樹 vs Glottolog 参照樹 RF 比較
def _unrooted_splits_from_tree(tree, taxa_index: dict[str, int]) -> set[frozenset[int]]:
    n = len(taxa_index)
    splits: set[frozenset[int]] = set()
    for clade in tree.find_clades():
        tips = [taxa_index[t.name] for t in clade.get_terminals() if t.name in taxa_index]
        if 1 < len(tips) < n - 1:
            splits.add(canon(frozenset(tips), n))
    return splits


def _build_nj_splits(df_auto: pd.DataFrame, col: str, langs: list[str]) -> set[frozenset[int]]:
    sub = df_auto[df_auto["Language_ID"].isin(langs)]
    concepts = sorted(sub["Parameter_ID"].unique())
    li = {l: i for i, l in enumerate(langs)}
    ci = {c: i for i, c in enumerate(concepts)}
    n, C = len(langs), len(concepts)
    shared = np.zeros((C, n, n), np.float32)
    both = np.zeros((C, n, n), np.float32)
    for c, g in sub.groupby("Parameter_ID"):
        k = ci[c]
        has = np.zeros(n, bool)
        sets: dict[int, set] = {}
        for lang, cs in zip(g["Language_ID"], g[col]):
            has[li[lang]] = True
            sets.setdefault(li[lang], set()).add(cs)
        both[k] = np.outer(has, has)
        for a in sets:
            for b in sets:
                if sets[a] & sets[b]:
                    shared[k, a, b] = 1
    _, sp = neighbor_joining(distance(shared, both), langs)
    return {canon(x, n) for x in sp if 1 < len(x) < n - 1}


def _rf_stats(s_test: set, s_ref: set) -> dict:
    inter = len(s_test & s_ref)
    rf = len(s_test ^ s_ref)
    denom = len(s_test) + len(s_ref)
    return {
        "n_splits_test": len(s_test),
        "n_splits_ref": len(s_ref),
        "shared_splits": inter,
        "rf_distance": rf,
        "normalized_rf": round(rf / denom, 4) if denom else 0.0,
        "ref_split_recall": round(inter / len(s_ref), 4) if s_ref else 0.0,
        "test_split_precision": round(inter / len(s_test), 4) if s_test else 0.0,
    }


def run_tree_rf_comparison(df_auto: pd.DataFrame) -> dict:
    diag = pd.read_csv(PHASE1_DIR / "glottocode_diagnosis.csv")
    fams = pd.read_csv(GRAMBANK / "families.csv")
    japo_nwk = fams.loc[fams["ID"] == "japo1237", "Newick"].iloc[0]
    ref_tree = Phylo.read(StringIO(japo_nwk), "newick")

    # Glottolog 樹内の全ノード (葉・内部ノード) を走査し、各ノードの系統パス (ancestors) を取得
    node_ancestors: dict[str, list[str]] = {}
    def walk(clade, path):
        cur = path + ([clade.name] if clade.name else [])
        if clade.name:
            node_ancestors[clade.name] = cur
        for ch in clade.clades:
            walk(ch, cur)
    walk(ref_tree.root, [])

    # leejaponic 変種のうち Glottolog 樹のノードに一意に対応する変種を抽出
    # (MiddleJapanese は欠損、Aichi/Gifu は gifu1238 重複のため除外理由を明記)
    gc_counts = diag["used_glottocode"].value_counts()
    mapped = []
    excluded = []
    for r in diag.itertuples():
        gc = "" if pd.isna(r.used_glottocode) else str(r.used_glottocode)
        if not gc:
            excluded.append({"Language_ID": r.Language_ID, "reason": "missing_glottocode"})
        elif gc_counts[gc] > 1:
            excluded.append({"Language_ID": r.Language_ID, "reason": f"duplicate_glottocode:{gc}"})
        elif gc not in node_ancestors:
            excluded.append({"Language_ID": r.Language_ID, "reason": f"not_in_glottolog_japo1237:{gc}"})
        else:
            mapped.append((r.Language_ID, gc))

    langs = sorted([m[0] for m in mapped])
    lang_to_gc = dict(mapped)
    li = {l: i for i, l in enumerate(langs)}
    n = len(langs)

    # Glottolog 参照樹の非自明 split を「各 Glottolog 内部ノード配下の leejaponic 変種集合」として抽出
    ref_splits_named: dict[frozenset[int], list[str]] = {}
    for node_id in node_ancestors:
        members = [li[l] for l in langs if node_id in node_ancestors[lang_to_gc[l]]]
        if 1 < len(members) < n - 1:
            sp = canon(frozenset(members), n)
            ref_splits_named.setdefault(sp, []).append(node_id)
    ref_splits = set(ref_splits_named.keys())

    # 1) 全59変種の保存済み expert NJ 樹を共通タクサに射影した split
    nj_full = Phylo.read(ROOT / "results" / "language_tree" / "nj_tree.nwk", "newick")
    expert_pruned_splits = _unrooted_splits_from_tree(nj_full, li)

    # 2) 共通タクサのみで再構築した expert NJ 樹と lexstat@0.65 NJ 樹
    expert_subset_splits = _build_nj_splits(df_auto, "cogid", langs)
    lexstat_subset_splits = _build_nj_splits(df_auto, "lexstat@0.65", langs)

    # 主要 Glottolog クレードの再現チェック
    key_clades = ["ryuk1243", "nort3255", "ryuk1244", "miya1259", "macr1267", "yaey1239",
                  "kyus1238", "toho1244", "kant1251", "kink1238", "chug1253", "shik1243", "hoku1242"]
    clade_recovery = {}
    for cid in key_clades:
        members = [li[l] for l in langs if cid in node_ancestors[lang_to_gc[l]]]
        if 1 < len(members) < n - 1:
            sp = canon(frozenset(members), n)
            clade_recovery[cid] = {
                "n_members": len(members),
                "in_expert_pruned_nj": sp in expert_pruned_splits,
                "in_expert_subset_nj": sp in expert_subset_splits,
                "in_lexstat065_subset_nj": sp in lexstat_subset_splits,
            }

    # 参考: 全59変種での expert vs lexstat@0.65
    all_langs = sorted(df_auto["Language_ID"].unique())
    sp_exp_all = _build_nj_splits(df_auto, "cogid", all_langs)
    sp_lex_all = _build_nj_splits(df_auto, "lexstat@0.65", all_langs)

    return {
        "n_common_taxa": n,
        "excluded_taxa": excluded,
        "glottolog_ref_note": "Glottolog japo1237 tree is multifurcating (polytomous); normalized_rf = RF / (|S_test| + |S_ref|).",
        "expert_pruned_nj_vs_glottolog": _rf_stats(expert_pruned_splits, ref_splits),
        "expert_subset_nj_vs_glottolog": _rf_stats(expert_subset_splits, ref_splits),
        "lexstat065_subset_nj_vs_glottolog": _rf_stats(lexstat_subset_splits, ref_splits),
        "expert_vs_lexstat065_all59": _rf_stats(sp_lex_all, sp_exp_all),
        "key_glottolog_clade_recovery": clade_recovery,
    }


# ------------------------------------------------------------------ 3. 概念 5 分割 CV 楽観性定量化
def run_concept_5fold_cv(df_auto: pd.DataFrame, seed: int = 42, n_folds: int = 5) -> dict:
    """210 概念を 5 分割し、4 fold で最適閾値選択 → 残り 1 fold で OOF 評価。"""
    concepts = sorted(df_auto["Parameter_ID"].unique())
    # 概念 × (手法, 閾値) の概念別 B-cubed F1 を事前計算
    scores: dict[str, dict[float, np.ndarray]] = {m: {} for m in METHODS}
    grouped = {c: g for c, g in df_auto.groupby("Parameter_ID", sort=True)}
    for m in METHODS:
        for th in THRESHOLDS:
            col = f"{m}@{th:.2f}"
            arr = np.empty(len(concepts), dtype=float)
            for idx, c in enumerate(concepts):
                g = grouped[c]
                p, r = _bcubed_arrays(g["cogid"].to_numpy(), g[col].to_numpy())
                arr[idx] = f1(float(p.mean()), float(r.mean()))
            scores[m][th] = arr

    rng = np.random.default_rng(seed)
    perm = rng.permutation(len(concepts))
    folds = np.array_split(perm, n_folds)

    out = {"seed": seed, "n_folds": n_folds, "n_concepts": len(concepts), "methods": {}}
    for m in METHODS:
        # In-sample (全210概念で選択・評価)
        in_means = {th: float(scores[m][th].mean()) for th in THRESHOLDS}
        best_in_th = max(THRESHOLDS, key=lambda th: in_means[th])
        best_in_f1 = in_means[best_in_th]

        # Out-of-fold CV
        oof_scores = np.empty(len(concepts), dtype=float)
        fold_details = []
        for fi, test_idx in enumerate(folds):
            train_mask = np.ones(len(concepts), dtype=bool)
            train_mask[test_idx] = False
            train_means = {th: float(scores[m][th][train_mask].mean()) for th in THRESHOLDS}
            sel_th = max(THRESHOLDS, key=lambda th: train_means[th])
            test_f1s = scores[m][sel_th][test_idx]
            oof_scores[test_idx] = test_f1s
            fold_details.append({
                "fold": fi + 1,
                "n_test_concepts": int(len(test_idx)),
                "selected_threshold": sel_th,
                "train_macro_f1": round(train_means[sel_th], 4),
                "test_macro_f1": round(float(test_f1s.mean()), 4),
            })

        oof_f1 = float(oof_scores.mean())
        optimism = best_in_f1 - oof_f1
        out["methods"][m] = {
            "in_sample_best_threshold": best_in_th,
            "in_sample_macro_f1": round(best_in_f1, 4),
            "cv_oof_macro_f1": round(oof_f1, 4),
            "optimism_bias": round(optimism, 4),
            "selected_thresholds_across_folds": [d["selected_threshold"] for d in fold_details],
            "folds": fold_details,
        }
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="runs10000_seed42")
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    PHASE2_DIR.mkdir(parents=True, exist_ok=True)
    df_auto = pd.read_csv(DERIVED / f"autocog_{args.tag}.tsv", sep="\t")
    mm = pd.read_csv(PHASE1_DIR / args.tag / "mismatch_details.csv")

    wl_df, wl_summary = run_word_length_breakdown(df_auto, mm)
    wl_df.to_csv(PHASE2_DIR / "word_length_error_breakdown.csv", index=False)

    tree_summary = run_tree_rf_comparison(df_auto)
    cv_summary = run_concept_5fold_cv(df_auto, seed=args.seed, n_folds=5)

    summary = {
        "source_tag": args.tag,
        "seed": args.seed,
        "word_length_diagnostics": wl_summary,
        "tree_rf_diagnostics": tree_summary,
        "concept_5fold_cv_optimism": cv_summary,
    }
    write_json(PHASE2_DIR / "quick_diagnostics_summary.json", summary)

    print("=== 1. Word Length Error Breakdown (min_len) ===")
    print(wl_df[wl_df["grouping"] == "min_len"].to_string(index=False))
    print("\n=== 2. Tree RF vs Glottolog japo1237 ===")
    print("Common taxa:", tree_summary["n_common_taxa"], "Excluded:", len(tree_summary["excluded_taxa"]))
    for k in ("expert_pruned_nj_vs_glottolog", "expert_subset_nj_vs_glottolog", "lexstat065_subset_nj_vs_glottolog"):
        print(f"  {k}: {tree_summary[k]}")
    print("\n=== 3. Concept 5-fold CV Optimism ===")
    for m, d in cv_summary["methods"].items():
        print(f"  {m}: in_sample={d['in_sample_macro_f1']} (@{d['in_sample_best_threshold']}), "
              f"cv_oof={d['cv_oof_macro_f1']}, optimism={d['optimism_bias']:+.4f}, "
              f"fold_ths={d['selected_thresholds_across_folds']}")


if __name__ == "__main__":
    main()
