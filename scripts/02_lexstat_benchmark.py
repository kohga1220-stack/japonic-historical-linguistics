"""第1フェーズ 02: 自動同源語検出 (LexStat ほか) と専門家判定のベンチマーク。

無加工ベースライン: 形態素分割・接辞除去はしない。専門家判定は全体同源 (full cognacy) で、
部分同源・複合語は自動判定との「不一致」としてそのまま記録する (分類は 03 で行う)。

手法 (LingPy; List 2012, 2014)
    lexstat    言語ペアごとの音対応を置換 (shuffle) 分布と比べて学習したスコア
    sca        SCA 音類による整列距離
    edit-dist  正規化編集距離
    turchin    最初の2子音の音類一致 (閾値なし)
lexstat / sca / edit-dist は同じ閾値格子 0.30-0.80 (0.05 刻み) で UPGMA 平坦クラスタリング。
距離行列は手法ごとに1回だけ計算し、閾値ごとに再利用する
(LexStat.cluster と同じ既定パラメタ・同じ flat_cluster を使用。--verify で一致を確認可能)。

評価 (common.evaluate)
    主指標  概念マクロ平均 B-cubed F1
    補助    マイクロ平均 B-cubed、Pairwise P/R/F1
    層別    Pairwise: 本土内 / 琉球内 / 本土-琉球間、概念マクロ B-cubed: 概念変異度 K=1-2 / 3-5 / 6+

使い方
    python scripts/02_lexstat_benchmark.py --runs 100 --seed 42            # smoke
    python scripts/02_lexstat_benchmark.py --runs 10000 --seed 42 --tag main  # 本番

出力 (results/phase1/<tag>/; tag 既定 = runs<runs>_seed<seed>)
    threshold_sweep.csv   手法×閾値の全指標
    best_by_method.csv    手法ごとの最良閾値 (主指標で選択)
    per_concept_best_lexstat.csv
    tree_comparison.txt   専門家判定 NJ 樹と自動判定 NJ 樹の split 比較 (補助)
    run_meta.json         seed, runs, バージョン, データ SHA256, 所要時間
    data/derived/autocog_<tag>.tsv  全語形 × 全 (手法, 閾値) の自動判定 (リポジトリ外)
"""
from __future__ import annotations

import argparse
import logging
import random
import time

import numpy as np
import pandas as pd

from build_language_tree import canon, distance, neighbor_joining
from common import (DERIVED, LEEJAPONIC, RESULTS, evaluate, load_leejaponic, per_concept,
                    prepare_eval, sha256, versions, write_json)

THRESHOLDS = [round(x, 2) for x in np.arange(0.30, 0.8001, 0.05)]
METHODS = ["lexstat", "sca", "edit-dist"]
# LexStat.cluster の既定値と同じ
CLUSTER_KW = dict(scale=0.5, factor=0.3, restricted_chars="_T", mode="overlap", gop=-2, restriction="")


def build_lexstat(df):
    from lingpy import LexStat
    D = {0: ["doculect", "concept", "ipa", "tokens", "cogid", "form_id"]}
    for k, r in enumerate(df.itertuples(), 1):
        D[k] = [r.Language_ID, r.Parameter_ID, r.Value, r.tokens, int(r.cogid), r.ID]
    return LexStat(D, check=False)


def cluster_all(lex, method, thresholds):
    """距離行列を1回計算し、各閾値で UPGMA 平坦クラスタリング。{threshold: {row_id: cluster}}"""
    from lingpy.algorithm import clustering
    t0 = time.perf_counter()
    mats = list(lex._get_matrices(method=method, **CLUSTER_KW))
    t_matrix = time.perf_counter() - t0
    out = {}
    for th in thresholds:
        clr, k = {}, 0
        for _, indices, matrix in mats:
            c = clustering.flat_cluster("upgma", th, matrix, revert=True)
            clusters = [c[i] + k for i in range(len(matrix))]
            k = max(clusters)
            clr.update(zip(indices, clusters))
        out[th] = clr
    return out, t_matrix


def nj_split_set(df, col, langs, concepts):
    li = {l: i for i, l in enumerate(langs)}
    n, C = len(langs), len(concepts)
    ci = {c: i for i, c in enumerate(concepts)}
    shared = np.zeros((C, n, n), np.float32)
    both = np.zeros((C, n, n), np.float32)
    for c, g in df.groupby("Parameter_ID"):
        k = ci[c]
        has = np.zeros(n, bool)
        sets: dict[int, set] = {}
        for lang, cs in zip(g.Language_ID, g[col]):
            has[li[lang]] = True
            sets.setdefault(li[lang], set()).add(cs)
        both[k] = np.outer(has, has)
        for a in sets:
            for b in sets:
                if sets[a] & sets[b]:
                    shared[k, a, b] = 1
    _, sp = neighbor_joining(distance(shared, both), langs)
    return {canon(x, n) for x in sp if 1 < len(x) < n - 1}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", type=int, default=100, help="LexStat 置換分布の標本数 (本番 10000)")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--tag", default=None, help="出力サブフォルダ名 (既定 runs<runs>_seed<seed>)")
    ap.add_argument("--verify", action="store_true",
                    help="lexstat 0.55 で LexStat.cluster() と結果が一致するか確認")
    args = ap.parse_args()
    tag = args.tag or f"runs{args.runs}_seed{args.seed}"
    out = RESULTS / tag
    out.mkdir(parents=True, exist_ok=True)
    DERIVED.mkdir(parents=True, exist_ok=True)
    for name in ("lingpy", "lingpy.log"):
        logging.getLogger(name).setLevel(logging.WARNING)
    from lingpy import log
    log.get_logger().setLevel(logging.WARNING)
    random.seed(args.seed)
    np.random.seed(args.seed)

    timing = {}
    t0 = time.perf_counter()
    df, n_multi = load_leejaponic()
    lex = build_lexstat(df)
    timing["load_s"] = time.perf_counter() - t0

    t0 = time.perf_counter()
    lex.get_scorer(runs=args.runs)
    timing["scorer_s"] = time.perf_counter() - t0
    print(f"scorer: {timing['scorer_s']:.1f}s", flush=True)

    # 行 ID (lingpy) → df の位置
    pos = {lex[k, "form_id"]: k for k in lex}
    row_of = np.array([pos[f] for f in df.ID])
    prep = prepare_eval(df)

    assign = {}
    rows = []
    for m in METHODS:
        res, t_matrix = cluster_all(lex, m, THRESHOLDS)
        timing[f"matrix_{m}_s"] = t_matrix
        print(f"{m}: matrices {t_matrix:.1f}s", flush=True)
        for th, clr in res.items():
            col = f"{m}@{th:.2f}"
            assign[col] = np.array([clr[k] for k in row_of])
            rows.append({"method": m, "threshold": th, **evaluate(prep, assign[col])})
    t0 = time.perf_counter()
    lex.cluster(method="turchin", ref="turchinid")
    assign["turchin"] = np.array([lex[k, "turchinid"] for k in row_of])
    rows.append({"method": "turchin", "threshold": None, **evaluate(prep, assign["turchin"])})
    timing["turchin_s"] = time.perf_counter() - t0

    if args.verify:
        lex.cluster(method="lexstat", threshold=0.55, ref="verifyid", cluster_method="upgma")
        ref = np.array([lex[k, "verifyid"] for k in row_of])
        ours = assign["lexstat@0.55"]
        # クラスタ番号ではなく分割が一致するかを確認
        same = all((ref[i] == ref[j]) == (ours[i] == ours[j])
                   for c in prep for i, j in zip(c["pos"][c["iu"]], c["pos"][c["ju"]]))
        print(f"verify lexstat@0.55 vs LexStat.cluster: {'identical' if same else 'DIFFERENT'}")
        timing["verify_identical"] = bool(same)

    sweep = pd.DataFrame(rows)
    sweep.to_csv(out / "threshold_sweep.csv", index=False)
    best = sweep.loc[sweep.groupby("method").macro_bcubed_f1.idxmax()].sort_values(
        "macro_bcubed_f1", ascending=False)
    best.to_csv(out / "best_by_method.csv", index=False)

    best_lex = best[best.method == "lexstat"].iloc[0]
    best_col = f"lexstat@{best_lex.threshold:.2f}"
    per_concept(prep, assign[best_col]).sort_values("bcubed_f1").to_csv(
        out / "per_concept_best_lexstat.csv", index=False)

    auto = df[["ID", "Language_ID", "Parameter_ID", "Value", "Segments", "cogid"]].copy()
    for col, v in assign.items():
        auto[col] = v
    auto.to_csv(DERIVED / f"autocog_{tag}.tsv", sep="\t", index=False)

    # 補助: NJ 樹の split 比較
    langs, concepts = sorted(df.Language_ID.unique()), sorted(df.Parameter_ID.unique())
    s_exp = nj_split_set(auto, "cogid", langs, concepts)
    max_rf = 2 * (len(langs) - 3)
    lines = []
    for _, b in best.iterrows():
        col = "turchin" if b.method == "turchin" else f"{b.method}@{b.threshold:.2f}"
        s = nj_split_set(auto, col, langs, concepts)
        rf = len(s_exp ^ s)
        lines.append(f"{col}: RF={rf}/{max_rf} (normalized {rf / max_rf:.3f}), "
                     f"expert NJ splits recovered {len(s_exp & s)}/{len(s_exp)}")
    (out / "tree_comparison.txt").write_text("\n".join(lines) + "\n")

    timing = {k: (round(v, 2) if isinstance(v, float) else v) for k, v in timing.items()}
    write_json(out / "run_meta.json", {
        "tag": tag, "seed": args.seed, "runs": args.runs, "versions": versions(),
        "thresholds": THRESHOLDS, "cluster_method": "upgma", "cluster_kw": CLUSTER_KW,
        "n_forms": len(df), "n_concepts": len(concepts), "n_varieties": len(langs),
        "n_expert_sets": int(df.cogid.nunique()), "n_forms_multi_cogset": n_multi,
        "data_sha256": {f: sha256(LEEJAPONIC / f) for f in ("forms.csv", "cognates.csv")},
        "best_lexstat_threshold": float(best_lex.threshold),
        "best_lexstat_macro_bcubed_f1": float(best_lex.macro_bcubed_f1),
        "timing": timing,
    })
    print(best[["method", "threshold", "macro_bcubed_f1", "micro_bcubed_f1", "pair_f1"]].to_string(index=False))
    print("\n".join(lines))
    print(timing)


if __name__ == "__main__":
    main()
