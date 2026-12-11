"""第2フェーズ 05: 音対応パターン抽出 (CoPaR; List 2019) の Dual-track 比較。

Track1 = 専門家同源判定 (leejaponic cogid)
Track2 = 自動同源判定 (第1フェーズ 02 の出力。既定 lexstat@0.65、runs=10000 本番)
どちらも同じ手順で lingpy 多重整列 → lingrex CoPaR (get_sites → cluster_sites → sites_to_pattern)。

条件
- minrefs: 2 / 3 / 5 (パターン抽出に使う同源セットの最小言語数) の感度
- 音韻環境: none (全分節を同一記号 X) / prosodic (lingpy prosodic_string)
- ギャップ率: サイト内の非欠損反射のうち '-' の割合。50% 超を high_gap 層として別集計

出力 (results/phase2/<tag>/)
- config_summary.csv       Track×minrefs×環境ごとのサイト数・パターン数・high_gap 割合
- track_comparison.csv     Track1/2 の比較 (全体 / low_gap 層)
    * jaccard_exact      パターン (構造, 全言語の反射組) 完全一致の Jaccard
    * jaccard_corr       パターンを言語ペアの対応 (構造, 言語i:音, 言語j:音) に分解し、
                         支持サイト数 >= --min-support の対応集合の Jaccard
    * spearman_union / spearman_common  対応ごとの支持サイト数の Spearman 順位相関
                         (和集合で欠けた側を0とする / 共通部分のみ)
- cv_prediction.csv        概念単位5分割交差検証による未観測語形予測 (fold 別)
- cv_summary.csv           同 集計 (copar / copar+fallback / 列多数決ベースライン、列単位正解率と被覆率)
- top50_patterns_track1.csv  Track1 の各条件で支持サイト数上位50パターン
- run_meta.json
- data/derived/phase2/<tag>/ にサイト表・クラスタ表 (06 が使用、リポジトリ外)

交差検証: 概念を seed で5分割。各 fold で学習概念のみから CoPaR パターンを学習し、
テスト概念の同源セット (言語数 >= minrefs+1) から1言語 (--mask all なら全言語を順に) の語形を隠し、
各列の反射を学習パターンで予測する。評価は隠した語形との完全一致率・正規化編集距離、
予測できた列の割合 (coverage) と、その列での正解率 (同じ列の列多数決と比較)。詳細は cross_validate。

使い方
    python scripts/05_copar_patterns.py --auto-tsv data/derived/autocog_runs100_seed42.tsv --tag smoke_seed42   # smoke
    python scripts/05_copar_patterns.py --tag main_seed42 --mask all                                              # 本番
"""
from __future__ import annotations

import argparse
import random
import sys
import time
from collections import Counter
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DERIVED, ROOT, load_leejaponic, sha256, LEEJAPONIC, versions, write_json  # noqa: E402
from phase2_common import (ENVS, GAP, MISSING, PatternPredictor, align, gap_rate,  # noqa: E402
                           norm_edit, quiet, run_copar)

RESULTS2 = ROOT / "results" / "phase2"


def load_tracks(auto_tsv: Path, auto_col: str):
    df, n_multi = load_leejaponic()
    auto = pd.read_csv(auto_tsv, sep="\t", usecols=["ID", auto_col]).rename(columns={auto_col: "autocog"})
    df = df.merge(auto, on="ID", how="left")
    if df.autocog.isna().any():
        raise ValueError("自動判定ファイルに無い語形がある")
    df["autocog"] = df.autocog.astype(int)
    return df, n_multi


def site_table(res, track, minrefs, env):
    rows = []
    for (cogid, pos), (struc, ptn) in res.sites.items():
        ci = res.site_cluster.get((cogid, pos))
        rows.append({"track": track, "minrefs": minrefs, "env": env, "cogid": cogid, "pos": pos,
                     "struc": struc, "cluster": ci,
                     "cluster_size": len(res.clusters[res.cluster_keys[ci]]) if ci is not None else 0,
                     "gap_rate": gap_rate(ptn), "n_obs": sum(x != MISSING for x in ptn),
                     "pattern": " ".join(ptn)})
    return pd.DataFrame(rows)


def cluster_table(res):
    rows = []
    for ci, key in enumerate(res.cluster_keys):
        struc, cons = key
        sites = res.clusters[key]
        rows.append({"cluster": ci, "struc": struc, "n_sites": len(sites),
                     "n_cogsets": len({c for c, _ in sites}),
                     "gap_rate": float(np.nanmean([gap_rate(res.sites[s][1]) for s in sites])),
                     "n_obs": sum(x != MISSING for x in cons), "consensus": " ".join(cons)})
    return pd.DataFrame(rows)


def correspondences(res, taxa, keep_cluster=lambda key: True):
    """パターンを言語ペアの対応に分解し、支持サイト数で重み付け。"""
    c = Counter()
    for key, sites in res.clusters.items():
        if not keep_cluster(key):
            continue
        struc, cons = key
        obs = [(taxa[i], x) for i, x in enumerate(cons) if x != MISSING]
        for (la, sa), (lb, sb) in combinations(obs, 2):
            c[(struc, la, sa, lb, sb)] += len(sites)
    return c


def compare_tracks(r1, r2, taxa, min_support):
    out = {}
    for stratum, keep in (("all", lambda k: True), ("low_gap", lambda k: gap_rate(k[1]) <= 0.5)):
        e1 = {k for k in r1.clusters if keep(k)}
        e2 = {k for k in r2.clusters if keep(k)}
        c1, c2 = correspondences(r1, taxa, keep), correspondences(r2, taxa, keep)
        s1 = {k for k, v in c1.items() if v >= min_support}
        s2 = {k for k, v in c2.items() if v >= min_support}
        union = sorted(set(c1) | set(c2))
        common = sorted(set(c1) & set(c2))
        su = spearmanr([c1.get(k, 0) for k in union], [c2.get(k, 0) for k in union]).statistic if len(union) > 2 else np.nan
        sc = spearmanr([c1[k] for k in common], [c2[k] for k in common]).statistic if len(common) > 2 else np.nan
        out[stratum] = {
            "n_patterns_t1": len(e1), "n_patterns_t2": len(e2),
            "jaccard_exact": len(e1 & e2) / len(e1 | e2) if e1 | e2 else np.nan,
            "n_corr_t1": len(s1), "n_corr_t2": len(s2),
            "jaccard_corr": len(s1 & s2) / len(s1 | s2) if s1 | s2 else np.nan,
            "spearman_union": su, "spearman_common": sc, "n_corr_common": len(common),
        }
    return out


def top_patterns(res, taxa, n=50):
    rows = []
    for key, sites in sorted(res.clusters.items(), key=lambda kv: -len(kv[1]))[:n]:
        struc, cons = key
        groups: dict[str, list[str]] = {}
        for t, x in zip(taxa, cons):
            groups.setdefault(x, []).append(t)
        summary = " | ".join(f"{x}:{len(ts)}" for x, ts in sorted(groups.items(), key=lambda kv: -len(kv[1])))
        rows.append({"struc": struc, "n_sites": len(sites), "n_cogsets": len({c for c, _ in sites}),
                     "gap_rate": round(gap_rate(cons), 3),
                     "high_gap": gap_rate(cons) > 0.5, "reflex_summary": summary,
                     "reflexes": " ".join(f"{t}={x}" for t, x in zip(taxa, cons) if x != MISSING)})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- 交差検証
def as_list(x):
    return x.split() if isinstance(x, str) else list(x)


def cross_validate(df, cog_col, env, minrefs, folds, seed, mask_mode):
    """概念単位 k 分割。学習概念で CoPaR パターンを学習し、テスト同源セットの語形を1つ隠して予測。

    テスト同源セットの整列は隠す語形を含めて1回だけ行い、予測時はその行を欠損 (Ø) とする。
    列ごとの正解 (隠した語形の整列上の分節) を得るためで、整列そのものには隠した語形の
    情報がわずかに入る (列の切り方)。反射音の予測には使っていない。

    予測器
      copar         学習パターンと矛盾せず1つ以上一致するクラスタの投票 (同じ構造記号のみ)。
                    該当パターンがない列は予測なし (coverage に反映、語形からは除く)
      copar+fallback copar で予測できない列は列多数決で補う
      baseline      列多数決 (隠した言語以外の観測反射で最頻のもの、'-' なら分節なし)
    """
    concepts = sorted(df.Parameter_ID.unique())
    rng = random.Random(seed)
    rng.shuffle(concepts)
    fold_of = {c: i % folds for i, c in enumerate(concepts)}
    rows, words = [], []
    for f in range(folds):
        train = df[df.Parameter_ID.map(fold_of) != f]
        test = df[df.Parameter_ID.map(fold_of) == f]
        res = run_copar(align(train, cog_col, env), minrefs)
        pred = PatternPredictor(res, min_size=2)
        D = align(test, cog_col, env)
        ci = {c: i for i, c in enumerate(D[0])}
        sets: dict[int, dict] = {}
        for k in (k for k in D if k != 0):
            row = D[k]
            cog, lang = int(row[ci["cogid"]]), row[ci["doculect"]]
            s_ = sets.setdefault(cog, {"alm": {}, "str": {}, "tok": {}, "concept": row[ci["concept"]]})
            if lang not in s_["alm"]:  # 同一言語に複数語形がある場合は最初の語形
                s_["alm"][lang] = as_list(row[ci["alignment"]])
                s_["str"][lang] = as_list(row[ci["structure"]])
                s_["tok"][lang] = as_list(row[ci["tokens"]])
        for cog in sorted(sets):
            s_ = sets[cog]
            langs = sorted(s_["alm"])
            if len(langs) < minrefs + 1:
                continue
            targets = langs if mask_mode == "all" else [rng.choice(langs)]
            width = len(s_["alm"][langs[0]])
            for L in targets:
                others = [t for t in langs if t != L]
                out, hyb, base = [], [], []
                n_pred = n_col = c_ok = b_ok_on_pred = 0
                for j in range(width):
                    col = {t: s_["alm"][t][j] for t in others}
                    if all(x == GAP for x in col.values()) and s_["alm"][L][j] == GAP:
                        continue
                    n_col += 1
                    ptn = [col.get(t, MISSING) for t in res.taxa]
                    ptn = [x.split("/")[1] if "/" in x else x for x in ptn]
                    struc = "+"  # 列で最初の非ギャップ分節の構造記号 (CoPaR と同じ規則、L を除く)
                    for t in others:
                        if s_["alm"][t][j] != GAP:
                            struc = s_["str"][t][sum(1 for x in s_["alm"][t][:j] if x != GAP)]
                            break
                    truth_j = s_["alm"][L][j]
                    obs = [x for x in ptn if x != MISSING]
                    maj = Counter(obs).most_common(1)[0][0] if obs else GAP
                    p = pred.votes(ptn, struc)(L)
                    if p is not None:
                        n_pred += 1
                        c_ok += p == truth_j
                        b_ok_on_pred += maj == truth_j
                        if p != GAP:
                            out.append(p)
                    h = p if p is not None else maj
                    if h != GAP:
                        hyb.append(h)
                    if maj != GAP:
                        base.append(maj)
                truth = s_["tok"][L]
                words.append({
                    "fold": f, "cogid": cog, "concept": s_["concept"], "lang": L, "truth": " ".join(truth),
                    "pred_copar": " ".join(out), "pred_hybrid": " ".join(hyb), "pred_baseline": " ".join(base),
                    "n_cols": n_col, "n_pred_cols": n_pred,
                    "copar_col_correct": c_ok, "baseline_col_correct_on_pred": b_ok_on_pred,
                    "copar_exact": out == truth, "copar_ned": norm_edit(out, truth),
                    "hybrid_exact": hyb == truth, "hybrid_ned": norm_edit(hyb, truth),
                    "baseline_exact": base == truth, "baseline_ned": norm_edit(base, truth)})
    w = pd.DataFrame(words)
    for f, g in w.groupby("fold"):
        rows.append(_cv_row(g, fold=f))
    return pd.DataFrame(rows), w


def _cv_row(g, **extra):
    npc = g.n_pred_cols.sum()
    return {**extra, "n_masked": len(g),
            "coverage": g.n_pred_cols.sum() / g.n_cols.sum(),
            "copar_col_acc": g.copar_col_correct.sum() / npc if npc else np.nan,
            "baseline_col_acc_same_cols": g.baseline_col_correct_on_pred.sum() / npc if npc else np.nan,
            "copar_exact": g.copar_exact.mean(), "copar_ned": g.copar_ned.mean(),
            "hybrid_exact": g.hybrid_exact.mean(), "hybrid_ned": g.hybrid_ned.mean(),
            "baseline_exact": g.baseline_exact.mean(), "baseline_ned": g.baseline_ned.mean()}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--auto-tsv", type=Path, default=DERIVED / "autocog_runs10000_seed42.tsv")
    ap.add_argument("--auto-col", default="lexstat@0.65")
    ap.add_argument("--minrefs", type=int, nargs="+", default=[2, 3, 5])
    ap.add_argument("--envs", nargs="+", default=list(ENVS), choices=ENVS)
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--cv", choices=["all", "none", "default"], default="all",
                    help="all=全条件で CV / default=minrefs3・prosodic のみ / none=CV なし")
    ap.add_argument("--mask", choices=["one", "all"], default="one",
                    help="テスト同源セットごとに隠す言語: one=seed で1つ / all=全言語を順に")
    ap.add_argument("--min-support", type=int, default=2)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--tag", default=None)
    args = ap.parse_args()
    quiet()
    random.seed(args.seed)
    np.random.seed(args.seed)
    tag = args.tag or f"seed{args.seed}"
    out = RESULTS2 / tag
    der = DERIVED / "phase2" / tag
    out.mkdir(parents=True, exist_ok=True)
    der.mkdir(parents=True, exist_ok=True)

    t_all = time.perf_counter()
    df, n_multi = load_tracks(args.auto_tsv, args.auto_col)
    (der / "taxa.txt").write_text("\n".join(sorted(df.Language_ID.unique())) + "\n", encoding="utf-8")
    tracks = {"track1_expert": "cogid", "track2_auto": "autocog"}
    timing, summ, comp, tops, cvs = {}, [], [], [], []
    for env in args.envs:
        aligned = {}
        for tr, col in tracks.items():
            t0 = time.perf_counter()
            aligned[tr] = align(df, col, env)
            timing[f"align_{tr}_{env}_s"] = round(time.perf_counter() - t0, 2)
        for m in args.minrefs:
            res = {}
            for tr, col in tracks.items():
                t0 = time.perf_counter()
                r = run_copar(aligned[tr], m)
                timing[f"copar_{tr}_m{m}_{env}_s"] = round(time.perf_counter() - t0, 2)
                res[tr] = r
                if r.taxa != sorted(df.Language_ID.unique()):
                    raise ValueError("CoPaR の言語順が想定 (ソート順) と異なる")
                st = site_table(r, tr, m, env)
                st.to_csv(der / f"sites_{tr}_m{m}_{env}.tsv", sep="\t", index=False)
                cluster_table(r).to_csv(der / f"clusters_{tr}_m{m}_{env}.tsv", sep="\t", index=False)
                sizes = st.cluster_size
                summ.append({"track": tr, "minrefs": m, "env": env,
                             "n_cogsets_used": st.cogid.nunique(), "n_sites": len(st),
                             "n_patterns": len(r.clusters),
                             "n_patterns_size>=2": int(sum(len(v) >= 2 for v in r.clusters.values())),
                             "share_sites_in_size>=2": float((sizes >= 2).mean()) if len(st) else np.nan,
                             "share_high_gap_sites": float((st.gap_rate > 0.5).mean()) if len(st) else np.nan,
                             "n_high_gap_sites": int((st.gap_rate > 0.5).sum())})
                if tr == "track1_expert":
                    tp = top_patterns(r, r.taxa)
                    tp.insert(0, "env", env)
                    tp.insert(0, "minrefs", m)
                    tp.insert(0, "rank", range(1, len(tp) + 1))
                    tops.append(tp)
            for stratum, v in compare_tracks(res["track1_expert"], res["track2_auto"],
                                             res["track1_expert"].taxa, args.min_support).items():
                comp.append({"minrefs": m, "env": env, "stratum": stratum, **v})
            do_cv = args.cv == "all" or (args.cv == "default" and m == 3 and env == "prosodic")
            if do_cv:
                for tr, col in tracks.items():
                    t0 = time.perf_counter()
                    fr, w = cross_validate(df, col, env, m, args.folds, args.seed, args.mask)
                    timing[f"cv_{tr}_m{m}_{env}_s"] = round(time.perf_counter() - t0, 2)
                    fr.insert(0, "env", env)
                    fr.insert(0, "minrefs", m)
                    fr.insert(0, "track", tr)
                    cvs.append(fr)
                    w.to_csv(der / f"cv_words_{tr}_m{m}_{env}.tsv", sep="\t", index=False)
            print(f"done minrefs={m} env={env}", flush=True)

    pd.DataFrame(summ).to_csv(out / "config_summary.csv", index=False)
    pd.DataFrame(comp).round(4).to_csv(out / "track_comparison.csv", index=False)
    pd.concat(tops).to_csv(out / "top50_patterns_track1.csv", index=False)
    if cvs:
        cv = pd.concat(cvs)
        cv.round(4).to_csv(out / "cv_prediction.csv", index=False)
        agg = pd.DataFrame([
            _cv_row(pd.read_csv(der / f"cv_words_{tr}_m{m}_{env}.tsv", sep="\t"), track=tr, minrefs=m, env=env)
            for tr, m, env in cv[["track", "minrefs", "env"]].drop_duplicates().itertuples(index=False)])
        agg.round(4).to_csv(out / "cv_summary.csv", index=False)
    timing["total_s"] = round(time.perf_counter() - t_all, 2)
    write_json(out / "run_meta.json", {
        "tag": tag, "seed": args.seed, "minrefs": args.minrefs, "envs": args.envs, "folds": args.folds,
        "cv": args.cv, "mask": args.mask, "min_support": args.min_support,
        "auto_tsv": str(args.auto_tsv.relative_to(ROOT)) if args.auto_tsv.is_relative_to(ROOT) else str(args.auto_tsv),
        "auto_col": args.auto_col, "auto_tsv_sha256": sha256(args.auto_tsv),
        "data_sha256": {f: sha256(LEEJAPONIC / f) for f in ("forms.csv", "cognates.csv")},
        "n_forms_multi_cogset": n_multi, "versions": {**versions(), "lingrex": _ver("lingrex")},
        "timing": timing})
    print(pd.DataFrame(summ).to_string(index=False))
    print(pd.DataFrame(comp).round(3).to_string(index=False))
    if cvs:
        print(agg.round(3).to_string(index=False))
    print(timing)


def _ver(pkg):
    import importlib.metadata as md
    return md.version(pkg)


if __name__ == "__main__":
    main()
