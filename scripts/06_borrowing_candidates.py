"""第2フェーズ 06: 借用「候補」の順位付け (文献照合の優先順位を決めるための指標)。

このスコアは借用を判定するものではない。音対応の不規則さや地域間の分布の偏りを数値化し、
文献での確認 (Gemini 担当) をどの語形から始めるかの目安にするだけである。
継承語・方言接触・調査上の転写差・同源判定の誤りでも同じ値になりうる。

語形単位の生特徴量 (すべて「大きいほど要確認」の向き)
  f1_corr_irregularity        05 の Track1 (専門家同源) CoPaR パターンで、その語形の言語の反射を
                              他言語から leave-one-out 予測 (自分のクラスタを除く、サイズ>=2 のパターン) したとき
                              外れた割合。予測できたサイトがなければ欠損
  f2_cross_region_similarity  同じ概念の他地域 (本土↔琉球) の語形との最大類似度 (1 - 正規化編集距離)
  f3_own_region_rarity        同じ地域で同じ概念を持つ他変種のうち、同じ専門家同源セットに属さない割合
  f4_cogset_other_region_share 自分の専門家同源セットの他メンバーのうち他地域の変種の割合
  f5_expert_auto_disagreement 同じ概念内で専門家判定と自動判定 (Track2) の B-cubed F1 を語形ごとに出し、1 - F1

borrowing_suspicion_score (0–1): 各特徴量を全語形内の百分位順位 (0–1) にし、
利用可能な特徴量 (3つ以上) の単純平均。重み付けはしていない。
candidate_layer_tag: 次の規則で付ける記述的なタグ (複数可、';' 区切り)。断定ではない
  ryukyu_form_close_to_mainland_set    琉球の語形で f4 >= 0.5 かつ f2 の百分位 >= 0.8
  mainland_form_close_to_ryukyu_set    本土の語形で同上
  irregular_correspondence             f1 の百分位 >= 0.8
  auto_expert_disagreement             f5 の百分位 >= 0.8
  historical_variety                   Old / Middle Japanese (同時代比較ではない点に注意)
  no_strong_signal                     上記なし

使い方
    python scripts/06_borrowing_candidates.py --copar-tag smoke_seed42 --auto-tsv data/derived/autocog_runs100_seed42.tsv
出力
    results/phase2/<copar-tag>/borrowing_top100.csv, borrowing_summary.md
    data/derived/phase2/<copar-tag>/borrowing_features_all.tsv (全語形)
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DERIVED, ROOT, load_leejaponic, region  # noqa: E402
from phase2_common import GAP, MISSING, PatternPredictor, norm_edit, quiet  # noqa: E402

RESULTS2 = ROOT / "results" / "phase2"
HISTORICAL = {"OldJapanese", "MiddleJapanese"}
FEATURES = ["f1_corr_irregularity", "f2_cross_region_similarity", "f3_own_region_rarity",
            "f4_cogset_other_region_share", "f5_expert_auto_disagreement"]


def f1_irregularity(der: Path, minrefs: int, env: str) -> pd.DataFrame:
    taxa = (der / "taxa.txt").read_text(encoding="utf-8").split()
    cl = pd.read_csv(der / f"clusters_track1_expert_m{minrefs}_{env}.tsv", sep="\t", keep_default_na=False)
    st = pd.read_csv(der / f"sites_track1_expert_m{minrefs}_{env}.tsv", sep="\t", keep_default_na=False)
    pred = PatternPredictor(taxa=taxa, min_size=2, table=[
        (int(r.cluster), r.struc, tuple(r.consensus.split(" ")), int(r.n_sites)) for r in cl.itertuples()])
    hit, tot = {}, {}
    for r in st.itertuples():
        ptn = r.pattern.split(" ")
        vote = pred.votes(ptn, r.struc, exclude_cluster=int(r.cluster))
        for L, x in zip(taxa, ptn):
            if x == MISSING:
                continue
            p = vote(L)
            if p is None:
                continue
            key = (int(r.cogid), L)
            tot[key] = tot.get(key, 0) + 1
            hit[key] = hit.get(key, 0) + (p != x)
    return pd.DataFrame([{"cogid": c, "Language_ID": L, "f1_corr_irregularity": hit[(c, L)] / n,
                          "f1_n_sites": n} for (c, L), n in tot.items()])


def per_form_bcubed_f1(gold: np.ndarray, test: np.ndarray) -> np.ndarray:
    sg = gold[:, None] == gold[None, :]
    st = test[:, None] == test[None, :]
    inter = (sg & st).sum(1)
    p, r = inter / st.sum(1), inter / sg.sum(1)
    return 2 * p * r / (p + r)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--copar-tag", required=True, help="05 の --tag")
    ap.add_argument("--minrefs", type=int, default=3)
    ap.add_argument("--env", default="prosodic", choices=["none", "prosodic"])
    ap.add_argument("--auto-tsv", type=Path, default=DERIVED / "autocog_runs10000_seed42.tsv")
    ap.add_argument("--auto-col", default="lexstat@0.65")
    ap.add_argument("--top", type=int, default=100)
    ap.add_argument("--seed", type=int, default=42, help="記録用 (この処理に乱数は使わない)")
    args = ap.parse_args()
    quiet()
    der = DERIVED / "phase2" / args.copar_tag
    out = RESULTS2 / args.copar_tag

    df, _ = load_leejaponic()
    auto = pd.read_csv(args.auto_tsv, sep="\t", usecols=["ID", args.auto_col])
    df = df.merge(auto.rename(columns={args.auto_col: "autocog"}), on="ID")
    df["region"] = df.Language_ID.map(region)

    # f2: 他地域の同概念語形との最大類似度
    f2 = np.full(len(df), np.nan)
    for _, g in df.groupby("Parameter_ID"):
        toks = list(g.tokens)
        regs = g.region.to_numpy()
        for a, ia in enumerate(g.index):
            sims = [1 - norm_edit(toks[a], toks[b]) for b in range(len(g)) if regs[b] != regs[a]]
            f2[df.index.get_loc(ia)] = max(sims) if sims else np.nan
    df["f2_cross_region_similarity"] = f2

    # f3 / f4: 専門家同源セットの地域分布 (変種単位で数える)
    concept_langs = df.groupby(["Parameter_ID", "region"]).Language_ID.agg(set).to_dict()
    cog_langs = df.groupby("cogid").Language_ID.agg(set).to_dict()
    f3, f4 = [], []
    for r in df.itertuples():
        own_langs = concept_langs.get((r.Parameter_ID, r.region), set()) - {r.Language_ID}
        members = cog_langs[r.cogid] - {r.Language_ID}
        sharing = {m for m in members if region(m) == r.region}
        f3.append(1 - len(sharing & own_langs) / len(own_langs) if own_langs else np.nan)
        f4.append(sum(region(m) != r.region for m in members) / len(members) if members else np.nan)
    df["f3_own_region_rarity"] = f3
    df["f4_cogset_other_region_share"] = f4

    # f5: 専門家 vs 自動の語形別 B-cubed
    f5 = pd.Series(np.nan, index=df.index)
    for _, g in df.groupby("Parameter_ID"):
        f5.loc[g.index] = 1 - per_form_bcubed_f1(g.cogid.to_numpy(), g.autocog.to_numpy())
    df["f5_expert_auto_disagreement"] = f5

    # f1: CoPaR パターンからの外れ
    irr = f1_irregularity(der, args.minrefs, args.env)
    df = df.merge(irr, on=["cogid", "Language_ID"], how="left")

    pct = df[FEATURES].rank(pct=True)
    df["n_features_used"] = pct.notna().sum(axis=1)
    df["borrowing_suspicion_score"] = pct.mean(axis=1).where(df.n_features_used >= 3)

    def tags(i, r):
        t = []
        if r.region == "ryukyu" and r.f4_cogset_other_region_share >= 0.5 and pct.at[i, "f2_cross_region_similarity"] >= 0.8:
            t.append("ryukyu_form_close_to_mainland_set")
        if (r.region == "mainland" and r.Language_ID not in HISTORICAL and r.f4_cogset_other_region_share >= 0.5
                and pct.at[i, "f2_cross_region_similarity"] >= 0.8):
            t.append("mainland_form_close_to_ryukyu_set")
        if pct.at[i, "f1_corr_irregularity"] >= 0.8:
            t.append("irregular_correspondence")
        if pct.at[i, "f5_expert_auto_disagreement"] >= 0.8:
            t.append("auto_expert_disagreement")
        if r.Language_ID in HISTORICAL:
            t.append("historical_variety")
        return ";".join(t) if t else "no_strong_signal"
    df["candidate_layer_tag"] = [tags(i, r) for i, r in df.iterrows()]

    cols = ["ID", "Language_ID", "region", "Parameter_ID", "Value", "Segments", "cogid", "autocog",
            *FEATURES, "f1_n_sites", "n_features_used", "borrowing_suspicion_score", "candidate_layer_tag"]
    full = df[cols].sort_values("borrowing_suspicion_score", ascending=False)
    full.to_csv(der / "borrowing_features_all.tsv", sep="\t", index=False)
    top = full.head(args.top).round(4)
    top.insert(0, "rank", range(1, len(top) + 1))
    top.to_csv(out / "borrowing_top100.csv", index=False)

    tag_counts = full.candidate_layer_tag.str.split(";").explode().value_counts()
    top_tags = top.candidate_layer_tag.str.split(";").explode().value_counts()
    md = ["# 借用候補の順位付け (要文献確認リスト)", "",
          "スコアは借用の判定ではない。文献照合の優先順位付けのための指標で、継承・方言接触・転写差・",
          "同源判定の誤りでも高くなりうる。", "",
          f"- 入力: CoPaR Track1 minrefs={args.minrefs} env={args.env} (05 tag={args.copar_tag})、"
          f"自動判定 {args.auto_tsv.name}:{args.auto_col}",
          f"- 語形 {len(full):,}、スコア算出 {int(full.borrowing_suspicion_score.notna().sum()):,}"
          f"（特徴量3つ以上）、f1 算出 {int(full.f1_corr_irregularity.notna().sum()):,}", "",
          "## 特徴量の要約", "", full[FEATURES].describe().round(3).to_markdown(), "",
          "## 特徴量間の Spearman 相関", "", full[FEATURES].corr(method="spearman").round(2).to_markdown(), "",
          "## タグ件数 (全語形 / 上位100)", "",
          pd.DataFrame({"all": tag_counts, f"top{args.top}": top_tags}).fillna(0).astype(int).to_markdown(), "",
          "## 上位20", "",
          top.head(20)[["rank", "Language_ID", "Parameter_ID", "Value", "borrowing_suspicion_score",
                        "candidate_layer_tag"]].to_markdown(index=False), ""]
    (out / "borrowing_summary.md").write_text("\n".join(md), encoding="utf-8")
    print("\n".join(md))


if __name__ == "__main__":
    main()
