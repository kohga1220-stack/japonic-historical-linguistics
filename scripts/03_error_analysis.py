"""第1フェーズ 03: 自動判定と専門家判定の不一致の分類。

同一概念内の語形ペアのうち、専門家判定と自動判定が食い違うものを分類する。
    Type A  過剰統合 (over-merge): 自動=同源、専門家=非同源
    Type B  過小統合 (under-merge): 専門家=同源、自動=非同源
    Type C  部分同源・複合語疑い: A/B のうち、語形の一方が他方を2分節以上含む、
            または語頭/語末の2分節以上を共有しつつ長さが2分節以上違うもの
            (形態素分割をしない無加工ベースラインのため、接辞・複合の差で食い違った可能性が高い)
            direction 列に元の A/B 方向を残す
Type C は分節列の形だけに基づく発見的判定であり、形態論的分析ではない。

使い方
    python scripts/03_error_analysis.py --tag runs100_seed42 [--method lexstat] [--threshold 0.55]
    閾値を省略すると 02 の best_by_method.csv の最良閾値を使う。

入力  data/derived/autocog_<tag>.tsv, results/phase1/<tag>/best_by_method.csv
出力  results/phase1/<tag>/mismatch_details.csv  (不一致ペア全件)
      results/phase1/<tag>/mismatch_summary.md
"""
from __future__ import annotations

import argparse

import numpy as np
import pandas as pd

from common import DERIVED, RESULTS, k_stratum, pair_stratum

MIN_SHARED = 2   # 共有・包含とみなす最小分節数
MIN_LEN_DIFF = 2  # 長さの差の最小分節数


def contains(long: list[str], short: list[str]) -> bool:
    n = len(short)
    return any(long[i:i + n] == short for i in range(len(long) - n + 1))


def common_prefix(a, b) -> int:
    n = 0
    for x, y in zip(a, b):
        if x != y:
            break
        n += 1
    return n


def type_c_reason(a: list[str], b: list[str]) -> str:
    short, long = (a, b) if len(a) <= len(b) else (b, a)
    if len(short) >= MIN_SHARED and len(long) > len(short) and contains(long, short):
        return "containment"
    if len(long) - len(short) >= MIN_LEN_DIFF:
        if common_prefix(a, b) >= MIN_SHARED:
            return "shared_prefix+length_diff"
        if common_prefix(a[::-1], b[::-1]) >= MIN_SHARED:
            return "shared_suffix+length_diff"
    return ""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="runs100_seed42")
    ap.add_argument("--method", default="lexstat", choices=["lexstat", "sca", "edit-dist", "turchin"])
    ap.add_argument("--threshold", type=float, default=None)
    args = ap.parse_args()
    out = RESULTS / args.tag

    if args.method == "turchin":
        col = "turchin"
    else:
        th = args.threshold
        if th is None:
            best = pd.read_csv(out / "best_by_method.csv")
            th = float(best.loc[best.method == args.method, "threshold"].iloc[0])
        col = f"{args.method}@{th:.2f}"
    df = pd.read_csv(DERIVED / f"autocog_{args.tag}.tsv", sep="\t")
    df["seg"] = df.Segments.map(lambda s: [t.split("/")[-1] for t in s.split()])

    rows = []
    n_pairs = 0
    for concept, g in df.groupby("Parameter_ID", sort=True):
        g = g.reset_index(drop=True)
        gold, test = g.cogid.to_numpy(), g[col].to_numpy()
        k = len(set(gold))
        iu, ju = np.triu_indices(len(g), 1)
        n_pairs += len(iu)
        sg, st = gold[iu] == gold[ju], test[iu] == test[ju]
        for i, j, e, a in zip(iu[sg != st], ju[sg != st], sg[sg != st], st[sg != st]):
            ra, rb = g.loc[i], g.loc[j]
            direction = "over_merge" if a else "under_merge"
            reason = type_c_reason(ra.seg, rb.seg)
            rows.append({
                "concept": concept, "K_expert": k, "K_stratum": k_stratum(k),
                "lang_a": ra.Language_ID, "form_a": ra.Value, "segments_a": " ".join(ra.seg),
                "lang_b": rb.Language_ID, "form_b": rb.Value, "segments_b": " ".join(rb.seg),
                "expert_a": ra.cogid, "expert_b": rb.cogid, "auto_a": ra[col], "auto_b": rb[col],
                "region_stratum": pair_stratum(ra.Language_ID, rb.Language_ID),
                "direction": direction,
                "type": "C" if reason else ("A" if a else "B"),
                "c_reason": reason,
            })
    mm = pd.DataFrame(rows)
    mm.to_csv(out / "mismatch_details.csv", index=False)

    def table(by):
        t = mm.pivot_table(index=by, columns="type", values="concept", aggfunc="size", fill_value=0)
        t["total"] = t.sum(axis=1)
        return t.to_markdown()

    by_concept = (mm.groupby(["concept", "type"]).size().unstack(fill_value=0)
                  .assign(total=lambda x: x.sum(axis=1)).sort_values("total", ascending=False).head(15))
    md = [f"# 不一致分析 ({col}, tag={args.tag})", "",
          f"- 同一概念内の語形ペア: {n_pairs:,} / 不一致: {len(mm):,} ({len(mm) / n_pairs:.2%})",
          "- Type A 過剰統合 / Type B 過小統合 / Type C 部分同源・複合語疑い (発見的判定、direction に元方向)", "",
          "## 種別", "", mm.type.value_counts().to_frame("n").to_markdown(), "",
          "## Type C の内訳 (元方向 × 理由)", "",
          mm[mm.type == "C"].groupby(["direction", "c_reason"]).size().to_frame("n").to_markdown(), "",
          "## 地域ペア層 × 種別", "", table("region_stratum"), "",
          "## 概念変異度 K 層 × 種別", "", table("K_stratum"), "",
          "## 不一致の多い概念 (上位15)", "", by_concept.to_markdown(), ""]
    (out / "mismatch_summary.md").write_text("\n".join(md), encoding="utf-8")
    print("\n".join(md))


if __name__ == "__main__":
    main()
