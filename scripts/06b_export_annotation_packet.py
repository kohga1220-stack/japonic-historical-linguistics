"""第3フェーズ 06b: 質的照合・アノテーション用パケット (docs/phase2_annotation_packet.md) を生成する。

第1部: Track1 (expert, minrefs=3, env=prosodic) 上位50パターンの要約表と代表語形 3〜5 件
第2部: 上位100借用候補の (概念ID × 同源セットID) 集約表と個別 form_id 対応表（短語形・歴史変種に事前フラグ）

入力:
    results/phase2/main_seed42/top50_patterns_track1.csv
    results/phase2/main_seed42/borrowing_top100.csv
    data/derived/phase2/main_seed42/clusters_track1_expert_m3_prosodic.tsv
    data/derived/phase2/main_seed42/sites_track1_expert_m3_prosodic.tsv
    data/derived/phase2/main_seed42/taxa.txt
    data/leejaponic/cldf/{forms,cognates}.csv (common.load_leejaponic 経由、非改変)

出力:
    docs/phase2_annotation_packet.md
"""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from common import DERIVED, ROOT, load_leejaponic

PHASE2_RES = ROOT / "results" / "phase2"
PHASE2_DER = DERIVED / "phase2"

# 代表地点（本土・歴史・北琉球・南琉球をバランスよくカバー）
REP_LANGS_REFLEX = ["OldJapanese", "Tokyo", "Kyoto", "Kagoshima", "Naze", "Okinawa", "Hirara", "Ishigaki", "Yonaguni"]
REP_LANGS_WORDS = ["OldJapanese", "Tokyo", "Kyoto", "Okinawa", "Hirara", "Yonaguni"]
HISTORICAL_LANGS = {"OldJapanese", "MiddleJapanese"}
SHORT_SEG_THRESHOLD = 2


def parse_reflex_map(reflexes_str: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for tok in str(reflexes_str).split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            out[k] = v
    return out


def format_rep_reflexes(rmap: dict[str, str]) -> str:
    short_names = {
        "OldJapanese": "OJ", "Tokyo": "Tky", "Kyoto": "Kyt", "Kagoshima": "Kgs",
        "Naze": "Naz", "Okinawa": "Okn", "Hirara": "Hir", "Ishigaki": "Ish", "Yonaguni": "Yon",
    }
    parts = [f"{short_names[l]}:{rmap.get(l, 'Ø')}" for l in REP_LANGS_REFLEX]
    return " / ".join(parts)


def build_part1(tag: str, minrefs: int, env: str, df_forms: pd.DataFrame) -> tuple[list[str], dict]:
    top50 = pd.read_csv(PHASE2_RES / tag / "top50_patterns_track1.csv")
    sub = top50[(top50["minrefs"] == minrefs) & (top50["env"] == env)].sort_values("rank").reset_index(drop=True)

    clusters = pd.read_csv(PHASE2_DER / tag / f"clusters_track1_expert_m{minrefs}_{env}.tsv", sep="\t")
    sites = pd.read_csv(PHASE2_DER / tag / f"sites_track1_expert_m{minrefs}_{env}.tsv", sep="\t")
    taxa = (PHASE2_DER / tag / "taxa.txt").read_text(encoding="utf-8").splitlines()

    # (struc, consensus_key) -> cluster id の対応付け
    cons_to_cid: dict[tuple[str, str], int] = {}
    for r in clusters.itertuples():
        cons_to_cid[(str(r.struc), str(r.consensus))] = int(r.cluster)

    # cogid -> concept & representative forms
    cog_to_concept: dict[int, str] = {}
    cog_to_forms: dict[int, dict[str, str]] = {}
    for cid, g in df_forms.groupby("cogid"):
        cog_to_concept[int(cid)] = str(g["Parameter_ID"].iloc[0])
        cog_to_forms[int(cid)] = dict(zip(g["Language_ID"], g["Value"]))

    # cluster -> unique cogids (in site order)
    cluster_to_cogids: dict[int, list[int]] = {}
    for cid, g in sites.groupby("cluster"):
        cluster_to_cogids[int(cid)] = list(dict.fromkeys(int(x) for x in g["cogid"]))

    lines = [
        f"## 第1部: Track1（専門家判定）上位50音韻対応パターン（`minrefs={minrefs}`, `env={env}`）",
        "",
        "- `high_gap` はサイト内非欠損反射のうちギャップ `-` が 50% 超のパターンを示す事前フラグ。",
        "- 代表反射略号: `OJ`=OldJapanese, `Tky`=Tokyo, `Kyt`=Kyoto, `Kgs`=Kagoshima, `Naz`=Naze, `Okn`=Okinawa, `Hir`=Hirara, `Ish`=Ishigaki, `Yon`=Yonaguni。",
        "- 各パターンの代表語形は、当該パターンに属する同源セットから最大 5 概念（3〜5 件）を抽出。",
        "",
        "### 1.1 上位50パターン要約表",
        "",
        "| rank | struc | n_sites | n_cogsets | gap_rate | flag | reflex_summary | 代表9地点反射 |",
        "|---:|:---:|---:|---:|---:|:---|:---|:---|",
    ]

    detail_lines = [
        "",
        "### 1.2 各パターンの代表語形（3〜5件）",
        "",
    ]

    n_high_gap = 0
    matched_clusters = 0
    for r in sub.itertuples():
        rmap = parse_reflex_map(r.reflexes)
        cons_str = " ".join(rmap.get(t, "Ø") for t in taxa)
        cid = cons_to_cid.get((str(r.struc), cons_str))
        flag = "HIGH_GAP" if bool(r.high_gap) else ""
        if flag:
            n_high_gap += 1
        rep_ref = format_rep_reflexes(rmap)
        lines.append(
            f"| {int(r.rank)} | `{r.struc}` | {int(r.n_sites)} | {int(r.n_cogsets)} | {float(r.gap_rate):.3f} | {flag} | `{r.reflex_summary}` | `{rep_ref}` |"
        )

        # 代表語形 3〜5 件
        examples = []
        if cid is not None and cid in cluster_to_cogids:
            matched_clusters += 1
            for cogid in cluster_to_cogids[cid][:5]:
                concept = cog_to_concept.get(cogid, f"cog{cogid}")
                fmap = cog_to_forms.get(cogid, {})
                picked = [f"{l}={fmap[l]}" for l in REP_LANGS_WORDS if l in fmap]
                if len(picked) < 3:
                    for l, v in fmap.items():
                        if l not in REP_LANGS_WORDS:
                            picked.append(f"{l}={v}")
                        if len(picked) >= 4:
                            break
                examples.append(f"**{concept}** (cogid={cogid}): " + ", ".join(picked[:5]))
        ex_text = " ; ".join(examples) if examples else "(対応サイト取得不可)"
        detail_lines.append(f"- **Rank {int(r.rank)}** (`struc={r.struc}`, sites={int(r.n_sites)}, `{r.reflex_summary}`" + (f", `{flag}`" if flag else "") + f"): {ex_text}")

    lines.extend(detail_lines)
    stats = {
        "n_patterns": len(sub),
        "n_high_gap": n_high_gap,
        "matched_clusters": matched_clusters,
    }
    return lines, stats


def build_part2(tag: str) -> tuple[list[str], dict]:
    b100 = pd.read_csv(PHASE2_RES / tag / "borrowing_top100.csv").sort_values("rank").reset_index(drop=True)
    b100["n_seg"] = b100["Segments"].map(lambda s: len(str(s).split()))

    def make_pre_flags(r) -> str:
        flags = []
        if int(r.n_seg) <= SHORT_SEG_THRESHOLD:
            flags.append("SHORT_FORM")
        if str(r.Language_ID) in HISTORICAL_LANGS:
            flags.append("HISTORICAL")
        return ";".join(flags)

    b100["pre_flags"] = [make_pre_flags(r) for r in b100.itertuples()]

    # (Parameter_ID, cogid) で集約し、min_rank 順に group_id (G01..) を採番
    grp_rows = []
    for (param, cogid), g in b100.groupby(["Parameter_ID", "cogid"], sort=False):
        g = g.sort_values("rank")
        regions = g["region"].value_counts().to_dict()
        reg_str = ", ".join(f"{k}:{v}" for k, v in sorted(regions.items()))
        tags = sorted({t for s in g["candidate_layer_tag"].dropna() for t in str(s).split(";") if t})
        pflags = sorted({f for s in g["pre_flags"] for f in str(s).split(";") if f})
        samples = [f"{r.Language_ID}:{r.Value}" for r in g.head(4).itertuples()]
        if len(g) > 4:
            samples.append(f"…(+{len(g) - 4})")
        grp_rows.append({
            "Parameter_ID": param,
            "cogid": int(cogid),
            "n_forms": len(g),
            "min_rank": int(g["rank"].min()),
            "max_score": round(float(g["borrowing_suspicion_score"].max()), 4),
            "regions": reg_str,
            "sample_forms": ", ".join(samples),
            "tags_union": ";".join(tags),
            "pre_flags": ";".join(pflags),
        })
    grp_df = pd.DataFrame(grp_rows).sort_values(["min_rank", "Parameter_ID", "cogid"]).reset_index(drop=True)
    grp_df.insert(0, "group_id", [f"G{i + 1:02d}" for i in range(len(grp_df))])

    key_to_gid = {(r.Parameter_ID, int(r.cogid)): r.group_id for r in grp_df.itertuples()}
    b100["group_id"] = [key_to_gid[(r.Parameter_ID, int(r.cogid))] for r in b100.itertuples()]

    n_short = int((b100["n_seg"] <= SHORT_SEG_THRESHOLD).sum())
    n_hist = int(b100["Language_ID"].isin(HISTORICAL_LANGS).sum())

    lines = [
        "",
        "---",
        "",
        "## 第2部: 上位100借用候補（要文献確認リスト・断定なし）",
        "",
        "- **注意**: スコアは借用の断定ではなく文献照合の優先順位付けである。",
        f"- **事前フラグ**: `SHORT_FORM`（分節数 ≤ {SHORT_SEG_THRESHOLD}、該当 {n_short}/100 件）、`HISTORICAL`（`OldJapanese` / `MiddleJapanese`、該当 {n_hist}/100 件）。",
        f"- 上位 100 語形は **{len(grp_df)} グループ**（`Parameter_ID × cogid`）に集約される。",
        "",
        "### 2.1 概念ID × 同源セットID 集約表",
        "",
        "| group_id | Parameter_ID | cogid | n_forms | min_rank | max_score | regions | pre_flags | sample_forms | tags_union |",
        "|:---|:---|---:|---:|---:|---:|:---|:---|:---|:---|",
    ]
    for r in grp_df.itertuples():
        lines.append(
            f"| {r.group_id} | `{r.Parameter_ID}` | {r.cogid} | {r.n_forms} | {r.min_rank} | {r.max_score:.4f} | {r.regions} | `{r.pre_flags}` | {r.sample_forms} | `{r.tags_union}` |"
        )

    lines.extend([
        "",
        "### 2.2 個別 `form_id` 対応表（全100件）",
        "",
        "| rank | group_id | form_id | Language_ID | region | Parameter_ID | cogid | Value | n_seg | score | f1 | f2 | f3 | f4 | f5 | pre_flags | candidate_layer_tag |",
        "|---:|:---|:---|:---|:---|:---|---:|:---|---:|---:|---:|---:|---:|---:|---:|:---|:---|",
    ])
    def fmt_f(v) -> str:
        return "" if pd.isna(v) else f"{float(v):.3f}"

    for r in b100.itertuples():
        lines.append(
            f"| {int(r.rank)} | {r.group_id} | `{r.ID}` | {r.Language_ID} | {r.region} | `{r.Parameter_ID}` | {int(r.cogid)} | {r.Value} | {int(r.n_seg)} | {float(r.borrowing_suspicion_score):.4f} | {fmt_f(r.f1_corr_irregularity)} | {fmt_f(r.f2_cross_region_similarity)} | {fmt_f(r.f3_own_region_rarity)} | {fmt_f(r.f4_cogset_other_region_share)} | {fmt_f(r.f5_expert_auto_disagreement)} | `{r.pre_flags}` | `{r.candidate_layer_tag}` |"
        )

    stats = {
        "n_forms": len(b100),
        "n_groups": len(grp_df),
        "n_short_forms": n_short,
        "n_historical": n_hist,
    }
    return lines, stats


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="main_seed42")
    ap.add_argument("--minrefs", type=int, default=3)
    ap.add_argument("--env", default="prosodic")
    ap.add_argument("--out", default=str(ROOT / "docs" / "phase2_annotation_packet.md"))
    args = ap.parse_args()

    df_forms, _ = load_leejaponic()
    p1_lines, p1_stats = build_part1(args.tag, args.minrefs, args.env, df_forms)
    p2_lines, p2_stats = build_part2(args.tag)

    header = [
        "# 第2フェーズ 質的照合・アノテーション用パケット",
        "",
        f"- **生成元**: `results/phase2/{args.tag}/`（`minrefs={args.minrefs}`, `env={args.env}`, `seed=42`）",
        f"- **第1部**: Track1 上位 {p1_stats['n_patterns']} パターン（うち `HIGH_GAP`: {p1_stats['n_high_gap']} 件、代表語形紐づけ: {p1_stats['matched_clusters']}/{p1_stats['n_patterns']} 件）",
        f"- **第2部**: 上位 {p2_stats['n_forms']} 借用候補 → **{p2_stats['n_groups']} グループ**（`Parameter_ID × cogid`）、事前フラグ `SHORT_FORM`: {p2_stats['n_short_forms']} 件 / `HISTORICAL`: {p2_stats['n_historical']} 件",
        "",
    ]

    footer = [
        "",
        "---",
        "",
        "## 返却用アノテーション CSV 仕様（ステップ2 ゲート1 受け入れ形式）",
        "",
        "- `results/phase2/annotated_patterns_top50.csv`（またはリポジトリ指定パス）: 必須キー列 `rank`（1–50）および質的評価列（例: `sound_law_status`, `linguistic_note`）。",
        "- `results/phase2/annotated_borrowing_top100.csv`: 必須キー列 `form_id`（`ID`）または `group_id`、判定列（例: `borrowing_status`, `mask_in_dataset_c` [true/false], `note`）。",
        "",
    ]

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("\n".join(header + p1_lines + p2_lines + footer), encoding="utf-8")
    print(f"Wrote {out_path} ({out_path.stat().st_size:,} bytes)")
    print("Part 1 stats:", p1_stats)
    print("Part 2 stats:", p2_stats)


if __name__ == "__main__":
    main()
