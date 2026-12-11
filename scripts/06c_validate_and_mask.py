"""第3フェーズ 06c: 借用アノテーション CSV のスキーマ検証と、ハイブリッド基準による借用マスクの生成。

入力
  --annotations : 06b パケット (docs/phase2_annotation_packet.md「返却用アノテーション CSV 仕様」) に従って
                  返却された results/phase2/annotated_borrowing_top100.csv。
                  省略時・ファイルが無い時・ヘッダのみの時は「文献照合済みゼロ」として扱う。
  --top100      : results/phase2/<tag>/borrowing_top100.csv (group_id を語形に展開するため)
  --features    : 06 の data/derived/phase2/<tag>/borrowing_features_all.tsv
  --column-map  : 列名が下と違う場合の対応 JSON (例: '{"FormID": "form_id"}')

アノテーション CSV のスキーマ (06b パケットの仕様に合わせる。列順は自由)
  form_id           キー (forms.csv の ID。別名 Form_ID / ID も可)   ┐ どちらか一方が必須
  group_id          キー (06b の G01.. 。Parameter_ID × cogid の組) ┘ (両方あれば form_id を優先)
  mask_in_dataset_c 判定 true / false / 空 (大文字小文字・1/0・yes/no も可)。空 = 判定保留
  borrowing_status  任意 (自由記述。マスク判定には使わず記録する)
  note / source     任意 (mask_in_dataset_c=true なのに両方空なら警告)
  エラー: キー列が無い、form_id が forms.csv に無い、group_id が 06b 採番に無い、
          mask_in_dataset_c が真偽値として読めない、同じキーの重複行。
  警告  : 標準外の列、同一語形に group 行と form 行で異なる判定 (form 行を優先)。

group_id の展開: 06b と同じ規則で borrowing_top100.csv を (Parameter_ID, cogid) ごとに集約し、
  (min_rank, Parameter_ID, cogid) 順に G01, G02, ... を振る。group 行の判定はその組の上位100内の語形すべてに適用。

ハイブリッド基準 (マスク = 系統解析の同源セット行列で、その語形の在 (1) を欠測 (?) にする)
  1. 照合: mask_in_dataset_c=true → マスク (reason=annotation)
  2. 照合: mask_in_dataset_c=false → 統計基準に関わらずマスクしない (reason=annotation_keep)
  3. 統計: 照合判定が無い語形のうち、次をすべて満たすもの → マスク (reason=statistical)
       - borrowing_suspicion_score が全語形中の上位 --stat-top (既定 0.01 = 上位1%) 以内
       - 分節数 >= --min-segments (既定 3。第2フェーズで短語形の過大評価を確認済みのため)
       - 歴史変種 (OldJapanese / MiddleJapanese) ではない
       - 特徴 f1/f2/f4 のうち --min-strong (既定 2) 個以上がその特徴の 90 パーセンタイル以上
         (「専門家と自動判定の不一致」f5 と f3 だけで高得点になる語形を除くため)
  --mode annotation とすると 1・2 のみ (統計基準を使わない)。

出力
  data/derived/phase3/<tag>/borrowing_mask.tsv  (全語形: Form_ID, mask, reason, ...)
  results/phase3/<tag>/annotation_validation.md (検証結果。エラーがあれば終了コード 1)
  results/phase3/<tag>/mask_summary.csv / masked_forms.csv / mask_meta.json
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DERIVED, LEEJAPONIC, ROOT, sha256, write_json  # noqa: E402
from phase3_common import rel  # noqa: E402

KNOWN = ["form_id", "group_id", "mask_in_dataset_c", "borrowing_status", "note", "source"]
ALIASES = {"Form_ID": "form_id", "ID": "form_id"}
TRUE, FALSE = {"true", "1", "yes", "y", "t"}, {"false", "0", "no", "n", "f"}
HISTORICAL = {"OldJapanese", "MiddleJapanese"}
STRONG = ["f1_corr_irregularity", "f2_cross_region_similarity", "f4_cogset_other_region_share"]


def packet_groups(top100: pd.DataFrame) -> pd.DataFrame:
    """06b build_part2 と同じ採番: (Parameter_ID, cogid) を (min_rank, Parameter_ID, cogid) 順に G01.."""
    g = (top100.groupby(["Parameter_ID", "cogid"], sort=False)["rank"].min().rename("min_rank").reset_index()
         .sort_values(["min_rank", "Parameter_ID", "cogid"]).reset_index(drop=True))
    g.insert(0, "group_id", [f"G{i + 1:02d}" for i in range(len(g))])
    return top100.merge(g[["group_id", "Parameter_ID", "cogid"]], on=["Parameter_ID", "cogid"])[["group_id", "ID"]]


def validate(ann: pd.DataFrame, forms: pd.DataFrame, groups: pd.DataFrame | None
             ) -> tuple[list[str], list[str], pd.DataFrame]:
    """(エラー, 警告, 語形単位の判定表 [form_id, decision, via, borrowing_status, note]) を返す。"""
    errors, warns = [], []
    empty = pd.DataFrame(columns=["form_id", "decision", "via", "borrowing_status", "note"])
    if len(ann.columns) == 0:
        return errors, warns, empty
    ann = ann.rename(columns={k: v for k, v in ALIASES.items() if k in ann.columns and v not in ann.columns})
    if "form_id" not in ann.columns and "group_id" not in ann.columns:
        return ["キー列 form_id / group_id がどちらも無い"], warns, empty
    extra = [c for c in ann.columns if c not in KNOWN]
    if extra:
        warns.append(f"標準外の列 (無視): {extra}")
    for c in KNOWN:
        if c not in ann.columns:
            ann[c] = ""
    ann = ann.fillna("").astype(str).apply(lambda s: s.str.strip())

    def rows(mask) -> str:
        idx = (np.flatnonzero(np.asarray(mask)) + 2).tolist()  # CSV 行番号 (ヘッダ=1)
        return f"{idx[:20]}{' ...' if len(idx) > 20 else ''} ({len(idx)} 行)"

    nokey = (ann.form_id == "") & (ann.group_id == "")
    if nokey.any():
        errors.append(f"form_id と group_id が両方空: 行 {rows(nokey)}")
    m = ann.mask_in_dataset_c.str.lower()
    bad = (m != "") & ~m.isin(TRUE | FALSE)
    if bad.any():
        errors.append(f"mask_in_dataset_c が真偽値でない: 行 {rows(bad)} 値例 {ann.mask_in_dataset_c[bad].unique()[:5].tolist()}")
    ann["decision"] = np.where(m.isin(TRUE), "mask", np.where(m.isin(FALSE), "keep", ""))
    nosrc = (ann.decision == "mask") & (ann.note == "") & (ann.source == "")
    if nosrc.any():
        warns.append(f"mask_in_dataset_c=true だが note / source が空: 行 {rows(nosrc)}")

    is_form = ann.form_id != ""
    is_group = ~is_form & (ann.group_id != "")
    dup_f = is_form & ann.form_id.duplicated(keep=False)
    if dup_f.any():
        errors.append(f"form_id の重複: 行 {rows(dup_f)}")
    dup_g = is_group & ann.group_id.duplicated(keep=False)
    if dup_g.any():
        errors.append(f"group_id の重複: 行 {rows(dup_g)}")
    unk = is_form & ~ann.form_id.isin(set(forms.ID))
    if unk.any():
        errors.append(f"forms.csv にない form_id: 行 {rows(unk)} 例 {ann.form_id[unk].head(3).tolist()}")
    if is_group.any():
        if groups is None:
            errors.append("group_id 行があるが --top100 が読めない (group_id を語形に展開できない)")
        else:
            ug = is_group & ~ann.group_id.isin(set(groups.group_id))
            if ug.any():
                errors.append(f"06b の採番に無い group_id: 行 {rows(ug)} 例 {ann.group_id[ug].unique()[:5].tolist()}")
    if errors:
        return errors, warns, empty

    fr, gr = ann[is_form], ann[is_group]
    out = []
    if len(gr):
        g = gr.merge(groups, on="group_id")
        out.append(pd.DataFrame({"form_id": g.ID, "decision": g.decision, "via": "group:" + g.group_id,
                                 "borrowing_status": g.borrowing_status, "note": g.note}))
    out.append(pd.DataFrame({"form_id": fr.form_id, "decision": fr.decision, "via": "form",
                             "borrowing_status": fr.borrowing_status, "note": fr.note}))
    dec = pd.concat(out, ignore_index=True)
    conflict = dec.groupby("form_id").decision.nunique() > 1
    if conflict.any():
        warns.append(f"group 行と form 行で判定が異なる語形 (form 行を優先): {conflict[conflict].index.tolist()[:10]}")
    dec["prio"] = (dec.via == "form").astype(int)
    dec = dec.sort_values(["form_id", "prio"]).drop_duplicates("form_id", keep="last").drop(columns="prio")
    return errors, warns, dec.reset_index(drop=True)


def build_mask(feat: pd.DataFrame, dec: pd.DataFrame, args) -> pd.DataFrame:
    df = feat[["ID", "Language_ID", "Parameter_ID", "Value", "Segments", "cogid",
               "borrowing_suspicion_score", *STRONG, "candidate_layer_tag"]].copy()
    df["n_segments"] = df.Segments.map(lambda s: len(str(s).split()))
    d = dec.set_index("form_id")
    for c in ["decision", "via", "borrowing_status", "note"]:
        df[c] = df.ID.map(d[c]).fillna("") if len(d) else ""

    score = df.borrowing_suspicion_score
    cut = score.quantile(1 - args.stat_top)
    p90 = {c: df[c].quantile(0.90) for c in STRONG}
    df["n_strong_features"] = sum((df[c] >= p90[c]).fillna(False).astype(int) for c in STRONG)
    stat = ((score >= cut).fillna(False) & (df.n_segments >= args.min_segments)
            & ~df.Language_ID.isin(HISTORICAL) & (df.n_strong_features >= args.min_strong))

    ann_m, ann_k = df.decision.eq("mask"), df.decision.eq("keep")
    df["mask"] = False
    df["reason"] = ""
    df.loc[ann_m, ["mask", "reason"]] = [True, "annotation"]
    df.loc[ann_k, "reason"] = "annotation_keep"
    if args.mode == "hybrid":
        df.loc[stat & ~ann_m & ~ann_k, ["mask", "reason"]] = [True, "statistical"]
    df.attrs.update(score_cut=float(cut), p90={k: float(v) for k, v in p90.items()})
    return df


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--annotations", type=Path, default=ROOT / "results" / "phase2" / "annotated_borrowing_top100.csv")
    ap.add_argument("--column-map", default=None, help="JSON: 返却 CSV の列名 → 標準列名")
    ap.add_argument("--top100", type=Path, default=ROOT / "results" / "phase2" / "main_seed42" / "borrowing_top100.csv")
    ap.add_argument("--features", type=Path,
                    default=DERIVED / "phase2" / "main_seed42" / "borrowing_features_all.tsv")
    ap.add_argument("--mode", choices=["hybrid", "annotation"], default="hybrid")
    ap.add_argument("--stat-top", type=float, default=0.01)
    ap.add_argument("--min-segments", type=int, default=3)
    ap.add_argument("--min-strong", type=int, default=2)
    ap.add_argument("--tag", default="main_seed42")
    args = ap.parse_args()

    out_res = ROOT / "results" / "phase3" / args.tag
    out_der = DERIVED / "phase3" / args.tag
    out_res.mkdir(parents=True, exist_ok=True)
    out_der.mkdir(parents=True, exist_ok=True)

    forms = pd.read_csv(LEEJAPONIC / "forms.csv", usecols=["ID", "Language_ID", "Parameter_ID"], dtype=str)
    if args.annotations and args.annotations.exists():
        ann = pd.read_csv(args.annotations, dtype=str, keep_default_na=False)
        src_desc = f"`{rel(args.annotations)}` (sha256 {sha256(args.annotations)[:16]}…, {len(ann)} 行)"
    else:
        ann = pd.DataFrame()
        src_desc = f"なし (`{rel(args.annotations)}` が無い → 照合済みゼロとして扱う)"
    if args.column_map:
        ann = ann.rename(columns=json.loads(args.column_map))
    groups = packet_groups(pd.read_csv(args.top100, dtype={"ID": str})) if args.top100.exists() else None
    errors, warns, dec = validate(ann, forms, groups)

    lines = ["# 06c アノテーション検証", "", f"- 入力: {src_desc}", f"- 行数: {len(ann)}",
             f"- group_id 展開元: `{rel(args.top100)}`" + ("" if groups is not None else " (読めない)"),
             f"- エラー: {len(errors)} / 警告: {len(warns)}", ""]
    lines += [f"- **ERROR** {e}" for e in errors] + [f"- warning {w}" for w in warns]
    if not errors and len(dec):
        lines += ["", "語形単位の判定内訳:", ""] + [f"- {k or '(保留)'}: {v}" for k, v in dec.decision.value_counts().items()]
    (out_res / "annotation_validation.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    if errors:
        print("\n".join(lines))
        sys.exit(1)

    feat = pd.read_csv(args.features, sep="\t", dtype={"ID": str})
    df = build_mask(feat, dec, args)
    keep = ["ID", "Language_ID", "Parameter_ID", "Value", "cogid", "n_segments", "decision", "via",
            "borrowing_status", "note", "borrowing_suspicion_score", "n_strong_features",
            "candidate_layer_tag", "mask", "reason"]
    df[keep].rename(columns={"ID": "Form_ID"}).to_csv(out_der / "borrowing_mask.tsv", sep="\t", index=False)
    df.loc[df["mask"], keep].rename(columns={"ID": "Form_ID"}).sort_values(
        ["reason", "borrowing_suspicion_score"], ascending=[True, False]).to_csv(out_res / "masked_forms.csv", index=False)
    summ = (df.assign(reason=df.reason.replace("", "none"))
              .groupby(["reason", "mask"]).size().rename("n_forms").reset_index())
    summ.to_csv(out_res / "mask_summary.csv", index=False)
    masked = df[df["mask"]]
    write_json(out_res / "mask_meta.json", {
        "mode": args.mode, "stat_top": args.stat_top, "min_segments": args.min_segments,
        "min_strong": args.min_strong, "score_cut": df.attrs["score_cut"], "p90": df.attrs["p90"],
        "features": rel(args.features), "features_sha256": sha256(args.features), "annotations": src_desc,
        "n_forms": int(len(df)), "n_masked": int(len(masked)),
        "n_masked_annotation": int((df.reason == "annotation").sum()),
        "n_masked_statistical": int((df.reason == "statistical").sum()),
        "n_kept_by_annotation": int((df.reason == "annotation_keep").sum()),
        "masked_by_language_top10": masked.Language_ID.value_counts().head(10).to_dict(),
        "n_cogsets_touched": int(masked.cogid.nunique()),
    })
    print(f"masked {len(masked)} / {len(df)} forms "
          f"(annotation {int((df.reason == 'annotation').sum())}, statistical {int((df.reason == 'statistical').sum())}, "
          f"kept by annotation {int((df.reason == 'annotation_keep').sum())})")


if __name__ == "__main__":
    main()
