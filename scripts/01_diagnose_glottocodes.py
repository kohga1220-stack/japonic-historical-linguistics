"""第1フェーズ 01: Glottocode 不整合の診断と Grambank への階層マッピング。

原データは変更しない。修正は data/glottocode_corrections.csv (外部マッピング表) で管理する。

処理
1. leejaponic languages.csv の Glottocode を診断
   - 欠損 / 重複 / Family が Japonic でない / 修正表に記載あり
2. 修正表を適用した Glottocode について Glottolog の分類 (祖先列) を取得
   (glottolog.org の languoid JSON。data/derived/glottolog_cache/ にキャッシュ)
3. Grambank の日琉語族変種へ階層マッピング (完全一致だけに絞らない)
   優先順位: exact (同一コード) > descendant (Grambank 変種が子孫に1つだけ)
             > descendant_multi (子孫に複数) > ancestor (最も近い祖先)
             > relative (最低共通祖先が最も深い Grambank 変種。LCA の深さ >= 3、
                         つまり語族直下の大分岐 [japa1256/ryuk1243] より下で共有するもの)
             > none
   系統の判定はすべて現行 Glottolog (API) の分類で行う

出力
    results/phase1/glottocode_diagnosis.csv
    results/phase1/grambank_mapping.csv
    results/phase1/glottocode_summary.md

使い方: python scripts/01_diagnose_glottocodes.py [--offline]
"""
from __future__ import annotations

import argparse
import json
import time
import urllib.request

import pandas as pd

from common import CORRECTIONS, DERIVED, GRAMBANK, LEEJAPONIC, RESULTS

CACHE = DERIVED / "glottolog_cache"
API = "https://glottolog.org/resource/languoid/id/{}.json"
MIN_LCA_DEPTH = 3  # japo1237(1) / japa1256|ryuk1243(2) より深い共有祖先のみ近縁とみなす


def g_lineage_fallback(gbj, code):
    return gbj.set_index("Glottocode").loc[code, "lineage"].split("/")


def glottolog(code: str, offline: bool) -> dict | None:
    CACHE.mkdir(parents=True, exist_ok=True)
    f = CACHE / f"{code}.json"
    if f.exists():
        return json.loads(f.read_text(encoding="utf-8"))
    if offline:
        return None
    with urllib.request.urlopen(API.format(code)) as r:
        body = r.read()
    f.write_bytes(body)
    time.sleep(0.3)  # サーバ負荷への配慮
    return json.loads(body)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--offline", action="store_true", help="キャッシュのみ使用")
    args = ap.parse_args()
    RESULTS.mkdir(parents=True, exist_ok=True)

    langs = pd.read_csv(LEEJAPONIC / "languages.csv", dtype=str, keep_default_na=False)
    corr = pd.read_csv(CORRECTIONS, dtype=str, keep_default_na=False).set_index("Language_ID")
    gb = pd.read_csv(GRAMBANK / "languages.csv", dtype=str, keep_default_na=False)
    gbj = gb[gb.Family_level_ID == "japo1237"].copy()
    gb_codes = set(gbj.Glottocode)
    gb_name = dict(zip(gbj.Glottocode, gbj.Name))
    # Grambank 変種の系統も現行 Glottolog で取得 (Grambank 同梱の lineage は版が古い場合がある)
    gb_lineage = {}
    for g in sorted(gb_codes):
        gi = glottolog(g, args.offline)
        gb_lineage[g] = [a["id"] for a in gi.get("classification", [])] if gi else g_lineage_fallback(gbj, g)

    dup = langs[langs.Glottocode != ""].Glottocode.duplicated(keep=False)
    rows, maps = [], []
    for i, r in langs.iterrows():
        issues = []
        if r.Glottocode == "":
            issues.append("missing_glottocode")
        elif dup.loc[i]:
            issues.append("duplicate_glottocode")
        if r.Family not in ("", "Japonic"):
            issues.append(f"family={r.Family}")
        c = corr.loc[r.ID] if r.ID in corr.index else None
        if c is not None and c.original_glottocode != r.Glottocode:
            raise ValueError(f"修正表の original_glottocode が原データと不一致: {r.ID}")
        code = c.corrected_glottocode if c is not None else r.Glottocode
        level = c.mapping_level if c is not None else ("exact" if code else "none")
        rows.append({"Language_ID": r.ID, "Name": r.Name, "original_glottocode": r.Glottocode,
                     "original_family": r.Family, "issues": ";".join(issues),
                     "correction_status": c.status if c is not None else "",
                     "used_glottocode": code, "code_level": level})

        # 階層マッピング
        m = {"Language_ID": r.ID, "used_glottocode": code, "match_type": "none",
             "grambank_glottocode": "", "grambank_name": "", "n_candidates": 0, "note": ""}
        if code:
            info = glottolog(code, args.offline)
            if info is None:
                m["note"] = "glottolog info unavailable (offline cache miss)"
            else:
                ancestors = [a["id"] for a in info.get("classification", [])]
                desc = sorted(g for g, lin in gb_lineage.items() if code in lin)
                if code in gb_codes:
                    m.update(match_type="exact", grambank_glottocode=code)
                elif len(desc) == 1:
                    m.update(match_type="descendant", grambank_glottocode=desc[0])
                elif len(desc) > 1:
                    m.update(match_type="descendant_multi", grambank_glottocode=";".join(desc))
                else:
                    anc = [a for a in reversed(ancestors) if a in gb_codes]
                    if anc:
                        m.update(match_type="ancestor", grambank_glottocode=anc[0])
                    else:
                        path = ancestors + [code]
                        best, depth = [], 0
                        for g, lin in gb_lineage.items():
                            d = 0
                            for x, y in zip(path, lin + [g]):
                                if x != y:
                                    break
                                d += 1
                            if d > depth:
                                best, depth = [g], d
                            elif d == depth and d > 0:
                                best.append(g)
                        if depth >= MIN_LCA_DEPTH:
                            m.update(match_type="relative" if len(best) == 1 else "relative_multi",
                                     grambank_glottocode=";".join(sorted(best)),
                                     lca=path[depth - 1], lca_depth=depth)
                m["n_candidates"] = len([x for x in m["grambank_glottocode"].split(";") if x])
                m["grambank_name"] = ";".join(gb_name.get(x, "") for x in m["grambank_glottocode"].split(";") if x)
                m["glottolog_name"] = info.get("name", "")
                m["glottolog_level"] = info.get("level", "")
                m["glottolog_lineage"] = "/".join(ancestors)
        if level == "parent":
            m["note"] = (m["note"] + " code is parent-level (see corrections)").strip()
        maps.append(m)

    diag = pd.DataFrame(rows)
    mp = pd.DataFrame(maps)
    diag.to_csv(RESULTS / "glottocode_diagnosis.csv", index=False)
    mp.to_csv(RESULTS / "grambank_mapping.csv", index=False)

    n_exact_orig = int(langs.Glottocode.isin(gb_codes).sum())
    counts = mp.match_type.value_counts().reindex(
        ["exact", "descendant", "descendant_multi", "ancestor", "relative", "relative_multi", "none"], fill_value=0)
    used = mp[mp.match_type != "none"].grambank_glottocode.str.split(";").explode().value_counts()
    md = ["# Glottocode 診断と Grambank 階層マッピング", "",
          f"- leejaponic 変種: {len(langs)} / Grambank 日琉語族変種: {len(gbj)}",
          f"- 原データの Glottocode が Grambank と完全一致: {n_exact_orig} 変種", "",
          "## 不整合", "", diag[diag.issues.ne("") | diag.correction_status.ne("")][
              ["Language_ID", "original_glottocode", "original_family", "issues",
               "correction_status", "used_glottocode"]].to_markdown(index=False), "",
          "## マッピング種別 (修正表適用後)", "", counts.to_frame("n_varieties").to_markdown(), "",
          "## Grambank 変種ごとの対応 leejaponic 変種数", "", used.to_frame("n_varieties").to_markdown(), "",
          "注: ancestor 対応 (例: 本土方言 → nucl1643 Japanese) は粒度が粗く、",
          "Grambank の値は対応する全 leejaponic 変種で同一になる。文法特徴の変種間差は検出できない。",
          "relative 対応は姉妹・いとこ関係の代理であり、同一変種のデータではない。", "",
          "## 対応なし・近縁対応の内訳", "",
          mp[mp.match_type.isin(["none", "relative", "relative_multi"])].reindex(
              columns=["Language_ID", "used_glottocode", "match_type", "grambank_glottocode",
                       "lca", "lca_depth"]).to_markdown(index=False), ""]
    (RESULTS / "glottocode_summary.md").write_text("\n".join(md), encoding="utf-8")
    print("\n".join(md))


if __name__ == "__main__":
    main()
