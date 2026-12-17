"""S2 順序 3: M1 × Dataset C (main / K1a_MJwide / K1b_OJwide) XML 生成・検証スクリプト。

Duet の mk_m1.py / mk.py（S2 仕様 v1）と同一の変換を
v2.3 基準 XML (stage3a_C_sdollo_strict.xml, sha256 a4ce7fc1...) に適用し、
FLC StrictCladeModel（古典語 2 末端枝の共通速度倍率 classicalRate ~ LogNormal(0, 1)）の
3 条件 XML と manifest JSON を生成する。
"""
from __future__ import annotations

import hashlib
import json
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BASE_XML = ROOT / "results" / "phase3" / "repilot_v2_seed42" / "xml" / "stage3a_C_sdollo_strict.xml"
EXPECTED_BASE_SHA256 = "a4ce7fc1e8500d7f412a29ecc84e9cfa69440d7d3414541b4194ea19dd38e1d9"
OUT_DIR = ROOT / "results" / "discovery_s2" / "m1_c" / "xml"


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def sub_once(text: str, old: str, new: str) -> str:
    cnt = text.count(old)
    if cnt != 1:
        raise ValueError(f"Expected 1 occurrence of {old!r}, found {cnt}")
    return text.replace(old, new, 1)


def build_m1_xml(base_text: str, prefix: str) -> str:
    b = base_text
    old_start = b.index('            <branchRateModel id="StrictClock"')
    old_end = b.index("</branchRateModel>", old_start) + len("</branchRateModel>")
    flc = """            <branchRateModel id="StrictClock" spec="mf.beast.evolution.branchratemodel.FlexibleLocalClockModel" tree="@Tree">
                <rootClockModel id="rootClock" spec="mf.beast.evolution.branchratemodel.StrictLineageClockModel">
                    <parameter id="clockRate.strict" spec="parameter.RealParameter" estimate="false" lower="0.0" name="clock.rate">1.0</parameter>
                </rootClockModel>
                <cladeClockModel id="clade.OJ" spec="mf.beast.evolution.branchratemodel.StrictCladeModel" includeStem="true" clock.rate="@classicalRate">
                    <taxonset id="ts.OJ" spec="TaxonSet"><taxon idref="OldJapanese"/></taxonset>
                </cladeClockModel>
                <cladeClockModel id="clade.MJ" spec="mf.beast.evolution.branchratemodel.StrictCladeModel" includeStem="true" clock.rate="@classicalRate">
                    <taxonset id="ts.MJ" spec="TaxonSet"><taxon idref="MiddleJapanese"/></taxonset>
                </cladeClockModel>
            </branchRateModel>"""
    b = b[:old_start] + flc + b[old_end:]

    b = sub_once(
        b,
        '<parameter id="deathRate.SDollo"',
        '<parameter id="classicalRate" spec="parameter.RealParameter" lower="0.0" name="stateNode">1.0</parameter>\n        <parameter id="deathRate.SDollo"',
    )
    b = sub_once(
        b,
        '            <prior id="DeathRateSDolloPrior"',
        '            <prior id="ClassicalRatePrior" name="distribution" x="@classicalRate"><LogNormal name="distr" meanInRealSpace="false" M="0.0" S="1.0"/></prior>\n            <prior id="DeathRateSDolloPrior"',
    )
    b = sub_once(
        b,
        '    <operator id="tipDatesRW.OldJapanese"',
        '    <operator id="classicalRateScaler" spec="ScaleOperator" parameter="@classicalRate" scaleFactor="0.75" weight="3.0"/>\n    <operator id="tipDatesRW.OldJapanese"',
    )
    b = sub_once(
        b,
        '        <log idref="deathRate.SDollo"/>',
        '        <log idref="deathRate.SDollo"/>\n        <log idref="classicalRate"/>',
    )
    b = sub_once(
        b,
        '<log id="rate" spec="beast.base.evolution.RateStatistic" branchratemodel="@StrictClock" tree="@Tree"/>',
        "",
    )
    # S2 仕様 v1: 10M steps, logEvery=2000 (fileName は $(filebase).log / $(filebase).trees を維持)
    b = sub_once(b, 'chainLength="$(chainLength=20000000)"', 'chainLength="$(chainLength=10000000)"')
    b = sub_once(b, 'logEvery="$(logEvery=5000)"', 'logEvery="$(logEvery=2000)"')
    return b


def main() -> None:
    actual_sha = sha256_file(BASE_XML)
    if actual_sha != EXPECTED_BASE_SHA256:
        raise RuntimeError(f"Base XML sha256 mismatch: {actual_sha} != {EXPECTED_BASE_SHA256}")

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    base_text = BASE_XML.read_text(encoding="utf-8")

    specs = {
        "M1_C_main": {
            "seeds": [701, 702],
            "owner": "Antigravity (Mac mini)",
            "xml_text": build_m1_xml(base_text, "M1_C_main"),
            "oj_prior_bp": [1200, 1300],
            "mj_prior_bp": [350, 650],
        },
        "M1_C_K1a_MJwide": {
            "seeds": [703, 704],
            "owner": "Antigravity (Mac mini)",
            "xml_text": sub_once(
                build_m1_xml(base_text, "M1_C_K1a_MJwide"),
                'id="tipDate.MiddleJapanese.distr" name="distr" lower="350" upper="650"',
                'id="tipDate.MiddleJapanese.distr" name="distr" lower="0" upper="1300"',
            ),
            "oj_prior_bp": [1200, 1300],
            "mj_prior_bp": [0, 1300],
        },
        "M1_C_K1b_OJwide": {
            "seeds": [705, 706],
            "owner": "Duet (handoff package prepared)",
            "xml_text": sub_once(
                build_m1_xml(base_text, "M1_C_K1b_OJwide"),
                'id="tipDate.OldJapanese.distr" name="distr" lower="1200" upper="1300"',
                'id="tipDate.OldJapanese.distr" name="distr" lower="650" upper="3000"',
            ),
            "oj_prior_bp": [650, 3000],
            "mj_prior_bp": [350, 650],
        },
    }

    manifest = {
        "base_xml": str(BASE_XML.relative_to(ROOT)),
        "base_xml_sha256": actual_sha,
        "chain_length": 10000000,
        "log_every": 2000,
        "burnin_fraction": 0.25,
        "conditions": {},
    }

    for name, info in specs.items():
        out_path = OUT_DIR / f"{name}.xml"
        out_path.write_text(info["xml_text"], encoding="utf-8")
        # Well-formedness check
        ET.fromstring(info["xml_text"])
        manifest["conditions"][name] = {
            "xml": str(out_path.relative_to(ROOT)),
            "sha256": sha256_file(out_path),
            "seeds": info["seeds"],
            "owner": info["owner"],
            "oj_prior_bp": info["oj_prior_bp"],
            "mj_prior_bp": info["mj_prior_bp"],
        }

    manifest_path = OUT_DIR / "m1_c_xml_manifest.json"
    manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(manifest, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
