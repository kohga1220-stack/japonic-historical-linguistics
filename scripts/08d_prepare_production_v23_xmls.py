"""第3フェーズ 08d: 本番 v2.3 実行用 XML（主解析 4 本・事前のみ 1 本・感度 6 本 = 計 11 本）の派生生成と検証。

Duet 確定案（Drive 本番MCMC設計確定案_v2.3本文案つき_20261214.md）に基づき、
既存の検証済み XML（results/phase3/repilot_v2_seed42/xml/）から演算子・事前分布・重みを一切変更せず、
以下 11 本の実行用 XML を results/phase3/production_v2.3/xml/ に派生生成し、全本を構造・設定検証する。

  - 主解析 4 本 : stage3a_C_sdollo_strict (seed 101, 102, 103, 104), 20M, logEvery=2000
  - 事前のみ 1 本: stage3a_C_sdollo_strict (seed 201, sampleFromPrior=true), 20M, logEvery=2000
  - 感度 6 本   : stage3a_A_sdollo_strict (seed 301, 302),
                  stage3a_C_sdollo_strict_rho0.1 (seed 401, 402),
                  stage3a_C_sdollo_strict_rho0.3 (seed 501, 502), 各 20M, logEvery=2000
"""
from __future__ import annotations

import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ROOT, sha256, write_json  # noqa: E402

EXPECTED_MAIN_SHA256 = "a4ce7fc1e8500d7f412a29ecc84e9cfa69440d7d3414541b4194ea19dd38e1d9"
SRC_DIR = ROOT / "results" / "phase3" / "repilot_v2_seed42" / "xml"
OUT_DIR = ROOT / "results" / "phase3" / "production_v2.3"
OUT_XML_DIR = OUT_DIR / "xml"

RUN_SPECS = [
    # (out_filename, role, source_model, seed, chain_length, log_every, sample_from_prior, condition_note)
    ("prod_stage3a_C_sdollo_strict_seed101.xml", "main", "stage3a_C_sdollo_strict", 101, 20000000, 2000, False, "Dataset C (16-mask), StrictClock+SDollo, BDSKY rho=0.25, burnin=25%"),
    ("prod_stage3a_C_sdollo_strict_seed102.xml", "main", "stage3a_C_sdollo_strict", 102, 20000000, 2000, False, "Dataset C (16-mask), StrictClock+SDollo, BDSKY rho=0.25, burnin=25%"),
    ("prod_stage3a_C_sdollo_strict_seed103.xml", "main", "stage3a_C_sdollo_strict", 103, 20000000, 2000, False, "Dataset C (16-mask), StrictClock+SDollo, BDSKY rho=0.25, burnin=25%"),
    ("prod_stage3a_C_sdollo_strict_seed104.xml", "main", "stage3a_C_sdollo_strict", 104, 20000000, 2000, False, "Dataset C (16-mask), StrictClock+SDollo, BDSKY rho=0.25, burnin=25%"),
    ("prod_stage3a_C_sdollo_strict_prior_seed201.xml", "prior_only", "stage3a_C_sdollo_strict", 201, 20000000, 2000, True, "sampleFromPrior=true, Dataset C StrictClock+SDollo, BDSKY rho=0.25"),
    ("sens_stage3a_A_sdollo_strict_seed301.xml", "sensitivity", "stage3a_A_sdollo_strict", 301, 20000000, 2000, False, "Dataset A (unmasked expert), StrictClock+SDollo, BDSKY rho=0.25, burnin=25%"),
    ("sens_stage3a_A_sdollo_strict_seed302.xml", "sensitivity", "stage3a_A_sdollo_strict", 302, 20000000, 2000, False, "Dataset A (unmasked expert), StrictClock+SDollo, BDSKY rho=0.25, burnin=25%"),
    ("sens_stage3a_C_sdollo_strict_rho0.1_seed401.xml", "sensitivity", "stage3a_C_sdollo_strict_rho0.1", 401, 20000000, 2000, False, "Dataset C (16-mask), StrictClock+SDollo, BDSKY rho=0.10, burnin=25%"),
    ("sens_stage3a_C_sdollo_strict_rho0.1_seed402.xml", "sensitivity", "stage3a_C_sdollo_strict_rho0.1", 402, 20000000, 2000, False, "Dataset C (16-mask), StrictClock+SDollo, BDSKY rho=0.10, burnin=25%"),
    ("sens_stage3a_C_sdollo_strict_rho0.3_seed501.xml", "sensitivity", "stage3a_C_sdollo_strict_rho0.3", 501, 20000000, 2000, False, "Dataset C (16-mask), StrictClock+SDollo, BDSKY rho=0.30, burnin=25%"),
    ("sens_stage3a_C_sdollo_strict_rho0.3_seed502.xml", "sensitivity", "stage3a_C_sdollo_strict_rho0.3", 502, 20000000, 2000, False, "Dataset C (16-mask), StrictClock+SDollo, BDSKY rho=0.30, burnin=25%"),
]


def validate_xml(path: Path, expected_chain: int, expected_log: int, expected_prior: bool) -> dict:
    txt = path.read_text(encoding="utf-8")
    root = ET.fromstring(txt)
    ids, idrefs, at_refs = [], [], []
    for elem in root.iter():
        if "id" in elem.attrib:
            ids.append(elem.attrib["id"])
        if "idref" in elem.attrib:
            idrefs.append(elem.attrib["idref"])
        for k, v in elem.attrib.items():
            if k != "id" and isinstance(v, str) and v.startswith("@"):
                at_refs.append(v[1:])
    seen, dups = set(), []
    for i in ids:
        if i in seen:
            dups.append(i)
        seen.add(i)
    missing = sorted((set(idrefs) | set(at_refs)) - seen)
    assert not dups and not missing, f"{path.name}: dups={dups}, missing={missing}"

    run_el = root.find("./run")
    assert run_el is not None
    cl_attr = run_el.attrib.get("chainLength", "")
    assert str(expected_chain) in cl_attr, f"{path.name}: chainLength={cl_attr}"
    sfp = run_el.attrib.get("sampleFromPrior", "false").lower() == "true"
    assert sfp is expected_prior, f"{path.name}: sampleFromPrior={sfp} != {expected_prior}"

    tl = root.find(".//logger[@id='tracelog']")
    assert tl is not None and str(expected_log) in tl.attrib.get("logEvery", ""), f"{path.name}: logEvery={tl.attrib.get('logEvery')}"
    rho_el = root.find(".//parameter[@id='BDSKY.rho']")
    seqs = root.findall(".//data[@id='lex']/sequence")
    return {
        "n_taxa": len(seqs),
        "n_sites": len(seqs[0].attrib["value"]) if seqs else 0,
        "bdsky_rho": rho_el.text if rho_el is not None else None,
        "sample_from_prior": sfp,
        "chainLength_attr": cl_attr,
        "logEvery_attr": tl.attrib.get("logEvery"),
        "dups": len(dups),
        "dangling": len(missing),
        "well_formed": True,
    }


def main() -> None:
    OUT_XML_DIR.mkdir(parents=True, exist_ok=True)
    main_src = SRC_DIR / "stage3a_C_sdollo_strict.xml"
    actual_main_sha = sha256(main_src)
    assert actual_main_sha == EXPECTED_MAIN_SHA256, (
        f"Source main XML sha256 mismatch! expected={EXPECTED_MAIN_SHA256}, actual={actual_main_sha}"
    )

    rows = []
    for fname, role, src_model, seed, cl, le, sfp, note in RUN_SPECS:
        src_path = SRC_DIR / f"{src_model}.xml"
        src_sha = sha256(src_path)
        txt = src_path.read_text(encoding="utf-8")

        # 演算子・事前分布・重み・データは無改変。logEvery 既定値 (5000 -> 2000)、prior-only の sampleFromPrior、
        # および実行メタコメントのみ派生設定する。
        txt_new, n_le = re.subn(r'logEvery="\$\(logEvery=\d+\)"', f'logEvery="$(logEvery={le})"', txt, count=1)
        assert n_le == 1, f"logEvery replacement failed for {fname}"
        if sfp:
            txt_new, n_sfp = re.subn(
                r'<run id="mcmc" spec="MCMC"',
                '<run id="mcmc" spec="MCMC" sampleFromPrior="true"',
                txt_new,
                count=1,
            )
            assert n_sfp == 1, f"sampleFromPrior injection failed for {fname}"

        header_comment = (
            f"<!-- production v2.3 run: role={role}, seed={seed}, chainLength={cl}, logEvery={le}, "
            f"sampleFromPrior={str(sfp).lower()}, source={src_model}.xml (sha256={src_sha}) -->\n"
        )
        txt_new = txt_new.replace(
            '<?xml version="1.0" encoding="UTF-8" standalone="no"?>\n',
            '<?xml version="1.0" encoding="UTF-8" standalone="no"?>\n' + header_comment,
            1,
        )

        out_path = OUT_XML_DIR / fname
        out_path.write_text(txt_new, encoding="utf-8")
        v = validate_xml(out_path, cl, le, sfp)
        rows.append({
            "xml": fname,
            "role": role,
            "source_model": src_model,
            "seed": seed,
            "chain_length": cl,
            "log_every": le,
            "burnin_fraction": 0.25,
            "sample_from_prior": sfp,
            "bdsky_rho": v["bdsky_rho"],
            "n_taxa": v["n_taxa"],
            "n_sites": v["n_sites"],
            "well_formed": v["well_formed"],
            "dups": v["dups"],
            "dangling": v["dangling"],
            "source_sha256": src_sha,
            "xml_sha256": sha256(out_path),
            "condition": note,
        })

    df = pd.DataFrame(rows)
    df.to_csv(OUT_DIR / "production_xml_manifest.csv", index=False)
    write_json(OUT_DIR / "production_xml_manifest.json", {"main_source_sha256_verified": actual_main_sha, "runs": rows})
    print(f"Verified source main XML sha256: {actual_main_sha}")
    print(df[["xml", "role", "seed", "chain_length", "log_every", "sample_from_prior", "bdsky_rho", "well_formed", "dups", "dangling"]].to_string(index=False))


if __name__ == "__main__":
    main()
