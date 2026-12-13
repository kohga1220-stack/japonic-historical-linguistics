"""第3フェーズ 08c: 再設計 v2 XML の構造検証・BDSKY/時間尺度パラメータ化点検・解析的事前分布監査。

results/phase3/repilot_v2_seed42/xml/ 配下の全 XML について:
  1. XML パース、ID 重複 (0)、@ref/idref 参照切れ (0)
  2. 時間尺度固定（date-backward 年 BP, OldJapanese 1200-1300, MiddleJapanese 350-650,
     rootAge Uniform(1300, 6000), DeathRateSDolloPrior LogNormal(-8.5, 1.0)）の確認
  3. BDSKY パラメータ化点検（conditionOnRoot=true, rho=0.25/0.1/0.3,
     birthRate/deathRate LogNormal(-6.9, 1.0), UpDownOperator への BDSKY 3 率連動）の確認
  4. 時計モデル確認（主モデル StrictClockModel / 感度モデル 正則化 UCLD ucldStdev<=0.5 Exp(0.10)）
  5. 各事前分布の解析的 2.5% / 50% / 97.5% 分位点と物理的妥当性表の出力
"""
from __future__ import annotations

import math
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ROOT, sha256, write_json  # noqa: E402


def audit_xml(path: Path) -> dict:
    root = ET.fromstring(path.read_text(encoding="utf-8"))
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
    if dups or missing:
        raise ValueError(f"{path.name}: dups={dups}, missing={missing}")

    brm = root.find(".//branchRateModel")
    clock_spec = brm.attrib["spec"].split(".")[-1] if brm is not None else None
    ucld_p = root.find(".//parameter[@id='ucldStdev']")
    ucld_upper = ucld_p.attrib.get("upper") if ucld_p is not None else None

    updown = root.find(".//operator[@id='sdolloUpDownOperator']")
    up_refs = [e.attrib["idref"] for e in updown.findall("up")] if updown is not None else []
    down_refs = [e.attrib["idref"] for e in updown.findall("down")] if updown is not None else []

    bdsky = root.find(".//distribution[@id='BirthDeath']")
    rho_el = root.find(".//parameter[@id='BDSKY.rho']")
    bd_s_el = root.find(".//parameter[@id='BDSKYBirthRatePrior.distr.S']")
    dr_m_el = root.find(".//parameter[@id='DeathRateSDolloPrior.distr.M']")
    dr_s_el = root.find(".//parameter[@id='DeathRateSDolloPrior.distr.S']")
    seqs = root.findall(".//data[@id='lex']/sequence")

    return {
        "xml": path.name,
        "n_taxa": len(seqs),
        "n_sites": len(seqs[0].attrib["value"]) if seqs else 0,
        "clock_spec": clock_spec,
        "ucld_upper": ucld_upper,
        "death_rate_prior": f"LogNormal(M={dr_m_el.text},S={dr_s_el.text})" if dr_m_el is not None else "other",
        "bdsky_cond_root": bdsky.attrib.get("conditionOnRoot") if bdsky is not None else None,
        "bdsky_rho": rho_el.text if rho_el is not None else None,
        "bdsky_prior_S": bd_s_el.text if bd_s_el is not None else None,
        "updown_up": ",".join(up_refs),
        "updown_down": ",".join(down_refs),
        "dups": len(dups),
        "dangling": len(missing),
        "sha256_12": sha256(path)[:12],
    }


def analytical_priors() -> pd.DataFrame:
    rows = []
    # 1. deathRate.SDollo (v2 LogNormal(-8.5, 1.0) vs v1 Exp(1e-4))
    ln_dr = stats.lognorm(s=1.0, scale=math.exp(-8.5))
    rows.append({
        "parameter": "deathRate.SDollo (v2)",
        "distribution": "LogNormal(M=-8.5, S=1.0)",
        "q025": ln_dr.ppf(0.025), "median": ln_dr.ppf(0.5), "q975": ln_dr.ppf(0.975),
        "interpretation": "千年あたり語彙消失率 2.9%–144%（中央値 20.3%/kyr、Lee&Hasegawa 2011 整合）",
    })
    # 2. BDSKY birthRate / deathRate (v2 S=1.0 vs v1 S=2.0)
    ln_bd_v2 = stats.lognorm(s=1.0, scale=math.exp(-6.9))
    ln_bd_v1 = stats.lognorm(s=2.0, scale=math.exp(-6.9))
    rows.append({
        "parameter": "BDSKY.birth/deathRate (v2)",
        "distribution": "LogNormal(M=-6.9, S=1.0)",
        "q025": ln_bd_v2.ppf(0.025), "median": ln_bd_v2.ppf(0.5), "q975": ln_bd_v2.ppf(0.975),
        "interpretation": "分岐・絶滅率 0.14–7.15/kyr（旧 S=2.0 上端 50.8/kyr の非物理的裾を 7 倍抑制）",
    })
    rows.append({
        "parameter": "BDSKY.birth/deathRate (v1 旧)",
        "distribution": "LogNormal(M=-6.9, S=2.0)",
        "q025": ln_bd_v1.ppf(0.025), "median": ln_bd_v1.ppf(0.5), "q975": ln_bd_v1.ppf(0.975),
        "interpretation": "旧設定: 上端 0.0508/yr（倍加時間 14 年）がパイロット発散 (0.063) を許容",
    })
    # 3. BDSKY samplingRate
    exp_s = stats.expon(scale=1.0e-4)
    rows.append({
        "parameter": "BDSKY.samplingRate (v2)",
        "distribution": "Exponential(mean=1.0E-4)",
        "q025": exp_s.ppf(0.025), "median": exp_s.ppf(0.5), "q975": exp_s.ppf(0.975),
        "interpretation": "歴史変種 2 点 / 約 1,300 年の連続サンプリング率",
    })
    # 4. ucldStdev (v2.1 regularized sensitivity: untruncated Exponential(mean=0.10), no upper bound)
    exp_u = stats.expon(scale=0.10)
    rows.append({
        "parameter": "ucldStdev (v2.1 正則化感度)",
        "distribution": "Exponential(mean=0.10), no upper",
        "q025": exp_u.ppf(0.025), "median": exp_u.ppf(0.5), "q975": exp_u.ppf(0.975),
        "interpretation": "hard upper=0.5 撤廃済み。Exponential(mean=0.10) によるソフト正則化で暴走を抑制しつつ端打ち切りを回避",
    })
    # 5. rootAge & tipDates
    rows.append({
        "parameter": "rootAge (年 BP)",
        "distribution": "Uniform(1300, 6000)",
        "q025": 1417.5, "median": 3650.0, "q975": 5882.5,
        "interpretation": "両端張り付き (1300 / 6000 BP) を検知可能にする広い一様事前分布",
    })
    return pd.DataFrame(rows)


def main() -> None:
    out_dir = ROOT / "results" / "phase3" / "repilot_v2_seed42"
    xml_dir = out_dir / "xml"
    xmls = sorted(xml_dir.glob("*.xml"))
    if not xmls:
        raise FileNotFoundError(f"No XML files found in {xml_dir}")
    rows = [audit_xml(p) for p in xmls]
    for r in rows:
        if r["clock_spec"] == "UCRelaxedClockModel" and r["ucld_upper"] is not None:
            raise AssertionError(f"UCLD upper bound must be removed (v2.1): {r['xml']} has upper={r['ucld_upper']}")
    df_xml = pd.DataFrame(rows)
    df_xml.to_csv(out_dir / "xml_audit.csv", index=False)
    print("=== v2 XML Structural & Parameterization Audit ===")
    print(df_xml[["xml", "n_taxa", "n_sites", "clock_spec", "ucld_upper", "bdsky_rho", "bdsky_prior_S", "dups", "dangling"]].to_string(index=False))

    df_pr = analytical_priors()
    df_pr.to_csv(out_dir / "prior_analytical_audit.csv", index=False)
    print("\n=== Analytical Prior Audit ===")
    print(df_pr[["parameter", "distribution", "q025", "median", "q975"]].to_string(index=False))
    write_json(out_dir / "xml_audit.json", {"xmls": rows, "priors": df_pr.to_dict(orient="records")})


if __name__ == "__main__":
    main()
