"""第3フェーズ 08: BEAST2 v2.7 用 XML の生成 (Stage 3A 語彙単独 Dataset A/B/C、Stage 3B = Dataset C + Grambank)。

データセット (暫定定義。変更は DATASETS を書き換える)
  A : 専門家同源判定 (leejaponic cognates.csv) の全語形
  B : 自動同源判定 (第1フェーズ 02 の --auto-tsv / --auto-col、既定 lexstat@0.65 runs=10000)
  C : A から 06c の借用マスク (mask=True) の語形を欠測化したもの
  3B: C を Grambank 日琉語族変種に対応するタクソン (data/phase3_grambank_tip_map.csv の stage3b=yes、9 変種) に絞り、
      Grambank 二値特徴の分割を加えた結合解析 (樹と時計は共有)。沖永良部 (okin1246) は leejaponic に対応変種が無く
      語彙が全欠測となるため除外 (確定仕様。rogue taxon 化の防止)。代表変種 Japanese→Tokyo、Yaeyama→Ishigaki

モデル
  sdollo : Stochastic Dollo (主解析)。Babel パッケージの ALSTreeLikelihood + AnyTipObservationProcess
           (integrateGainRate=true) + BEAST.base の MutationDeathModel。Babel 同梱の SDollo テンプレート /
           examples/testSDollo.xml の構造に合わせた
  ctmc   : 二値 CTMC (感度解析)。GeneralSubstitutionModel (rates 固定・頻度推定) + Gamma 4 カテゴリ、
           全欠如列の ascertainment 補正 (先頭に全 0 列を足し ascertained=true excludefrom=0 excludeto=1)
  共通   : UCLD (UCRelaxedClockModel, rateCategories 方式)、Birth-death
           (tip date あり = BDSKY BirthDeathSkylineModel 1区間 / なし = BirthDeathGernhard08Model。
            Gernhard08 は年代付き tip を扱えないと BEAST 自身が警告するため)、
           BDSKY の現代変種抽出率 rho は固定 (既定 0.25、確定仕様)。--rho-sensitivity の値で Dataset C の
            感度比較用 XML (<name>_rho<値>.xml) を追加生成 (既定 0.1 0.3)、
           歴史変種の tip date (data/phase3_tip_dates.csv の幅で一様事前分布 + TipDatesRandomWalker。
            確定値 OldJapanese 1200–1300 BP、MiddleJapanese 350–650 BP)、
           ルート年代 = 一様分布 [--root-lower, --root-upper] 年 BP (既定 1300–6000、広い事前分布)
  MCMC   : chainLength="$(chainLength=20000000)"、logEvery="$(logEvery=10000)"。
           smoke では beast -D chainLength=...,logEvery=... で上書きする (XML 本体は本番と同一)

出力
  results/phase3/<tag>/xml/<stage>_<dataset>_<model>.xml
  data/derived/phase3/<tag>/matrix_<dataset>.tsv  (07 Neighbor-Net の入力にも使う)
  results/phase3/<tag>/xml_summary.csv / xml_meta.json
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path
from xml.sax.saxutils import escape

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DERIVED, GRAMBANK, ROOT, load_leejaponic, sha256, versions, write_json  # noqa: E402
from phase3_common import GRAMBANK_TIP_MAP, TIP_DATES, presence_matrix, rel, write_matrix  # noqa: E402

NAMESPACE = ("beast.pkgmgmt:beast.base.core:beast.base.inference:beast.base.evolution.alignment:"
             "beast.base.evolution.tree.coalescent:beast.base.inference.util:beast.evolution.nuc:"
             "beast.base.evolution.operator:beast.base.inference.operator:beast.base.evolution.sitemodel:"
             "beast.base.evolution.substitutionmodel:beast.base.evolution.likelihood")


# ---------------------------------------------------------------- データ
def grambank_matrix(tip_map: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """Grambank 変種 (tip_map の行) × 二値特徴。多値特徴 (コード数 > 2) は除外、'?' は欠測、全欠測特徴は除外。"""
    v = pd.read_csv(GRAMBANK / "values.csv", dtype=str, keep_default_na=False,
                    usecols=["Language_ID", "Parameter_ID", "Value"])
    codes = pd.read_csv(GRAMBANK / "codes.csv", dtype=str, keep_default_na=False)
    n_codes = codes.groupby("Parameter_ID").size()
    binary = set(n_codes[n_codes == 2].index)
    gl = tip_map.grambank_glottocode.tolist()
    s = v[v.Language_ID.isin(gl) & v.Parameter_ID.isin(binary)]
    W = s.pivot(index="Language_ID", columns="Parameter_ID", values="Value").reindex(gl)
    W = W.fillna("?").replace({"": "?"})
    W = W.loc[:, (W != "?").any(axis=0)]
    W = W[sorted(W.columns)]
    if (tip_map.Language_ID == "").any():
        raise ValueError("Stage 3B に leejaponic 対応の無い Grambank 変種が残っている: "
                         + ", ".join(tip_map.grambank_glottocode[tip_map.Language_ID == ""]))
    taxon = dict(zip(tip_map.grambank_glottocode, tip_map.Language_ID))
    W.index = [taxon[g] for g in W.index]
    info = {"n_features": int(W.shape[1]), "n_multistate_excluded": int((n_codes > 2).sum()),
            "n_missing_cells": int((W == "?").sum().sum()),
            "n_variable_features": int(((W == "0").any() & (W == "1").any()).sum())}
    return W, info


# ---------------------------------------------------------------- XML 部品
def seq_block(aid: str, M: pd.DataFrame, datatype: str, extra: str = "", prefix: str = "") -> str:
    rows = [f'        <sequence id="seq_{aid}_{t}" taxon="{t}" totalcount="2" value="{prefix}{"".join(M.loc[t])}"/>'
            for t in M.index]
    return (f'    <data id="{aid}" spec="Alignment" dataType="{datatype}" name="alignment"{extra}>\n'
            + "\n".join(rows) + "\n    </data>\n")


def dist(kind: str, did: str, **p) -> str:
    if kind == "Uniform":
        return f'<Uniform id="{did}" name="distr" lower="{p["lower"]}" upper="{p["upper"]}"/>'
    if kind == "Exponential":
        return (f'<Exponential id="{did}" name="distr"><parameter id="{did}.mean" spec="parameter.RealParameter" '
                f'estimate="false" name="mean">{p["mean"]}</parameter></Exponential>')
    if kind == "Gamma":
        return (f'<Gamma id="{did}" name="distr"><parameter id="{did}.alpha" spec="parameter.RealParameter" '
                f'estimate="false" name="alpha">{p["alpha"]}</parameter><parameter id="{did}.beta" '
                f'spec="parameter.RealParameter" estimate="false" name="beta">{p["beta"]}</parameter></Gamma>')
    if kind == "LogNormal":
        return (f'<LogNormal id="{did}" name="distr" meanInRealSpace="{str(p.get("real", False)).lower()}">'
                f'<parameter id="{did}.M" spec="parameter.RealParameter" estimate="false" name="M">{p["M"]}</parameter>'
                f'<parameter id="{did}.S" spec="parameter.RealParameter" estimate="false" name="S">{p["S"]}</parameter></LogNormal>')
    raise ValueError(kind)


def lexical_likelihood(model: str, aid: str) -> tuple[str, list[str], list[str], list[str], list[str]]:
    """(likelihood XML, state 要素, prior 要素, operator 要素, log 要素) を返す。"""
    if model == "sdollo":
        lk = f"""        <distribution id="treeLikelihood.{aid}" spec="babel.evolution.likelihood.ALSTreeLikelihood" tree="@Tree" useAmbiguities="true" branchRateModel="@RelaxedClock">
            <observationprocess id="AnyTipObservationProcess.{aid}" spec="babel.evolution.likelihood.AnyTipObservationProcess" integrateGainRate="true" mu="@deathRate.SDollo" tree="@Tree">
                <data id="orgdata.{aid}" spec="FilteredAlignment" data="@{aid}" filter="-">
                    <userDataType id="MutationDeathType.{aid}" spec="babel.evolution.datatype.MutationDeathType" extantCode="1"/>
                </data>
                <siteModel id="SiteModel.{aid}" spec="SiteModel" gammaCategoryCount="1">
                    <parameter id="mutationRate.{aid}" spec="parameter.RealParameter" estimate="false" name="mutationRate">1.0</parameter>
                    <parameter id="gammaShape.{aid}" spec="parameter.RealParameter" estimate="false" name="shape">1.0</parameter>
                    <parameter id="proportionInvariant.{aid}" spec="parameter.RealParameter" estimate="false" lower="0.0" name="proportionInvariant" upper="1.0">0.0</parameter>
                    <substModel id="SDollo" spec="MutationDeathModel" deathprob="@deathRate.SDollo">
                        <frequencies id="freqs.{aid}" spec="Frequencies">
                            <parameter id="freqParam.{aid}" spec="parameter.RealParameter" dimension="2" estimate="false" name="frequencies">1.0 0.0</parameter>
                        </frequencies>
                    </substModel>
                </siteModel>
            </observationprocess>
            <data idref="orgdata.{aid}"/>
            <siteModel idref="SiteModel.{aid}"/>
        </distribution>
"""
        state = ['        <parameter id="deathRate.SDollo" spec="parameter.RealParameter" lower="0.0" name="stateNode">1.0E-4</parameter>']
        prior = [f'            <prior id="DeathRateSDolloPrior" name="distribution" x="@deathRate.SDollo">{dist("Exponential", "DeathRateSDolloPrior.distr", mean="1.0E-4")}</prior>']
        ops = ['    <operator id="deathRateSDolloScaler" spec="ScaleOperator" parameter="@deathRate.SDollo" scaleFactor="0.5" weight="3.0"/>']
        logs = ['        <log idref="deathRate.SDollo"/>']
        return lk, state, prior, ops, logs
    lk = f"""        <distribution id="treeLikelihood.{aid}" spec="TreeLikelihood" tree="@Tree" data="@{aid}" useAmbiguities="false" branchRateModel="@RelaxedClock">
            <siteModel id="SiteModel.{aid}" spec="SiteModel" gammaCategoryCount="4" shape="@gammaShape.{aid}">
                <parameter id="mutationRate.{aid}" spec="parameter.RealParameter" estimate="false" name="mutationRate">1.0</parameter>
                <parameter id="proportionInvariant.{aid}" spec="parameter.RealParameter" estimate="false" lower="0.0" name="proportionInvariant" upper="1.0">0.0</parameter>
                <substModel id="BinaryCTMC.{aid}" spec="GeneralSubstitutionModel">
                    <parameter id="rates.{aid}" spec="parameter.RealParameter" dimension="2" estimate="false" lower="0.0" name="rates">1.0 1.0</parameter>
                    <frequencies id="freqs.{aid}" spec="Frequencies" frequencies="@freqParam.{aid}"/>
                </substModel>
            </siteModel>
        </distribution>
"""
    state = [f'        <parameter id="gammaShape.{aid}" spec="parameter.RealParameter" lower="0.0" name="stateNode">1.0</parameter>',
             f'        <parameter id="freqParam.{aid}" spec="parameter.RealParameter" dimension="2" lower="0.0" upper="1.0" name="stateNode">0.5 0.5</parameter>']
    prior = [f'            <prior id="GammaShapePrior.{aid}" name="distribution" x="@gammaShape.{aid}">{dist("Exponential", f"GammaShapePrior.{aid}.distr", mean="1.0")}</prior>']
    ops = [f'    <operator id="gammaShapeScaler.{aid}" spec="ScaleOperator" parameter="@gammaShape.{aid}" scaleFactor="0.5" weight="0.5"/>',
           f'    <operator id="FrequenciesExchanger.{aid}" spec="DeltaExchangeOperator" delta="0.01" weight="0.5"><parameter idref="freqParam.{aid}"/></operator>']
    logs = [f'        <log idref="gammaShape.{aid}"/>', f'        <log idref="freqParam.{aid}"/>']
    return lk, state, prior, ops, logs


def grambank_likelihood(aid: str) -> tuple[str, list[str], list[str], list[str], list[str]]:
    lk = f"""        <distribution id="treeLikelihood.{aid}" spec="TreeLikelihood" tree="@Tree" data="@{aid}" useAmbiguities="false" branchRateModel="@RelaxedClock">
            <siteModel id="SiteModel.{aid}" spec="SiteModel" gammaCategoryCount="1" mutationRate="@mutationRate.{aid}">
                <parameter id="gammaShape.{aid}" spec="parameter.RealParameter" estimate="false" name="shape">1.0</parameter>
                <parameter id="proportionInvariant.{aid}" spec="parameter.RealParameter" estimate="false" lower="0.0" name="proportionInvariant" upper="1.0">0.0</parameter>
                <substModel id="BinaryCTMC.{aid}" spec="GeneralSubstitutionModel">
                    <parameter id="rates.{aid}" spec="parameter.RealParameter" dimension="2" estimate="false" lower="0.0" name="rates">1.0 1.0</parameter>
                    <frequencies id="freqs.{aid}" spec="Frequencies" frequencies="@freqParam.{aid}"/>
                </substModel>
            </siteModel>
        </distribution>
"""
    state = [f'        <parameter id="mutationRate.{aid}" spec="parameter.RealParameter" lower="0.0" name="stateNode">1.0</parameter>',
             f'        <parameter id="freqParam.{aid}" spec="parameter.RealParameter" dimension="2" lower="0.0" upper="1.0" name="stateNode">0.5 0.5</parameter>']
    # Grambank 分割の相対速度 (時計 = 語彙分割の単位に対する倍率)。OneOnX は Babel SDollo テンプレートの MutationRatePrior と同じ形
    prior = [f'            <prior id="MutationRatePrior.{aid}" name="distribution" x="@mutationRate.{aid}"><distr id="MutationRatePrior.{aid}.distr" spec="beast.base.inference.distribution.OneOnX"/></prior>']
    ops = [f'    <operator id="mutationRateScaler.{aid}" spec="ScaleOperator" parameter="@mutationRate.{aid}" scaleFactor="0.5" weight="1.0"/>',
           f'    <operator id="FrequenciesExchanger.{aid}" spec="DeltaExchangeOperator" delta="0.01" weight="0.5"><parameter idref="freqParam.{aid}"/></operator>']
    logs = [f'        <log idref="mutationRate.{aid}"/>', f'        <log idref="freqParam.{aid}"/>']
    return lk, state, prior, ops, logs


def tree_prior_xml(kind: str, rho: float) -> tuple[str, list[str], list[str], list[str], list[str]]:
    """(distribution XML, state, prior, operators, logs)。
    gernhard08: BEAST.base の BirthDeathGernhard08Model (年代付き tip は扱えない → tip date なしの解析専用)
    bdsky     : BDSKY パッケージの BirthDeathSkylineModel (1区間、birth/death/sampling 率、現在時点 rho 固定、
                conditionOnRoot=true で origin なし)。歴史変種を連続サンプリング (psi) として扱う"""
    if kind == "gernhard08":
        d = f'''            <distribution id="BirthDeath" spec="beast.base.evolution.speciation.BirthDeathGernhard08Model" birthDiffRate="@BDBirthRate" relativeDeathRate="@BDDeathRate" tree="@Tree" type="unscaled">
                <parameter id="BDsampleProb" spec="parameter.RealParameter" estimate="false" lower="0.0" upper="1.0" name="sampleProbability">1.0</parameter>
            </distribution>
            <prior id="BirthRatePrior" name="distribution" x="@BDBirthRate">{dist("Uniform", "BirthRatePrior.distr", lower="0.0", upper="1000.0")}</prior>
            <prior id="DeathRatePrior" name="distribution" x="@BDDeathRate">{dist("Uniform", "DeathRatePrior.distr", lower="0.0", upper="1.0")}</prior>'''
        st = ['        <parameter id="BDBirthRate" spec="parameter.RealParameter" lower="0.0" upper="10000.0" name="stateNode">0.001</parameter>',
              '        <parameter id="BDDeathRate" spec="parameter.RealParameter" lower="0.0" upper="1.0" name="stateNode">0.5</parameter>']
        ops = ['    <operator id="BDBirthRateScaler" spec="ScaleOperator" parameter="@BDBirthRate" scaleFactor="0.75" weight="3.0"/>',
               '    <operator id="BDDeathRateScaler" spec="ScaleOperator" parameter="@BDDeathRate" scaleFactor="0.75" weight="3.0"/>']
        logs = ['        <log idref="BDBirthRate"/>', '        <log idref="BDDeathRate"/>']
        return d, st, [], ops, logs
    d = f'''            <distribution id="BirthDeath" spec="bdsky.evolution.speciation.BirthDeathSkylineModel" tree="@Tree" conditionOnRoot="true" birthRate="@BDSKY.birthRate" deathRate="@BDSKY.deathRate" samplingRate="@BDSKY.samplingRate">
                <parameter id="BDSKY.rho" spec="parameter.RealParameter" estimate="false" lower="0.0" upper="1.0" name="rho">{rho}</parameter>
            </distribution>
            <prior id="BDSKYBirthRatePrior" name="distribution" x="@BDSKY.birthRate">{dist("LogNormal", "BDSKYBirthRatePrior.distr", M="-6.9", S="2.0")}</prior>
            <prior id="BDSKYDeathRatePrior" name="distribution" x="@BDSKY.deathRate">{dist("LogNormal", "BDSKYDeathRatePrior.distr", M="-6.9", S="2.0")}</prior>
            <prior id="BDSKYSamplingRatePrior" name="distribution" x="@BDSKY.samplingRate">{dist("Exponential", "BDSKYSamplingRatePrior.distr", mean="1.0E-4")}</prior>'''
    st = ['        <parameter id="BDSKY.birthRate" spec="parameter.RealParameter" lower="0.0" name="stateNode">0.002</parameter>',
          '        <parameter id="BDSKY.deathRate" spec="parameter.RealParameter" lower="0.0" name="stateNode">0.001</parameter>',
          '        <parameter id="BDSKY.samplingRate" spec="parameter.RealParameter" lower="0.0" name="stateNode">1.0E-5</parameter>']
    ops = [f'    <operator id="BDSKY.{p}Scaler" spec="ScaleOperator" parameter="@BDSKY.{p}" scaleFactor="0.75" weight="3.0"/>'
           for p in ("birthRate", "deathRate", "samplingRate")]
    logs = [f'        <log idref="BDSKY.{p}"/>' for p in ("birthRate", "deathRate", "samplingRate")]
    return d, st, [], ops, logs


def build_xml(name: str, taxa: list[str], data_blocks: str, parts: list[tuple], model: str,
              tip_dates: pd.DataFrame, root_lower: float, root_upper: float,
              tree_prior: str = "auto", rho: float = 0.25) -> str:
    n = len(taxa)
    td = tip_dates[tip_dates.Language_ID.isin(taxa)]
    if tree_prior == "auto":
        tree_prior = "bdsky" if len(td) else "gernhard08"
    tp_xml, tp_state, _, tp_ops, tp_logs = tree_prior_xml(tree_prior, rho)
    pkgs = "BEAST.base v2.7.0" + (":Babel v0.4.0" if model == "sdollo" else "") + (":BDSKY v1.5.0" if tree_prior == "bdsky" else "")
    mid = {r.Language_ID: (r.lower_bp + r.upper_bp) / 2 for r in td.itertuples()}
    trait = ",\n".join(f"{t}={mid.get(t, 0.0):g}" for t in taxa)
    first_aid = parts[0][0]

    state, prior, ops, logs, lks = [], [], [], [], []
    for aid, (lk, st, pr, op, lg) in parts:
        lks.append(lk)
        state += st
        prior += pr
        ops += op
        logs += lg
        logs.append(f'        <log idref="treeLikelihood.{aid}"/>')

    est_clock = model == "ctmc"
    clock_mean = (f'<parameter id="ucldMean" spec="parameter.RealParameter" estimate="{str(est_clock).lower()}" '
                  f'lower="0.0" name="clock.rate">{"1.0E-4" if est_clock else "1.0"}</parameter>')
    if est_clock:
        state.append('        <stateNode idref="ucldMean"/>')
        prior.append('            <prior id="ucldMeanPrior" name="distribution" x="@ucldMean">'
                     + dist("LogNormal", "ucldMeanPrior.distr", M="-9.21", S="2.0") + "</prior>")
        ops += ['    <operator id="ucldMeanScaler" spec="ScaleOperator" parameter="@ucldMean" scaleFactor="0.5" weight="1.0"/>',
                '    <operator id="relaxedUpDownOperator" spec="UpDownOperator" scaleFactor="0.75" weight="3.0">'
                '<up idref="ucldMean"/><down idref="Tree"/></operator>']
        logs.append('        <log idref="ucldMean"/>')
    else:
        ops.append('    <operator id="sdolloUpDownOperator" spec="UpDownOperator" scaleFactor="0.75" weight="3.0">'
                   '<up idref="deathRate.SDollo"/><down idref="Tree"/></operator>')

    tip_priors, tip_ops = [], []
    for r in td.itertuples():
        t = r.Language_ID
        tip_priors.append(
            f'            <distribution id="tipDate.{t}.prior" spec="beast.base.evolution.tree.MRCAPrior" tree="@Tree" tipsonly="true">\n'
            f'                <taxonset id="tipSet.{t}" spec="TaxonSet"><taxon idref="{t}"/></taxonset>\n'
            f'                {dist("Uniform", f"tipDate.{t}.distr", lower=r.lower_bp, upper=r.upper_bp)}\n'
            f'            </distribution>')
        tip_ops.append(f'    <operator id="tipDatesRW.{t}" spec="TipDatesRandomWalker" tree="@Tree" taxonset="@tipSet.{t}" windowSize="50.0" weight="1.0"/>')
        logs.append(f'        <log idref="tipDate.{t}.prior"/>')

    clock = f'''            <branchRateModel id="RelaxedClock" spec="beast.base.evolution.branchratemodel.UCRelaxedClockModel" rateCategories="@rateCategories" tree="@Tree">
                <LogNormal id="ucldDistr" S="@ucldStdev" meanInRealSpace="true" name="distr">
                    <parameter id="ucldDistr.M" spec="parameter.RealParameter" estimate="false" lower="0.0" upper="1.0" name="M">1.0</parameter>
                </LogNormal>
                {clock_mean}
            </branchRateModel>
'''
    lks[0] = lks[0].replace(' branchRateModel="@RelaxedClock">', '>\n' + clock, 1)
    taxon_elems = "\n".join(f'                <taxon id="{t}" spec="Taxon"/>' for t in taxa)
    init_root = (root_lower + root_upper) / 2
    return f"""<?xml version="1.0" encoding="UTF-8" standalone="no"?>
<!-- generated by scripts/08_prepare_beast2_xml.py : {escape(name)} ({model}) -->
<!-- 本番: beast -seed <seed> -beagle {name}.xml / smoke: beast -D "chainLength=20000,logEvery=1000" ... -->
<!-- tree prior: {tree_prior} -->
<beast namespace="{NAMESPACE}" required="{pkgs}" version="2.7">

{data_blocks}
    <taxonset id="TaxonSet.all" spec="TaxonSet">
{taxon_elems}
    </taxonset>

<map name="Uniform">beast.base.inference.distribution.Uniform</map>
<map name="Exponential">beast.base.inference.distribution.Exponential</map>
<map name="LogNormal">beast.base.inference.distribution.LogNormalDistributionModel</map>
<map name="Gamma">beast.base.inference.distribution.Gamma</map>
<map name="prior">beast.base.inference.distribution.Prior</map>

<run id="mcmc" spec="MCMC" chainLength="$(chainLength=20000000)">
    <state id="state" storeEvery="5000">
        <tree id="Tree" spec="beast.base.evolution.tree.Tree" name="stateNode">
            <trait id="dateTrait" spec="beast.base.evolution.tree.TraitSet" traitname="date-backward" taxa="@TaxonSet.all">
{trait}
            </trait>
            <taxonset idref="TaxonSet.all"/>
        </tree>
        <parameter id="ucldStdev" spec="parameter.RealParameter" lower="0.0" name="stateNode">0.1</parameter>
        <stateNode id="rateCategories" spec="parameter.IntegerParameter" dimension="{2 * n - 2}">1</stateNode>
{chr(10).join(tp_state)}
{chr(10).join(state)}
    </state>

    <init id="RandomTree" spec="beast.base.evolution.tree.coalescent.RandomTree" estimate="false" initial="@Tree" taxa="@{first_aid}" rootHeight="{init_root:g}">
        <populationModel id="ConstantPopulation0" spec="ConstantPopulation">
            <parameter id="randomPopSize" spec="parameter.RealParameter" name="popSize">500.0</parameter>
        </populationModel>
    </init>

    <distribution id="posterior" spec="beast.base.inference.CompoundDistribution">
        <distribution id="prior" spec="beast.base.inference.CompoundDistribution">
{tp_xml}
            <prior id="ucldStdevPrior" name="distribution" x="@ucldStdev">{dist("Gamma", "ucldStdevPrior.distr", alpha="0.5396", beta="0.3819")}</prior>
            <distribution id="rootAge.prior" spec="beast.base.evolution.tree.MRCAPrior" tree="@Tree" taxonset="@TaxonSet.all" monophyletic="false">
                {dist("Uniform", "rootAge.distr", lower=root_lower, upper=root_upper)}
            </distribution>
{chr(10).join(tip_priors)}
{chr(10).join(prior)}
        </distribution>
        <distribution id="likelihood" spec="beast.base.inference.CompoundDistribution" useThreads="true">
{''.join(lks)}        </distribution>
    </distribution>


    <operator id="treeScaler" spec="ScaleOperator" scaleFactor="0.5" tree="@Tree" weight="3.0"/>
    <operator id="treeRootScaler" spec="ScaleOperator" rootOnly="true" scaleFactor="0.5" tree="@Tree" weight="3.0"/>
    <operator id="UniformOperator" spec="Uniform" tree="@Tree" weight="30.0"/>
    <operator id="SubtreeSlide" spec="SubtreeSlide" tree="@Tree" weight="15.0" size="200.0"/>
    <operator id="narrow" spec="Exchange" tree="@Tree" weight="15.0"/>
    <operator id="wide" spec="Exchange" isNarrow="false" tree="@Tree" weight="3.0"/>
    <operator id="WilsonBalding" spec="WilsonBalding" tree="@Tree" weight="3.0"/>
{chr(10).join(tp_ops)}
    <operator id="ucldStdevScaler" spec="ScaleOperator" parameter="@ucldStdev" scaleFactor="0.5" weight="3.0"/>
    <operator id="CategoriesRandomWalk" spec="IntRandomWalkOperator" parameter="@rateCategories" weight="10.0" windowSize="1"/>
    <operator id="CategoriesSwapOperator" spec="SwapOperator" intparameter="@rateCategories" weight="10.0"/>
    <operator id="CategoriesUniform" spec="UniformOperator" parameter="@rateCategories" weight="10.0"/>
{chr(10).join(ops)}
{chr(10).join(tip_ops)}

    <logger id="tracelog" spec="Logger" fileName="$(filebase).log" logEvery="$(logEvery=5000)" model="@posterior" sanitiseHeaders="true" sort="smart">
        <log idref="posterior"/>
        <log idref="likelihood"/>
        <log idref="prior"/>
        <log id="TreeHeight" spec="beast.base.evolution.tree.TreeHeightLogger" tree="@Tree"/>
        <log idref="ucldStdev"/>
        <log id="rate" spec="beast.base.evolution.RateStatistic" branchratemodel="@RelaxedClock" tree="@Tree"/>
{chr(10).join(tp_logs)}
        <log idref="BirthDeath"/>
{chr(10).join(logs)}
    </logger>
    <logger id="screenlog" spec="Logger" logEvery="$(logEvery)">
        <log idref="posterior"/>
        <log idref="likelihood"/>
        <log idref="prior"/>
    </logger>
    <logger id="treelog" spec="Logger" fileName="$(filebase).trees" logEvery="$(logEvery)" mode="tree">
        <log id="TreeWithMetaDataLogger" spec="beast.base.evolution.TreeWithMetaDataLogger" branchratemodel="@RelaxedClock" tree="@Tree"/>
    </logger>
    <operatorschedule id="OperatorSchedule" spec="OperatorSchedule"/>
</run>
</beast>
"""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--auto-tsv", type=Path, default=DERIVED / "autocog_runs10000_seed42.tsv")
    ap.add_argument("--auto-col", default="lexstat@0.65")
    ap.add_argument("--mask-tsv", type=Path, default=None, help="06c の borrowing_mask.tsv (既定: data/derived/phase3/<tag>/)")
    ap.add_argument("--models", nargs="+", default=["sdollo", "ctmc"], choices=["sdollo", "ctmc"])
    ap.add_argument("--datasets", nargs="+", default=["A", "B", "C", "3B"], choices=["A", "B", "C", "3B"])
    ap.add_argument("--root-lower", type=float, default=1300.0)
    ap.add_argument("--root-upper", type=float, default=6000.0)
    ap.add_argument("--tree-prior", choices=["auto", "bdsky", "gernhard08"], default="auto",
                    help="auto: tip date を含む解析は bdsky、含まない解析 (3B) は gernhard08")
    ap.add_argument("--bdsky-rho", type=float, default=0.25,
                    help="現代変種の抽出率 rho (固定値。確定仕様 0.25)")
    ap.add_argument("--rho-sensitivity", type=float, nargs="*", default=[0.1, 0.3],
                    help="感度比較用に Dataset C (tip date あり、bdsky) の XML を追加生成する rho の値。空で無効")
    ap.add_argument("--tag", default="main_seed42")
    args = ap.parse_args()

    out_res = ROOT / "results" / "phase3" / args.tag
    out_xml = out_res / "xml"
    out_der = DERIVED / "phase3" / args.tag
    out_xml.mkdir(parents=True, exist_ok=True)
    out_der.mkdir(parents=True, exist_ok=True)
    mask_tsv = args.mask_tsv or out_der / "borrowing_mask.tsv"

    df, _ = load_leejaponic()
    df["ID"] = df.ID.astype(str)
    taxa = sorted(df.Language_ID.unique())
    tip_dates = pd.read_csv(TIP_DATES)
    tip_map = pd.read_csv(GRAMBANK_TIP_MAP, dtype=str, keep_default_na=False)

    mats, meta_all, inputs = {}, {}, {}
    if {"A", "C", "3B"} & set(args.datasets):
        mats["A"], meta_all["A"] = presence_matrix(df, "cogid", taxa)
    if "B" in args.datasets:
        auto = pd.read_csv(args.auto_tsv, sep="\t", usecols=["ID", args.auto_col], dtype={"ID": str})
        d2 = df.merge(auto, on="ID", how="left")
        if d2[args.auto_col].isna().any():
            raise ValueError("auto-tsv に無い語形がある")
        mats["B"], meta_all["B"] = presence_matrix(d2, args.auto_col, taxa)
        inputs["auto_tsv"] = {"path": rel(args.auto_tsv), "col": args.auto_col, "sha256": sha256(args.auto_tsv)}
    if {"C", "3B"} & set(args.datasets):
        mask = pd.read_csv(mask_tsv, sep="\t", dtype={"Form_ID": str})
        masked = set(mask.loc[mask["mask"], "Form_ID"])
        mats["C"], meta_all["C"] = presence_matrix(df, "cogid", taxa, masked)
        inputs["mask_tsv"] = {"path": rel(mask_tsv), "sha256": sha256(mask_tsv), "n_masked": len(masked)}
    gb_info = {}
    if "3B" in args.datasets:
        excluded = tip_map[tip_map.stage3b != "yes"]
        tip3b = tip_map[tip_map.stage3b == "yes"].reset_index(drop=True)
        G, gb_info = grambank_matrix(tip3b)
        gb_info["excluded"] = excluded[["grambank_glottocode", "grambank_name"]].to_dict("records")
        Mlex, meta_all["3B_lex"] = presence_matrix(df, "cogid", list(G.index), masked)
        Mlex = Mlex.loc[list(G.index)]
        mats["3B_lex"], mats["3B_gb"] = Mlex, G
        inputs["grambank_values_sha256"] = sha256(GRAMBANK / "values.csv")

    for k, M in mats.items():
        write_matrix(M, out_der / f"matrix_{k}.tsv")

    jobs = [(ds, model, args.bdsky_rho, "") for ds in args.datasets for model in args.models]
    if "C" in args.datasets and args.tree_prior != "gernhard08":  # rho 感度比較 (Dataset C のみ)
        jobs += [("C", model, r, f"_rho{r:g}") for r in args.rho_sensitivity if r != args.bdsky_rho
                 for model in args.models]
    rows = []
    for ds, model, rho, suffix in jobs:
        name = f"{'stage3b' if ds == '3B' else 'stage3a'}_{ds}_{model}{suffix}"
        if ds == "3B":
            Mlex, G = mats["3B_lex"], mats["3B_gb"]
            tx = list(G.index)
            lex_extra, lex_prefix = ("", "")
            if model == "ctmc":
                lex_extra, lex_prefix = (' ascertained="true" excludefrom="0" excludeto="1"', "0")
            blocks = (seq_block("lex", Mlex, "integer" if model == "sdollo" else "binary", lex_extra, lex_prefix)
                      + seq_block("grambank", G, "binary"))
            parts = [("lex", lexical_likelihood(model, "lex")), ("grambank", grambank_likelihood("grambank"))]
            n_sites = {"lex": Mlex.shape[1], "grambank": G.shape[1]}
        else:
            M = mats[ds]
            tx = list(M.index)
            if model == "sdollo":
                blocks = seq_block("lex", M, "integer")
            else:
                blocks = seq_block("lex", M, "binary", ' ascertained="true" excludefrom="0" excludeto="1"', "0")
            parts = [("lex", lexical_likelihood(model, "lex"))]
            n_sites = {"lex": M.shape[1]}
        xml = build_xml(name, tx, blocks, parts, model, tip_dates, args.root_lower, args.root_upper,
                        args.tree_prior, rho)
        tp = args.tree_prior if args.tree_prior != "auto" else (
            "bdsky" if tip_dates.Language_ID.isin(tx).any() else "gernhard08")
        p = out_xml / f"{name}.xml"
        p.write_text(xml, encoding="utf-8")
        rows.append({"xml": p.name, "stage": "3B" if ds == "3B" else "3A", "dataset": ds, "model": model,
                     "n_taxa": len(tx), **{f"n_sites_{k}": v for k, v in n_sites.items()},
                     "n_tipdated": int(tip_dates.Language_ID.isin(tx).sum()), "tree_prior": tp,
                     "bdsky_rho": rho if tp == "bdsky" else None, "bytes": p.stat().st_size,
                     "sha256": sha256(p)})
    summ = pd.DataFrame(rows)
    summ.to_csv(out_res / "xml_summary.csv", index=False)

    mstats = {k: {"n_taxa": int(M.shape[0]), "n_cols": int(M.shape[1]),
                  "frac_present": float((M == "1").to_numpy().mean()),
                  "frac_missing": float((M == "?").to_numpy().mean())} for k, M in mats.items()}
    write_json(out_res / "xml_meta.json", {
        "datasets": {"A": "expert cognates", "B": f"auto cognates {args.auto_col}",
                     "C": "expert cognates + 06c borrowing mask", "3B": "C on Grambank-mapped taxa + Grambank binary"},
        "root_prior_uniform_bp": [args.root_lower, args.root_upper], "tree_prior": args.tree_prior,
        "bdsky_rho": args.bdsky_rho, "rho_sensitivity": args.rho_sensitivity, "tip_dates": tip_dates.to_dict("records"),
        "grambank": gb_info, "matrices": mstats, "inputs": inputs, "versions": versions(),
        "beast_target": "BEAST 2.7.x (BEAST.base) + Babel >= 0.4.0 for sdollo",
    })
    print(summ[["xml", "n_taxa", *[c for c in summ.columns if c.startswith("n_sites")], "tree_prior", "bdsky_rho"]].to_string(index=False))


if __name__ == "__main__":
    main()
