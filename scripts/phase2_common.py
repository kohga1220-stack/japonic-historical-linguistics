"""第2フェーズ共通: 多重整列、CoPaR 実行、パターン予測 (05 / 06 で共用)。

API は lingrex 1.4.2 / lingpy 2.6.14 で確認済み (results/phase2/api_check.md)。
- CoPaR(wordlist, minrefs, ref, structure, missing='Ø', gap='-')
  structure 列は分節ごとの記号を空白区切りで持つ必要がある (len = 非ギャップ分節数)
- get_sites() → self.sites[(cogid, pos)] = [struc, reflex_tuple]  (minrefs 以上の言語を持つ同源セットのみ)
- cluster_sites() → self.clusters[(struc, consensus_tuple)] = [(cogid, pos), ...]  (貪欲クリーク被覆)
- sites_to_pattern() → self.patterns[(cogid, pos)] = [(size, struc, consensus), ...]
"""
from __future__ import annotations

import logging
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

MISSING, GAP = "Ø", "-"
ENVS = ("none", "prosodic")


def quiet():
    logging.disable(logging.CRITICAL)


def structure_of(tokens: list[str], env: str) -> str:
    """音韻環境: none = 全分節同一記号 'X'、prosodic = lingpy prosodic_string (List 2019 と同じ既定)。"""
    if env == "none":
        return " ".join("X" for _ in tokens)
    from lingpy.sequence.sound_classes import prosodic_string
    return " ".join(prosodic_string(tokens))


def to_wordlist(df: pd.DataFrame, cog_col: str, env: str) -> dict:
    D = {0: ["doculect", "concept", "ipa", "tokens", "cogid", "structure", "form_id"]}
    for k, r in enumerate(df.itertuples(), 1):
        D[k] = [r.Language_ID, r.Parameter_ID, r.Value, " ".join(r.tokens),
                int(getattr(r, cog_col)), structure_of(r.tokens, env), r.ID]
    return D


def align(df: pd.DataFrame, cog_col: str, env: str) -> dict:
    """lingpy.Alignments(progressive, 既定 SCA モデル) で同源セットごとに多重整列。"""
    from lingpy import Alignments
    alm = Alignments(to_wordlist(df, cog_col, env), ref="cogid", transcription="tokens")
    alm.align()
    cols = list(alm.columns)
    D = {0: cols}
    for k in alm:
        D[k] = [alm[k, c] for c in cols]
    return D


@dataclass
class CoparResult:
    taxa: list[str]
    sites: dict            # (cogid, pos) -> (struc, reflex tuple)
    clusters: dict         # (struc, consensus tuple) -> [(cogid, pos), ...]
    site_cluster: dict = field(default_factory=dict)   # (cogid, pos) -> cluster index
    cluster_keys: list = field(default_factory=list)


def run_copar(D: dict, minrefs: int) -> CoparResult:
    from lingrex.copar import CoPaR
    cp = CoPaR(D, ref="cogid", structure="structure", minrefs=minrefs, transcription="tokens")
    cp.get_sites()
    cp.cluster_sites()
    cp.sites_to_pattern()
    res = CoparResult(taxa=list(cp.cols),
                      sites={k: (v[0], tuple(v[1])) for k, v in cp.sites.items()},
                      clusters={k: list(v) for k, v in cp.clusters.items()})
    res.cluster_keys = list(res.clusters)
    for ci, key in enumerate(res.cluster_keys):
        for s in res.clusters[key]:
            res.site_cluster[s] = ci
    return res


def gap_rate(pattern) -> float:
    obs = [x for x in pattern if x != MISSING]
    return float(np.mean([x == GAP for x in obs])) if obs else float("nan")


# ---------------------------------------------------------------- 予測
class PatternPredictor:
    """学習済みクラスタ (サイズ >= min_size) から、欠けた言語の反射音を予測する。

    サイト s の言語 L を予測するとき、L 以外の列で s と矛盾しない (双方が非欠損なら同一音)
    かつ1つ以上一致するクラスタのうち、同じ構造記号を持ち L が非欠損のものの L 列を
    クラスタサイズで重み付け投票する (lingrex CoPaR.predict_words と同じ考え方)。
    """

    def __init__(self, res: CoparResult | None = None, min_size: int = 2, *, taxa=None, table=None):
        """res (CoparResult) か、taxa とクラスタ表 [(cluster_id, struc, consensus_tuple, size), ...] で構築。"""
        if res is not None:
            taxa = res.taxa
            table = [(ci, k[0], k[1], len(res.clusters[k])) for ci, k in enumerate(res.cluster_keys)]
        self.taxa = list(taxa)
        self.ti = {t: i for i, t in enumerate(self.taxa)}
        table = [r for r in table if r[3] >= min_size]
        self.ids = np.array([r[0] for r in table], dtype=np.int64)
        self.struc = np.array([r[1] for r in table], dtype=object)
        self.size = np.array([r[3] for r in table], dtype=float)
        self.sym = {MISSING: -1}
        self.mat = np.array([[self._code(x) for x in r[2]] for r in table],
                            dtype=np.int32).reshape(len(table), len(self.taxa))
        self.inv = {v: k for k, v in self.sym.items()}

    def _code(self, x: str) -> int:
        if x not in self.sym:
            self.sym[x] = len(self.sym)
        return self.sym[x]

    def encode(self, pattern) -> np.ndarray:
        return np.array([self.sym.get(x, -2) if x != MISSING else -1 for x in pattern], dtype=np.int32)

    def votes(self, pattern, struc: str, exclude_cluster: int | None = None):
        """パターンを1回だけ比較し、言語ごとの予測関数を返す。
        exclude_cluster: 自分自身が属すクラスタを除く (in-sample の leave-one-out 用)。"""
        if len(self.mat) == 0:
            return lambda L: None
        p = self.encode(pattern)
        same = self.struc == struc
        if exclude_cluster is not None:
            same = same & (self.ids != exclude_cluster)
        obs_p = p != -1
        obs_c = self.mat != -1
        both = obs_p[None, :] & obs_c
        conflict = both & (self.mat != p[None, :])
        match = both & (self.mat == p[None, :])
        n_conf, n_match = conflict.sum(1), match.sum(1)

        def predict(L: str):
            li = self.ti[L]
            ok = same & ((n_conf - conflict[:, li]) == 0) & ((n_match - match[:, li]) >= 1) & obs_c[:, li]
            if not ok.any():
                return None
            score: dict[int, float] = {}
            for code, w in zip(self.mat[ok, li], self.size[ok]):
                score[code] = score.get(code, 0.0) + w
            return self.inv[max(score, key=score.get)]
        return predict


def norm_edit(a: list[str], b: list[str]) -> float:
    from lingpy.align.pairwise import edit_dist
    if not a and not b:
        return 0.0
    return float(edit_dist(a, b, normalized=True))
