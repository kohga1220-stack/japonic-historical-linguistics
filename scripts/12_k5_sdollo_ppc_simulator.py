"""S2-1 K5 シミュレータ（Antigravity 独立実装）＋ Duet ppc_k5.py との 50 樹相互照合関門。

Nicholls & Gray (2008) の Stochastic Dollo（strict 時計、平衡根重み 1/mu）を
Antigravity 側で独立実装し、Duet の ppc_k5.py と同一の 50 樹（seed 105、burn-in 25%）上で
7 統計量の模擬分布中央値を照合する。

合格基準（S2-1 関門）:
  7 統計量すべてについて |median_AG - median_Duet| <= 0.20 * SD_sim (SD は両実装のプールまたは Duet SD)
"""
from __future__ import annotations

import itertools
import json
import math
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DERIVED, LEEJAPONIC, ROOT, RYUKYU, load_leejaponic, write_json  # noqa: E402
from phase3_common import presence_matrix  # noqa: E402

HISTORICAL = {"OldJapanese", "MiddleJapanese"}


def load_observed_dataset_c() -> tuple[np.ndarray, list[str], dict[str, int]]:
    """Dataset C (16 語形マスク適用) の二値行列 (-1=欠測, 0=非存在, 1=存在) を返す。"""
    df, _ = load_leejaponic()
    df["ID"] = df["ID"].astype(str)
    mask = pd.read_csv(DERIVED / "phase3" / "main_seed42" / "borrowing_mask.tsv", sep="\t", dtype={"Form_ID": str})
    masked_ids = set(mask.loc[mask["mask"], "Form_ID"])
    taxa = sorted(df["Language_ID"].unique())
    M, _ = presence_matrix(df, "cogid", taxa, masked_ids)
    arr = np.full(M.shape, -1, dtype=np.int8)
    raw = M.to_numpy()
    arr[raw == "0"] = 0
    arr[raw == "1"] = 1
    return arr, taxa, {t: i for i, t in enumerate(taxa)}


def parse_nexus_trees(trees_path: Path, burnin_frac: float = 0.25) -> tuple[dict[str, str], list[tuple[int, str]]]:
    """NEXUS .trees から Translate 表と burn-in 後の (state, newick) 一覧を返す。"""
    trans: dict[str, str] = {}
    trees: list[tuple[int, str]] = []
    in_tr = False
    with trees_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if s == "Translate":
                in_tr = True
                continue
            if in_tr:
                if s == ";":
                    in_tr = False
                    continue
                parts = s.rstrip(",").split()
                if len(parts) >= 2:
                    trans[parts[0]] = parts[1].strip("'\"")
                continue
            if s.startswith("tree STATE_"):
                st_str, nwk = s[len("tree STATE_"):].split("=", 1)
                trees.append((int(st_str.strip()), nwk.strip()))
    return trans, trees[int(len(trees) * burnin_frac):]


class TreeNode:
    __slots__ = ("idx", "parent", "length", "name", "children")

    def __init__(self, idx: int, parent: int | None, length: float = 0.0, name: str | None = None):
        self.idx = idx
        self.parent = parent
        self.length = length
        self.name = name
        self.children: list[int] = []


def parse_newick_tree(nwk: str, trans: dict[str, str]) -> list[TreeNode]:
    """Newick 文字列を TreeNode リスト (根が index 0) にパースする。"""
    s = re.sub(r"\[[^\]]*\]", "", nwk).rstrip(";").strip()
    nodes: list[TreeNode] = []
    pos = 0
    n = len(s)

    def rec(parent: int | None) -> int:
        nonlocal pos
        idx = len(nodes)
        nd = TreeNode(idx, parent)
        nodes.append(nd)
        if parent is not None:
            nodes[parent].children.append(idx)
        if s[pos] == "(":
            pos += 1
            rec(idx)
            while pos < n and s[pos] == ",":
                pos += 1
                rec(idx)
            pos += 1  # ')'
            while pos < n and s[pos] not in ",():;":
                pos += 1
        else:
            start = pos
            while pos < n and s[pos] not in ",():;":
                pos += 1
            tok = s[start:pos].strip("'\"")
            nd.name = trans.get(tok, tok)
        if pos < n and s[pos] == ":":
            pos += 1
            start = pos
            while pos < n and s[pos] not in ",():;":
                pos += 1
            nd.length = float(s[start:pos])
        return idx

    rec(None)
    nodes[0].length = 0.0
    return nodes


def simulate_sdollo_matrix(
    nodes: list[TreeNode],
    mu: float,
    n_cols: int,
    miss_pattern: np.ndarray,
    taxon_idx: dict[str, int],
    rng: np.random.Generator,
) -> np.ndarray:
    """Nicholls & Gray (2008) SDollo 独立シミュレーション (平衡根重み 1/mu + 枝長比例獲得 + 指数生存)。"""
    n_nodes = len(nodes)
    n_taxa = len(taxon_idx)
    lengths = np.array([nd.length for nd in nodes], dtype=float)
    weights = lengths.copy()
    weights[0] = 1.0 / mu  # 平衡根 (期待数 lambda / mu)
    cdf = np.cumsum(weights / weights.sum())
    cdf[-1] = 1.0

    # BFS 順 (親 -> 子) を事前構築
    bfs = [0]
    for u in bfs:
        bfs.extend(nodes[u].children)
    tip_pairs = [(nd.idx, taxon_idx[nd.name]) for nd in nodes if nd.name is not None]

    collected = []
    got = 0
    batch = 4096
    while got < n_cols:
        # 獲得枝のサンプリングと枝上位置
        u_draw = rng.random(batch)
        birth_branch = np.searchsorted(cdf, u_draw)
        rem_len = rng.random(batch) * lengths[birth_branch]  # 根 (length=0) は rem_len=0 -> 確実に生存
        survive_birth = rng.random(batch) < np.exp(-mu * rem_len)

        alive = np.zeros((n_nodes, batch), dtype=bool)
        alive[birth_branch, np.arange(batch)] = survive_birth

        for u in bfs:
            au = alive[u]
            if not au.any():
                continue
            for c in nodes[u].children:
                p_surv = math.exp(-mu * lengths[c])
                alive[c] |= au & (rng.random(batch) < p_surv)

        mat = np.zeros((n_taxa, batch), dtype=np.int8)
        for ti, row_i in tip_pairs:
            mat[row_i] = alive[ti]

        # 観測欠測パターンを列単位で復元抽出し重ねる
        m_idx = rng.integers(0, miss_pattern.shape[1], size=batch)
        mat[miss_pattern[:, m_idx]] = -1

        # 1 が 1 つ以上残る列のみ保持 (AnyTipObservationProcess に対応)
        keep = (mat == 1).any(axis=0)
        if keep.any():
            kept = mat[:, keep]
            collected.append(kept)
            got += kept.shape[1]

    return np.concatenate(collected, axis=1)[:, :n_cols]


class K5StatsCalculator:
    """V2 の 7 スカラー統計量（Duet ppc_k5.py と同一の数学的定義）。"""

    def __init__(self, taxa: list[str], taxon_idx: dict[str, int]):
        self.taxa = taxa
        self.ti = taxon_idx
        self.n_taxa = len(taxa)
        ml46 = [t for t in taxa if t not in RYUKYU and t not in HISTORICAL and t != "Hachijyo"]
        ry10 = [t for t in taxa if t in RYUKYU]
        self.idx_ml46 = np.array([taxon_idx[t] for t in ml46])
        self.idx_ry10 = np.array([taxon_idx[t] for t in ry10])
        self.idx_ext = np.array([taxon_idx[t] for t in taxa if t not in HISTORICAL])
        self.q_ml46 = np.array(list(itertools.combinations(range(len(ml46)), 4)))
        self.q_ry10 = np.array(list(itertools.combinations(range(len(ry10)), 4)))
        self.iu = np.triu_indices(self.n_taxa, 1)

    @staticmethod
    def _delta(D: np.ndarray, q: np.ndarray) -> float:
        a, b, c, d = q.T
        s = np.sort(np.stack([D[a, b] + D[c, d], D[a, c] + D[b, d], D[a, d] + D[b, c]]), axis=0)
        den = s[2] - s[0]
        ok = den > 0
        return float(np.mean((s[2] - s[1])[ok] / den[ok]))

    def compute(self, X: np.ndarray) -> dict[str, float]:
        obs = (X >= 0).astype(np.float32)
        one = (X == 1).astype(np.float32)
        inter = one @ one.T
        union = one @ obs.T + obs @ one.T - inter
        with np.errstate(invalid="ignore", divide="ignore"):
            D = np.where(union > 0, 1.0 - inter / union, 0.0)
        one_b = X == 1
        sing = one_b.sum(axis=0) == 1
        return {
            "T1_singletons_total": float(sing.sum()),
            "T2_classical_only_shared": float((one_b[self.ti["OldJapanese"]] & one_b[self.ti["MiddleJapanese"]] & ~one_b[self.idx_ext].any(axis=0)).sum()),
            "T3_mean_pairwise_distance": float(D[self.iu].mean()),
            "T4a_delta_mainland46": self._delta(D[np.ix_(self.idx_ml46, self.idx_ml46)], self.q_ml46),
            "T4b_delta_ryukyu10": self._delta(D[np.ix_(self.idx_ry10, self.idx_ry10)], self.q_ry10),
            "T6_d_OJ_Kyoto": float(D[self.ti["OldJapanese"], self.ti["Kyoto"]]),
            "T7_d_MJ_Tokyo": float(D[self.ti["MiddleJapanese"], self.ti["Tokyo"]]),
        }


def run_k5_on_selected_indices(
    trees_path: Path,
    log_path: Path,
    burnin_frac: float,
    pick_indices: np.ndarray,
    sim_seed: int,
) -> tuple[dict[str, float], pd.DataFrame]:
    obs_arr, taxa, ti = load_observed_dataset_c()
    miss_pat = obs_arr < 0
    n_cols = obs_arr.shape[1]
    calc = K5StatsCalculator(taxa, ti)
    obs_stats = calc.compute(obs_arr)

    trans, trees = parse_nexus_trees(trees_path, burnin_frac)
    lg = pd.read_csv(log_path, sep="\t", comment="#")
    mu_map = dict(zip(lg["Sample"], lg["deathRate.SDollo"]))

    rng = np.random.default_rng(sim_seed)
    rows = []
    for ix in pick_indices:
        st, nwk = trees[int(ix)]
        nodes = parse_newick_tree(nwk, trans)
        sim_mat = simulate_sdollo_matrix(nodes, float(mu_map[st]), n_cols, miss_pat, ti, rng)
        rows.append(calc.compute(sim_mat))
    return obs_stats, pd.DataFrame(rows)


if __name__ == "__main__":
    # スタンドアロン実行時は 50 樹相互照合をテスト実行
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--trees", type=Path, required=True)
    ap.add_argument("--log", type=Path, required=True)
    ap.add_argument("--burnin", type=float, default=0.25)
    ap.add_argument("--nsim", type=int, default=50)
    ap.add_argument("--pick-seed", type=int, default=799)
    ap.add_argument("--sim-seed", type=int, default=798)
    ap.add_argument("--out-json", type=Path, required=True)
    args = ap.parse_args()

    _, trees = parse_nexus_trees(args.trees, args.burnin)
    pick = np.random.default_rng(args.pick_seed).choice(len(trees), size=args.nsim, replace=False)
    obs, S = run_k5_on_selected_indices(args.trees, args.log, args.burnin, pick, args.sim_seed)
    res = {"nsim": args.nsim, "pick_seed": args.pick_seed, "sim_seed": args.sim_seed, "stats": {}}
    for k, v in obs.items():
        x = S[k].to_numpy(float)
        lo, hi = np.quantile(x, [0.025, 0.975])
        res["stats"][k] = {
            "obs": round(float(v), 4),
            "sim_median": round(float(np.median(x)), 4),
            "sim_sd": round(float(np.std(x, ddof=1)), 5),
            "sim_q025": round(float(lo), 4),
            "sim_q975": round(float(hi), 4),
            "inside_95": bool(lo <= v <= hi),
        }
    write_json(args.out_json, res)
    print(json.dumps(res, ensure_ascii=False, indent=2))
