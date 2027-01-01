"""日琉語族の「言語の木」: 同源語(cognate)判定に基づく距離系統樹。

データ: lexibank/leejaponic (Lee & Hasegawa 2011, CC-BY-4.0)。
先に `python data/fetch_leejaponic.py` を実行しておくこと。

手順
1. 言語 a, b がともに語形を持つ概念の集合 C_ab について、
   d(a, b) = 1 - |{c ∈ C_ab : a と b が c で同一の同源セットを共有}| / |C_ab|
   (語彙統計学的距離。同義語が複数ある場合は1つでも共有すれば「共有」)
2. 近隣結合法 (Neighbor-Joining; Saitou & Nei 1987) で無根系統樹を推定
3. 概念を復元抽出するブートストラップ (既定 1000 回) で各分岐の支持率を算出
4. 中点で根を置き (midpoint rooting) 図示する。根の位置はこの手法では推定されない点に注意

出力 (results/language_tree/):
    distance_matrix.csv   言語間距離
    nj_tree.nwk           NJ 樹 (内部節点ラベル = ブートストラップ支持率 %)
    split_support.csv     各分岐(split)の支持率
    language_tree.png/pdf 図
    run_info.txt          実行条件
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from Bio import Phylo  # noqa: E402
from io import StringIO  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
CLDF = ROOT / "data" / "leejaponic" / "cldf"
OUT = ROOT / "results" / "language_tree"

# 図の色分け (地理的事実のみに基づく。系統仮説ではない)
HISTORICAL = {"OldJapanese", "MiddleJapanese"}
RYUKYU_ISLANDS = {"Naze", "Okinawa", "Hateruma", "Hirara", "Ikema", "Irafu",
                  "Ishigaki", "Taketomi", "Tarama", "Yonaguni"}
HACHIJO = {"Hachijyo"}


# ---------------------------------------------------------------- データ
def load_presence(cldf: Path):
    """概念ごとの (共有行列, 両者に語形あり行列) を返す。"""
    forms = pd.read_csv(cldf / "forms.csv", usecols=["ID", "Language_ID", "Parameter_ID"])
    cogs = pd.read_csv(cldf / "cognates.csv", usecols=["Form_ID", "Cognateset_ID"])
    df = forms.merge(cogs, left_on="ID", right_on="Form_ID", how="left")
    n_missing = int(df["Cognateset_ID"].isna().sum())

    langs = sorted(df["Language_ID"].unique())
    concepts = sorted(df["Parameter_ID"].unique())
    li = {l: i for i, l in enumerate(langs)}
    n, C = len(langs), len(concepts)

    shared = np.zeros((C, n, n), dtype=np.float32)
    both = np.zeros((C, n, n), dtype=np.float32)
    for k, (_, g) in enumerate(df.groupby("Parameter_ID", sort=True)):
        has = np.zeros(n, dtype=bool)
        sets: dict[int, set] = {}
        for lang, cs in zip(g["Language_ID"], g["Cognateset_ID"]):
            i = li[lang]
            has[i] = True
            if pd.notna(cs):
                sets.setdefault(i, set()).add(cs)
        both[k] = np.outer(has, has)
        idx = list(sets)
        for a in idx:
            for b in idx:
                if sets[a] & sets[b]:
                    shared[k, a, b] = 1.0
    return langs, concepts, shared, both, n_missing


def distance(shared, both, w=None):
    if w is None:
        s, t = shared.sum(0), both.sum(0)
    else:
        s, t = np.tensordot(w, shared, 1), np.tensordot(w, both, 1)
    with np.errstate(invalid="ignore", divide="ignore"):
        d = 1.0 - s / t
    if np.isnan(d).any():
        raise ValueError("共通概念が0の言語ペアがある")
    np.fill_diagonal(d, 0.0)
    return d


# ---------------------------------------------------------------- NJ
def neighbor_joining(d: np.ndarray, names: list[str]):
    """Neighbor-Joining。Newick (枝長付き) と、split(葉集合)のリストを返す。"""
    d = d.astype(float).copy()
    nodes = [(nm, frozenset([i])) for i, nm in enumerate(names)]  # (newick, leafset)
    splits = []
    while len(nodes) > 3:
        m = len(nodes)
        r = d.sum(1)
        q = (m - 2) * d - r[:, None] - r[None, :]
        np.fill_diagonal(q, np.inf)
        i, j = np.unravel_index(np.argmin(q), q.shape)
        if i > j:
            i, j = j, i
        li = 0.5 * d[i, j] + (r[i] - r[j]) / (2 * (m - 2))
        lj = d[i, j] - li
        li, lj = max(li, 0.0), max(lj, 0.0)
        new_set = nodes[i][1] | nodes[j][1]
        splits.append(new_set)
        new = (f"({nodes[i][0]}:{li:.6f},{nodes[j][0]}:{lj:.6f})", new_set)
        du = 0.5 * (d[i] + d[j] - d[i, j])
        keep = [k for k in range(m) if k not in (i, j)]
        d = np.vstack([np.append(d[np.ix_(keep, keep)], du[keep][:, None], 1),
                       np.append(du[keep], 0.0)])
        nodes = [nodes[k] for k in keep] + [new]
    # 残り3節点を三分岐で結合
    a, b, c = 0, 1, 2
    la = max(0.5 * (d[a, b] + d[a, c] - d[b, c]), 0.0)
    lb = max(0.5 * (d[a, b] + d[b, c] - d[a, c]), 0.0)
    lc = max(0.5 * (d[a, c] + d[b, c] - d[a, b]), 0.0)
    newick = f"({nodes[a][0]}:{la:.6f},{nodes[b][0]}:{lb:.6f},{nodes[c][0]}:{lc:.6f});"
    return newick, splits


def canon(split: frozenset, n: int) -> frozenset:
    """無根樹の split を葉0を含まない側で正規化。"""
    return frozenset(range(n)) - split if 0 in split else split


# ---------------------------------------------------------------- 図
def color_of(name: str) -> str:
    if name in HISTORICAL:
        return "#7a3e9d"
    if name in RYUKYU_ISLANDS:
        return "#1b7f79"
    if name in HACHIJO:
        return "#c46210"
    return "#222222"


def draw(tree, out_base: Path, title: str):
    n = tree.count_terminals()
    fig, ax = plt.subplots(figsize=(10, 0.24 * n + 1.8))
    Phylo.draw(tree, axes=ax, do_show=False,
               label_func=lambda c: c.name if c.is_terminal() else None,
               branch_labels=lambda c: (f"{int(c.confidence)}" if (not c.is_terminal()
                                        and c.confidence is not None and c.confidence >= 50) else None),
               label_colors=color_of)
    for t in ax.texts:
        if t.get_text().strip().isdigit():
            t.set_fontsize(6.5)
            t.set_color("#888888")
        else:
            t.set_fontsize(8.5)
    ax.set_title(title, fontsize=11)
    ax.set_xlabel("branch length (lexicostatistical distance)")
    ax.set_ylabel("")
    ax.set_yticks([])
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color="#7a3e9d", label="historical (Old/Middle Japanese)"),
                       Patch(color="#1b7f79", label="Ryukyu Islands localities"),
                       Patch(color="#c46210", label="Hachijo-jima"),
                       Patch(color="#222222", label="mainland Japan localities")],
              loc="lower left", fontsize=8, frameon=False)
    fig.text(0.01, 0.005, "Data: lexibank/leejaponic (Lee & Hasegawa 2011), CC-BY-4.0. "
             "NJ tree, midpoint-rooted; node labels = bootstrap support (%) >= 50.",
             fontsize=7, color="#555555")
    fig.tight_layout(rect=(0, 0.015, 1, 1))
    for ext in ("png", "pdf"):
        fig.savefig(out_base.with_suffix(f".{ext}"), dpi=200)
    plt.close(fig)


# ---------------------------------------------------------------- main
def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bootstrap", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=20261211)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)

    langs, concepts, shared, both, n_missing = load_presence(CLDF)
    n = len(langs)
    d = distance(shared, both)
    pd.DataFrame(d, index=langs, columns=langs).round(4).to_csv(OUT / "distance_matrix.csv")

    newick, splits = neighbor_joining(d, langs)
    main_splits = {canon(s, n) for s in splits if 1 < len(s) < n - 1}

    rng = np.random.default_rng(args.seed)
    counts = dict.fromkeys(main_splits, 0)
    C = len(concepts)
    for _ in range(args.bootstrap):
        w = np.bincount(rng.integers(0, C, C), minlength=C).astype(np.float32)
        _, bs = neighbor_joining(distance(shared, both, w), langs)
        for s in {canon(s, n) for s in bs if 1 < len(s) < n - 1}:
            if s in counts:
                counts[s] += 1
    support = {s: 100.0 * c / args.bootstrap for s, c in counts.items()}

    # 中点根付け → 各内部節点に支持率を付与
    tree = Phylo.read(StringIO(newick), "newick")
    tree.root_at_midpoint()
    tree.ladderize()
    idx = {nm: i for i, nm in enumerate(langs)}
    for clade in tree.get_nonterminals():
        leaves = frozenset(idx[t.name] for t in clade.get_terminals())
        if 1 < len(leaves) < n - 1:
            clade.confidence = round(support.get(canon(leaves, n), 0.0))
    Phylo.write(tree, OUT / "nj_tree.nwk", "newick")

    rows = []
    for s, v in sorted(support.items(), key=lambda kv: -kv[1]):
        side = sorted(langs[i] for i in s)
        other = n - len(side)
        smaller = side if len(side) <= other else sorted(set(langs) - set(side))
        rows.append({"support_pct": round(v, 1), "n_taxa": len(smaller), "taxa": " ".join(smaller)})
    pd.DataFrame(rows).to_csv(OUT / "split_support.csv", index=False)

    draw(tree, OUT / "language_tree",
         f"Japonic language tree (NJ, {n} varieties, {C} concepts, {args.bootstrap} bootstrap)")

    (OUT / "run_info.txt").write_text(
        f"varieties: {n}\nconcepts: {C}\nforms without cognate set: {n_missing}\n"
        f"distance: 1 - shared cognate proportion over jointly attested concepts\n"
        f"tree: Neighbor-Joining, midpoint-rooted\n"
        f"bootstrap: {args.bootstrap} replicates over concepts, seed={args.seed}\n",
        encoding="utf-8")
    print((OUT / "run_info.txt").read_text())


if __name__ == "__main__":
    main()
