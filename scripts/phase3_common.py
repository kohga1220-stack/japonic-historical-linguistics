"""第3フェーズ共通: 同源セット在否行列の作成、Newick 読み書き、split と RF 距離、BEAST 樹ファイル読み込み。

原データは読むだけで書き換えない。
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
PHASE3_RES = ROOT / "results" / "phase3"
TIP_DATES = ROOT / "data" / "phase3_tip_dates.csv"
GRAMBANK_TIP_MAP = ROOT / "data" / "phase3_grambank_tip_map.csv"


def rel(p) -> str:
    """リポジトリ内ならリポジトリからの相対パス、外ならファイル名だけ (実行環境の絶対パスを成果物に残さない)。"""
    p = Path(p).resolve()
    return str(p.relative_to(ROOT)) if p.is_relative_to(ROOT) else p.name


# ---------------------------------------------------------------- 在否行列
def presence_matrix(df: pd.DataFrame, cog_col: str, taxa: list[str],
                    masked_ids: set[str] | None = None) -> tuple[pd.DataFrame, pd.DataFrame]:
    """taxa × 同源セット の '1'/'0'/'?' 行列と列メタデータを返す。

    - 変種がその概念の語形を1つも持たない → その概念の全列 '?'
    - 変種がその同源セットの語形を持つ → '1'。ただしその同源セットの語形がすべてマスク対象なら '?'
    - それ以外 (概念の語形はあるが別セット) → '0'
    - どの変種にも '1' がない列は除く (マスク後に在が消えた列を含む)
    列順は (概念, 同源セット) の辞書順で決定的。
    """
    masked_ids = masked_ids or set()
    d = df[df.Language_ID.isin(taxa)].copy()
    d["masked"] = d.ID.isin(masked_ids)
    d["col"] = d.Parameter_ID.astype(str) + "|" + d[cog_col].astype(str)
    has_concept = d.groupby(["Language_ID", "Parameter_ID"]).size().unstack(fill_value=0) > 0
    pres = d[~d.masked].groupby(["Language_ID", "col"]).size().unstack(fill_value=0) > 0
    only_masked = d.groupby(["Language_ID", "col"]).masked.all().unstack()
    cols = sorted(d.col.unique(), key=lambda c: (c.split("|")[0], c.split("|")[1]))
    concept_of = {c: c.split("|")[0] for c in cols}
    M = pd.DataFrame("0", index=taxa, columns=cols)
    for c in cols:
        p = concept_of[c]
        hc = has_concept[p].reindex(taxa, fill_value=False) if p in has_concept else pd.Series(False, index=taxa)
        pr = pres[c].reindex(taxa, fill_value=False) if c in pres else pd.Series(False, index=taxa)
        om = only_masked[c].reindex(taxa) if c in only_masked else pd.Series(np.nan, index=taxa)
        col = np.where(pr, "1", "0").astype(object)
        col[(om == True).to_numpy()] = "?"  # noqa: E712  (NaN を False 扱いにしない)
        col[~hc.to_numpy()] = "?"
        M[c] = col
    keep = (M == "1").any(axis=0)
    M = M.loc[:, keep]
    meta = pd.DataFrame({"col": M.columns, "concept": [concept_of[c] for c in M.columns],
                         "n_present": (M == "1").sum(axis=0).to_numpy(),
                         "n_missing": (M == "?").sum(axis=0).to_numpy()})
    return M, meta


def write_matrix(M: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    M.to_csv(path, sep="\t", index_label="taxon")


def read_matrix(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", index_col=0, dtype=str, keep_default_na=False)


# ---------------------------------------------------------------- Newick
class Node:
    __slots__ = ("name", "children", "length", "parent", "attrs")

    def __init__(self, name=None, length=None):
        self.name, self.length, self.children, self.parent, self.attrs = name, length, [], None, {}

    def leaves(self):
        if not self.children:
            return [self.name]
        out = []
        for c in self.children:
            out += c.leaves()
        return out

    def iter(self):
        yield self
        for c in self.children:
            yield from c.iter()


_TOKEN = re.compile(r"\s*(\(|\)|,|;|:[^,();\[]*|\[&[^\]]*\]|'[^']*'|[^,();:\[\s]+)")


def parse_newick(s: str) -> Node:
    """BEAST の [&...] メタデータ付き Newick も読める最小パーサ (メタデータは attrs に文字列で保持)。"""
    toks = [t for t in _TOKEN.findall(s.strip()) if t.strip()]
    root = Node()
    cur, stack = root, []
    for t in toks:
        if t == "(":
            n = Node()
            n.parent = cur
            cur.children.append(n)
            stack.append(cur)
            cur = n
        elif t == ",":
            n = Node()
            parent = stack[-1]
            n.parent = parent
            parent.children.append(n)
            cur = n
        elif t == ")":
            cur = stack.pop()
        elif t == ";":
            break
        elif t.startswith(":"):
            cur.length = float(t[1:])
        elif t.startswith("[&"):
            for kv in re.findall(r"([\w.%]+)=(\{[^}]*\}|[^,]+)", t[2:-1]):
                cur.attrs[kv[0]] = kv[1]
        else:
            cur.name = t.strip("'")
    return root


def to_newick(n: Node, lengths: bool = True, attrs: bool = False, digits: int = 6) -> str:
    def rec(x: Node) -> str:
        s = "(" + ",".join(rec(c) for c in x.children) + ")" if x.children else (x.name or "")
        if attrs and x.attrs:
            s += "[&" + ",".join(f"{k}={v}" for k, v in x.attrs.items()) + "]"
        if lengths and x.length is not None:
            s += f":{x.length:.{digits}g}"
        return s
    return rec(n) + ";"


def node_heights(root: Node) -> dict[int, float]:
    """id(node) → 根からの距離に基づく高さ (最も深い葉 = 0 ではなく、各葉の深さから計算した BEAST 流の高さ)。"""
    depth = {}

    def rec(x, d):
        depth[id(x)] = d
        for c in x.children:
            rec(c, d + (c.length or 0.0))
    rec(root, 0.0)
    maxd = max(depth.values())
    return {k: maxd - v for k, v in depth.items()}


# ---------------------------------------------------------------- split / clade
def clades(root: Node, taxa: list[str] | None = None) -> set[frozenset]:
    """根付き樹のクレード (葉 2 個以上・全体未満)。"""
    allt = frozenset(root.leaves()) if taxa is None else frozenset(taxa)
    out = set()

    def rec(x) -> frozenset:
        if not x.children:
            return frozenset([x.name]) & allt
        s = frozenset().union(*[rec(c) for c in x.children])
        if 1 < len(s) < len(allt):
            out.add(s)
        return s
    rec(root)
    return out


def splits(root: Node, taxa: list[str]) -> set[frozenset]:
    """無根の非自明 split。taxa に制限し、固定の基準タクソンを含まない側で正規化。"""
    t = sorted(taxa)
    ref = t[0]
    allt = frozenset(t)
    out = set()
    for c in clades(root, t):
        side = c if ref not in c else allt - c
        if 1 < len(side) < len(allt) - 1:
            out.add(side)
    return out


def rf(a: Node, b: Node, taxa: list[str] | None = None) -> dict:
    if taxa is None:
        taxa = sorted(set(a.leaves()) & set(b.leaves()))
    sa, sb = splits(a, taxa), splits(b, taxa)
    d = len(sa ^ sb)
    mx = len(sa) + len(sb)
    return {"n_taxa": len(taxa), "splits_a": len(sa), "splits_b": len(sb), "shared": len(sa & sb),
            "rf": d, "rf_max": mx, "rf_norm": d / mx if mx else 0.0}


# ---------------------------------------------------------------- BEAST trees
def read_beast_trees(path: Path) -> list[str]:
    """BEAST の NEXUS 樹ファイルから translate 済み Newick 文字列のリストを返す。"""
    text = Path(path).read_text()
    trans = {}
    m = re.search(r"Translate(.*?);", text, re.S | re.I)
    if m:
        for line in m.group(1).split(","):
            parts = line.strip().split()
            if len(parts) >= 2:
                trans[parts[0]] = parts[1].strip("'")
    out = []
    for line in text.splitlines():
        line = line.strip()
        if line.lower().startswith("tree "):
            nw = line[line.index("(") if "(" in line else line.index("="):]
            if trans:
                nw = re.sub(r"(?<=[(,])(\d+)(?=[:\[,)])", lambda mm: trans.get(mm.group(1), mm.group(1)), nw)
            out.append(nw)
    return out
