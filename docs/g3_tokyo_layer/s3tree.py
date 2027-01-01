"""S3 用の樹ユーティリティ（Duet、2026-12-15）。BEAST の trees 読み込み、Newick の読み書き、年代つき樹。"""
import re, gzip
import numpy as np
def read_beast_trees(fn):
    op = gzip.open if fn.endswith(".gz") else open
    tr = {}; trees = []; intr = False
    with op(fn, "rt") as f:
        for l in f:
            s = l.strip()
            if s == "Translate": intr = True; continue
            if intr:
                if s == ";": intr = False; continue
                k, v = s.rstrip(",").split(); tr[k] = v; continue
            if s.startswith("tree STATE_"):
                st, nw = s[len("tree STATE_"):].split("=", 1); trees.append((int(st.strip()), nw.strip()))
    return tr, trees
class N:
    __slots__ = ("name", "ch", "bl", "h", "par")
    def __init__(s, name=None): s.name = name; s.ch = []; s.bl = 0.0; s.h = 0.0; s.par = None
def parse_newick(t, tr=None):
    t = re.sub(r"\[[^\]]*\]", "", t).strip().rstrip(";"); pos = 0
    def node():
        nonlocal pos
        n = N()
        if t[pos] == "(":
            pos += 1; c = node(); c.par = n; n.ch.append(c)
            while t[pos] == ",": pos += 1; c = node(); c.par = n; n.ch.append(c)
            pos += 1; m = re.match(r"[^,():;]*", t[pos:]); pos += len(m.group(0))
        else:
            m = re.match(r"[^,():;]+", t[pos:]); lab = m.group(0); pos += len(lab); n.name = tr.get(lab, lab) if tr else lab
        if pos < len(t) and t[pos] == ":":
            pos += 1; m = re.match(r"[0-9.eE+-]+", t[pos:]); n.bl = float(m.group(0)); pos += len(m.group(0))
        return n
    root = node(); root.bl = 0.0
    # 高さ: 根からの深さを出し、現代末端（名前が exclude 以外）の深さの中央値を 0 とする
    def depth(n, d):
        n.h = d + n.bl
        for c in n.ch: depth(c, n.h)
    depth(root, 0.0)
    return root
def nodes(r):
    out = []; st = [r]
    while st:
        n = st.pop(); out.append(n); st.extend(n.ch)
    return out
def set_heights(root, modern_names):
    ns = nodes(root); ext = [n.h for n in ns if not n.ch and n.name in modern_names]
    top = float(np.median(ext))
    for n in ns: n.h = top - n.h
    return root
def leafset(n):
    if not n.ch: return frozenset([n.name])
    s = frozenset()
    for c in n.ch: s |= leafset(c)
    return s
def to_newick(n):
    if not n.ch: s = n.name
    else: s = "(" + ",".join(to_newick(c) for c in n.ch) + ")"
    if n.par is not None: s += ":%.6f" % (n.par.h - n.h)
    return s
