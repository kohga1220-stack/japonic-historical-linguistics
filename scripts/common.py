"""第1フェーズ共通: データ読み込み・地域区分・評価指標。

原データ (data/leejaponic/cldf) は読むだけで書き換えない。
Glottocode の修正は data/glottocode_corrections.csv で外部管理する。
"""
from __future__ import annotations

import hashlib
import json
import platform
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
LEEJAPONIC = ROOT / "data" / "leejaponic" / "cldf"
GRAMBANK = ROOT / "data" / "grambank" / "cldf"
CORRECTIONS = ROOT / "data" / "glottocode_corrections.csv"
DERIVED = ROOT / "data" / "derived"
RESULTS = ROOT / "results" / "phase1"

# 地域区分 (地理的事実による。系統仮説ではない)
# 琉球 = 奄美・沖縄・宮古・八重山・与那国の地点。それ以外 (八丈・上代/中世日本語を含む) を「本土」とする
RYUKYU = {"Naze", "Okinawa", "Hateruma", "Hirara", "Ikema", "Irafu",
          "Ishigaki", "Taketomi", "Tarama", "Yonaguni"}


def region(lang: str) -> str:
    return "ryukyu" if lang in RYUKYU else "mainland"


def pair_stratum(a: str, b: str) -> str:
    ra, rb = region(a), region(b)
    if ra == rb:
        return "mainland-mainland" if ra == "mainland" else "ryukyu-ryukyu"
    return "mainland-ryukyu"


def k_stratum(k: int) -> str:
    return "K1-2" if k <= 2 else ("K3-5" if k <= 5 else "K6+")


def load_leejaponic() -> tuple[pd.DataFrame, int]:
    """語形と専門家同源判定。2セット以上に属す語形は最初のセットを採用 (件数を返す)。"""
    forms = pd.read_csv(LEEJAPONIC / "forms.csv",
                        usecols=["ID", "Language_ID", "Parameter_ID", "Value", "Segments"])
    cogs = pd.read_csv(LEEJAPONIC / "cognates.csv", usecols=["Form_ID", "Cognateset_ID"])
    n_multi = int(cogs.Form_ID.duplicated().sum())
    cogs = cogs.drop_duplicates("Form_ID", keep="first")
    df = forms.merge(cogs, left_on="ID", right_on="Form_ID", how="left").drop(columns="Form_ID")
    if df.Cognateset_ID.isna().any():
        raise ValueError("同源セットのない語形がある")
    # CLTS の "S/s" (原表記/BIPA) は BIPA 側を使う。原データは変更しない
    df["tokens"] = df.Segments.map(lambda s: [t.split("/")[-1] for t in s.split()])
    codes = {c: i + 1 for i, c in enumerate(sorted(df.Cognateset_ID.unique()))}
    df["cogid"] = df.Cognateset_ID.map(codes).astype(int)
    return df, n_multi


# ------------------------------------------------------------------ 評価指標
def _bcubed_arrays(gold: np.ndarray, test: np.ndarray):
    sg = gold[:, None] == gold[None, :]
    st = test[:, None] == test[None, :]
    inter = (sg & st).sum(1)
    return inter / st.sum(1), inter / sg.sum(1)


def f1(p: float, r: float) -> float:
    return 0.0 if p + r == 0 else 2 * p * r / (p + r)


MIN_FORMS_SENSITIVITY = 10
STRATA = ("mainland-mainland", "ryukyu-ryukyu", "mainland-ryukyu")


def prepare_eval(df: pd.DataFrame, gold_col: str = "cogid") -> list[dict]:
    """概念ごとの評価用インデックスを前計算する (df は 0..n-1 の連番 index を仮定)。"""
    prep = []
    for concept, g in df.groupby("Parameter_ID", sort=True):
        gold = g[gold_col].to_numpy()
        langs = g.Language_ID.to_numpy()
        iu, ju = np.triu_indices(len(g), 1)
        strata = np.array([pair_stratum(langs[i], langs[j]) for i, j in zip(iu, ju)])
        prep.append({"concept": concept, "pos": g.index.to_numpy(), "gold": gold,
                     "iu": iu, "ju": ju, "sg": gold[iu] == gold[ju],
                     "masks": {s: strata == s for s in STRATA}, "K": len(set(gold))})
    return prep


def evaluate(prep: list[dict], test: np.ndarray) -> dict:
    """概念マクロ B-cubed (主指標)、マイクロ B-cubed、Pairwise、層別指標を返す。

    - 概念マクロ: 概念ごとに B-cubed P/R を平均し F1 を出してから概念間で平均
    - マイクロ: 全語形の B-cubed P/R の平均 (語形数の多い概念ほど重い)
    - Pairwise: 同一概念内の語形ペアについて「同源とみなすか」の P/R/F1
    - 層別: Pairwise を地域ペア層で、概念マクロ B-cubed を概念変異度 K 層で
    """
    macro, bp_all, br_all = [], [], []
    counts = {s: np.zeros(3, dtype=np.int64) for s in ("all", *STRATA)}
    for c in prep:
        t = test[c["pos"]]
        p, r = _bcubed_arrays(c["gold"], t)
        bp_all.append(p)
        br_all.append(r)
        macro.append((c["concept"], c["K"], p.mean(), r.mean(), f1(p.mean(), r.mean()), len(t)))
        sg, st = c["sg"], t[c["iu"]] == t[c["ju"]]
        tp, fp, fn = sg & st, ~sg & st, sg & ~st
        counts["all"] += [tp.sum(), fp.sum(), fn.sum()]
        for s, m in c["masks"].items():
            counts[s] += [(tp & m).sum(), (fp & m).sum(), (fn & m).sum()]
    mac = pd.DataFrame(macro, columns=["concept", "K", "p", "r", "f", "n"])
    bp, br = np.concatenate(bp_all), np.concatenate(br_all)
    dense = mac[mac.n >= MIN_FORMS_SENSITIVITY]
    out = {
        "macro_bcubed_p": mac.p.mean(), "macro_bcubed_r": mac.r.mean(), "macro_bcubed_f1": mac.f.mean(),
        # 感度分析: 語形が少ない概念 (1語形なら自明に F1=1) を除いたマクロ平均
        f"macro_bcubed_f1[n>={MIN_FORMS_SENSITIVITY}]": dense.f.mean(),
        f"n_concepts[n>={MIN_FORMS_SENSITIVITY}]": len(dense),
        "micro_bcubed_p": bp.mean(), "micro_bcubed_r": br.mean(),
        "micro_bcubed_f1": f1(bp.mean(), br.mean()),
    }
    for s, (tp, fp, fn) in counts.items():
        p = tp / (tp + fp) if tp + fp else float("nan")
        r = tp / (tp + fn) if tp + fn else float("nan")
        key = "pair" if s == "all" else f"pair[{s}]"
        out[f"{key}_p"], out[f"{key}_r"], out[f"{key}_f1"] = p, r, f1(p, r)
    mac["Kstratum"] = mac.K.map(k_stratum)
    for ks in ("K1-2", "K3-5", "K6+"):
        g = mac[mac.Kstratum == ks]
        out[f"macro_bcubed_f1[{ks}]"] = g.f.mean()
        out[f"n_concepts[{ks}]"] = len(g)
    return {k: (round(float(v), 4) if isinstance(v, (float, np.floating)) else int(v)
                if isinstance(v, (np.integer,)) else v) for k, v in out.items()}


def per_concept(prep: list[dict], test: np.ndarray) -> pd.DataFrame:
    rows = []
    for c in prep:
        t = test[c["pos"]]
        p, r = _bcubed_arrays(c["gold"], t)
        rows.append({"concept": c["concept"], "n_forms": len(t), "K_expert": c["K"],
                     "K_stratum": k_stratum(c["K"]), "n_auto_sets": len(set(t)),
                     "bcubed_p": round(p.mean(), 4), "bcubed_r": round(r.mean(), 4),
                     "bcubed_f1": round(f1(p.mean(), r.mean()), 4)})
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ 実行情報
def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def versions() -> dict:
    import importlib.metadata as md
    v = {"python": platform.python_version()}
    for pkg in ("lingpy", "numpy", "pandas"):
        try:
            v[pkg] = md.version(pkg)
        except md.PackageNotFoundError:
            v[pkg] = None
    return v


def write_json(path: Path, obj) -> None:
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
