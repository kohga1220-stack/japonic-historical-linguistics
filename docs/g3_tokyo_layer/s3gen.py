"""S3 偏り再現の生成器（Duet 参照実装、2026-12-15）。
概念ごとの置換過程（無限対立遺伝子、1 地点 1 概念 1 同源集合）を真の樹の上で走らせ、文献語の偏り B1〜B3 を加え、
観測データと同じ欠測（概念単位の ? とマスク 16 セル）を重ね、phase3_common.presence_matrix と同じ規則で二値化する。
年代は真の樹のシナリオ値で、主張ではない。"""
import sys, os, re, json
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from s3tree import parse_newick, nodes, set_heights, N
RY = ['Naze','Okinawa','Hirara','Ikema','Irafu','Tarama','Ishigaki','Taketomi','Hateruma','Yonaguni']
HIST = ['OldJapanese','MiddleJapanese']
W_ARCH = 500.0  # B1 の古形の時間幅（年）。固定。
class Truth:
    def __init__(self, nwk, langs):
        r = parse_newick(open(nwk).read()); mod = {n.name for n in nodes(r) if not n.ch} - set(HIST); set_heights(r, mod)
        # B1 用に、上代語・中世語の系統上の高さ h_tip + W に節を入れる
        self.virt = {}
        for L in HIST:
            tip = [n for n in nodes(r) if n.name == L][0]; h = tip.h + W_ARCH; c = tip
            while not (c.par.h > h >= c.h): c = c.par
            if abs(c.h - h) < 1e-9: self.virt[L] = c; continue
            p = c.par; m = N(); m.h = h; m.par = p; p.ch[p.ch.index(c)] = m; m.ch = [c]; c.par = m; self.virt[L] = m
        self.ns = []; st = [r]
        while st:
            n = st.pop(); self.ns.append(n); st.extend(n.ch)   # 前順
        self.idx = {id(n): i for i, n in enumerate(self.ns)}
        self.par = np.array([self.idx[id(n.par)] if n.par is not None else -1 for n in self.ns])
        self.bl = np.array([(n.par.h - n.h) if n.par is not None else 0.0 for n in self.ns])
        self.tip = {n.name: self.idx[id(n)] for n in self.ns if not n.ch}
        self.vi = {L: self.idx[id(v)] for L, v in self.virt.items()}
        self.langs = langs; self.tipidx = np.array([self.tip[l] for l in langs])
def simulate_states(T, nconc, r, alpha, rng):
    """各節×概念の同源集合 ID。根は全概念 ID 0。"""
    g = rng.gamma(alpha, 1.0/alpha, nconc) if alpha < 1e6 else np.ones(nconc)
    S = np.zeros((len(T.ns), nconc), np.int64); nxt = 1
    for i in range(1, len(T.ns)):
        p = T.par[i]; ev = rng.random(nconc) < -np.expm1(-r * g * T.bl[i])
        S[i] = S[p]; k = int(ev.sum())
        if k: S[i, ev] = np.arange(nxt, nxt + k); nxt += k
    return S
D0_KM = 200.0  # 接触の距離減衰の尺度（km）。固定。
def contact_weights(langs, coords_csv):
    """本土 46 どうしの接触の相手の重み exp(-距離/D0)（自分は 0）。"""
    import pandas as pd
    co = pd.read_csv(coords_csv).set_index("Language_ID"); ML = [l for l in langs if l not in RY + HIST + ['Hachijyo']]
    la = np.radians(co.loc[ML, "Latitude"].astype(float).to_numpy()); lo = np.radians(co.loc[ML, "Longitude"].astype(float).to_numpy())
    d = 2*6371*np.arcsin(np.sqrt(np.sin((la[:,None]-la[None,:])/2)**2 + np.cos(la[:,None])*np.cos(la[None,:])*np.sin((lo[:,None]-lo[None,:])/2)**2))
    w = np.exp(-d / D0_KM); np.fill_diagonal(w, 0.0); w /= w.sum(1, keepdims=True); return ML, w
def apply_contact(X, kappa, rng, langs, CW):
    """F4（対照）: 本土 46 の各地点・各概念が確率 kappa で、距離で重みづけた別の本土地点の（接触前の）状態を写す。"""
    if kappa <= 0: return X
    ML, w = CW; li = {l: i for i, l in enumerate(langs)}; idx = np.array([li[l] for l in ML]); X0 = X[idx].copy(); nc = X.shape[1]
    for a, i in enumerate(idx):
        m = rng.random(nc) < kappa
        if m.any():
            src = rng.choice(len(idx), size=int(m.sum()), p=w[a]); X[i, m] = X0[src, np.nonzero(m)[0]]
    return X
def apply_bias(T, S, rho1, rho2, rho3, rng, langs, lam=0.0, kappa=0.0, CW=None):
    """S: 節×概念。返り値: 地点×概念（langs 順）の記録された状態。
    順序: F4 接触（現代の本土 46 だけ）→ B1 古形 → B4 文体語彙 → B2 文献の継承 → B3 標準語。"""
    X = S[T.tipidx].copy(); li = {l: i for i, l in enumerate(langs)}; nc = S.shape[1]
    X = apply_contact(X, kappa, rng, langs, CW)
    for L in HIST:   # B1 古形の残存: 確率 rho1 で W 年前の自系統の状態を記録
        m = rng.random(nc) < rho1; X[li[L], m] = S[T.vi[L], m]
    nxt = int(max(S.max(), X.max())) + 1
    for L in HIST:   # B4 文体語彙: 確率 lam で話し言葉の系統にない新しい集合を記録
        m = rng.random(nc) < lam; k = int(m.sum()); X[li[L], m] = np.arange(nxt, nxt + k); nxt += k
    m = rng.random(nc) < rho2   # B2 文献の継承: 確率 rho2 で中世語が上代語の（記録された）状態を写す
    X[li['MiddleJapanese'], m] = X[li['OldJapanese'], m]
    for l in ('Tokyo', 'Hokkaido'):   # B3 標準語の影響: 東京・北海道だけが確率 rho3 で中世語の記録状態を写す
        m = rng.random(nc) < rho3; X[li[l], m] = X[li['MiddleJapanese'], m]
    return X
def observe_and_code(X, OBSC):
    """OBSC: 地点×概念の観測表（'?'、'M:..' を含む）。'?' のセルは欠測、マスクのセル（自分の集合が M:）は自分の集合の列だけ '?'。
    返り値: 列×地点の int8（1/0/-1）。どの地点にも 1 がない列は除く（AnyTipObservationProcess と同じ条件）。"""
    miss = OBSC.values == '?'
    masked = np.vectorize(lambda v: v != '?' and all(x.startswith('M:') for x in v.split('|')))(OBSC.values)
    cols = []
    for c in range(X.shape[1]):
        x = X[:, c]; mc = miss[:, c]; mk = masked[:, c]
        for k in np.unique(x[~mc]):
            col = np.where(x == k, 1, 0).astype(np.int8); col[mc] = -1; col[mk & (x == k)] = -1
            if (col == 1).any(): cols.append(col)
    return np.array(cols, np.int8)
def to_strings(B, langs):
    ch = np.array(['?', '0', '1'])
    return {l: ''.join(ch[B[:, i] + 1]) for i, l in enumerate(langs)}
def stats(B, langs):
    """B: 列×地点。K5 と同じ二値の距離（両方観測の列、1 − 共有の 1 ÷ どちらかが 1）と偏りの指標。"""
    li = {l: i for i, l in enumerate(langs)}; X = B.T
    o = (X >= 0).astype(np.float32); one = (X == 1).astype(np.float32)
    inter = one @ one.T; u = one @ o.T + o @ one.T - inter
    with np.errstate(invalid='ignore', divide='ignore'): D = np.where(u > 0, 1 - inter / u, 0.0)
    ML = [li[l] for l in langs if l not in RY + HIST + ['Hachijyo']]; RYi = [li[l] for l in RY]
    mod = [li[l] for l in langs if l not in HIST]
    onemod = (X[mod] == 1).any(0); oj = X[li['OldJapanese']] == 1; mj = X[li['MiddleJapanese']] == 1
    def mean_pairs(a, b=None):
        if b is None:
            iu = np.triu_indices(len(a), 1); return float(D[np.ix_(a, a)][iu].mean())
        return float(D[np.ix_(a, b)].mean())
    return {"n_cols": int(B.shape[0]),
            "G1_d_ML46_mean": mean_pairs(ML), "G2_sets_per_concept_ML46": None,
            "d_RY10_mean": mean_pairs(RYi), "d_ML_RY_mean": mean_pairs(ML, RYi),
            "A1_OJ_only": int((oj & ~onemod).sum()), "A2_MJ_only": int((mj & ~onemod).sum()), "A3_OJMJ_only": int((oj & mj & ~onemod).sum()),
            "A4_d_MJ_Tokyo": float(D[li['MiddleJapanese'], li['Tokyo']]), "A5_d_MJ_Kyoto": float(D[li['MiddleJapanese'], li['Kyoto']]),
            "A6_d_OJ_Kyoto": float(D[li['OldJapanese'], li['Kyoto']]), "A7_d_OJ_MJ": float(D[li['OldJapanese'], li['MiddleJapanese']]),
            "A8_d_OJ_ML46_mean": mean_pairs([li['OldJapanese']], ML), "A9_d_MJ_ML46_mean": mean_pairs([li['MiddleJapanese']], ML)}
def concept_spread(X, OBSC, langs):
    """本土 46 の概念あたりの異なる同源集合数の平均（欠測を除く）。G2。"""
    ML = [i for i, l in enumerate(langs) if l not in RY + HIST + ['Hachijyo']]; miss = OBSC.values == '?'
    return float(np.mean([len(np.unique(X[ML, c][~miss[ML, c]])) for c in range(X.shape[1]) if (~miss[ML, c]).any()]))
def load_obs(path):
    C = pd.read_csv(path, index_col=0, dtype=str, keep_default_na=False); return C
def obs_states(C):
    """観測表を状態の整数表にする（マスクの印は外す。複数集合のセルは最初の集合）。"""
    X = np.zeros(C.shape, np.int64); ids = {}
    for i in range(C.shape[0]):
        for j in range(C.shape[1]):
            v = C.iat[i, j]
            if v == '?': X[i, j] = -1; continue
            k = v.split('|')[0].replace('M:', ''); X[i, j] = ids.setdefault((j, k), len(ids))
    return X
