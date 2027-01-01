"""6節の値。入力は地点×概念の集合ID X と観測の有無 O。"""
import numpy as np
BINS = [0, 100, 200, 400, 800, 1e9]
NAMES = ([f'a_share_{b}' for b in ('0_100','100_200','200_400','400_800','800up')] + ['b_tokyo','b_tokyo_z','b_tokyo_rank','b_kyoto','b_kyoto_z','b_kyoto_rank','b_sd','b_maxz'] +
         ['c_mean','c_q10','c_q25','c_q50','c_q75','c_q90'] + ['d_frac','d_ncomp','d_tokyo','d_kyoto','d_tokyo_ex','d_kyoto_ex'] + ['e_all','e_near','e_far'] + ['f_var_sets','f_mean_top','f_var_top'])
def gabriel(D):
    """ガブリエルグラフ: 2地点を直径とする円の中に他の地点がなければ隣とする。"""
    n = len(D); A = np.zeros((n, n), bool); D2 = D**2
    for i in range(n):
        for j in range(i+1, n):
            k = np.ones(n, bool); k[[i, j]] = False
            A[i, j] = A[j, i] = not (D2[i, k]+D2[j, k] < D2[i, j]).any()
    return A
def far_set(D, s, m):
    idx = [s]
    while len(idx) < m: idx.append(int(np.argmax(D[:, idx].min(1))))
    return idx
class Feat:
    def __init__(s, W):
        s.W = W; D = W.D; s.iu = np.triu_indices(W.n, 1); s.dv = D[s.iu]; s.bin = np.digitize(s.dv, BINS)-1; s.A = gabriel(D) | np.eye(W.n, dtype=bool)
        x = np.log(s.dv+10); s.G = np.stack([np.ones_like(x), x, x**2], 1); s.pinv = np.linalg.pinv(s.G)
        st = range(0, W.n, 4); s.near = [list(np.argsort(D[i], kind='stable')[:12]) for i in st]; s.far = [far_set(D, i, 12) for i in st]
    def excess(s, X):
        """各地点の、距離で説明した残りの共有の平均。"""
        O = s.W.O; both = (O[:, None] & O[None]).sum(2); same = ((X[:, None] == X[None]) & O[:, None] & O[None]).sum(2)
        p = same[s.iu]/both[s.iu]; res = p-s.G @ (s.pinv @ p); R = np.zeros_like(s.W.D); R[s.iu] = res; R += R.T; return p, R.sum(1)/(s.W.n-1)
    def incompat(s, M, OO, con, sites):
        """列の組のうち、00・01・10・11がすべて出る割合（別の概念の、両方の値が2地点以上に割れる列だけ）。"""
        m = M[sites]; o = OO[sites]; n1 = (m & o).sum(0); n0 = (~m & o).sum(0); k = (n1 >= 2) & (n0 >= 2)
        if k.sum() < 2: return 0.0
        a = (m & o)[:, k].astype(np.float32); b = (~m & o)[:, k].astype(np.float32); c = con[k]
        four = (a.T @ a > 0) & (a.T @ b > 0) & (b.T @ a > 0) & (b.T @ b > 0); dif = c[:, None] != c[None]
        return float(four[dif].mean()) if dif.any() else 0.0
    def __call__(s, X):
        W = s.W; O = W.O; f = []; p, E = s.excess(X)
        f += [p[s.bin == b].mean() for b in range(5)]
        t, k = W.li['Tokyo'], W.li['Kyoto']; sd = E.std()
        for i in (t, k): f += [E[i], (E[i]-E.mean())/sd, int((E > E[i]).sum())+1]
        f += [sd, (E.max()-E.mean())/sd]
        cols, con, base, top, ns = [], [], [], [], []
        for c in range(W.nc):
            o = O[:, c]; u, n = np.unique(X[o, c], return_counts=True); ns.append(len(u)); top.append(n.max()/n.sum()); i = np.nonzero(o)[0]
            base.append(W.D[np.ix_(i, i)].sum()/(len(i)*(len(i)-1)))
            for q in u: cols.append((X[:, c] == q) & o); con.append(c)
        M = np.array(cols).T; con = np.array(con); base = np.array(base); OO = O[:, con]; sz = M.sum(0); nob = OO.sum(0)
        use = (sz >= 2) & (sz < nob); Mu = M[:, use]; z = sz[use]; cu = con[use]; Mf = Mu.astype(float)
        r = np.einsum('ij,ij->j', Mf, W.D @ Mf)/(z*(z-1))/base[cu]
        f += [r.mean()]+list(np.quantile(r, [.1, .25, .5, .75, .9]))
        V = Mu | ~OO[:, use]; lab = np.where(V, np.arange(W.n)[:, None], 999)   # 欠測の地点は通り抜けられる
        nb = [np.nonzero(a)[0] for a in s.A]
        while True:
            new = np.stack([lab[q].min(0) for q in nb]); new = np.where(V, new, 999)
            if (new == lab).all(): break
            lab = new
        nco = np.array([len(np.unique(lab[Mu[:, j], j])) for j in range(Mu.shape[1])]); dis = nco > 1; ex = z/nob[use]
        f += [dis.mean(), nco.mean()]
        ht = [Mu[i, dis].mean() if dis.any() else 0.0 for i in (t, k)]; f += ht+[h-(ex[dis].mean() if dis.any() else 0.0) for h in ht]
        f += [s.incompat(M, OO, con, list(range(W.n))), np.mean([s.incompat(M, OO, con, q) for q in s.near]), np.mean([s.incompat(M, OO, con, q) for q in s.far])]
        f += [np.var(ns), np.mean(top), np.var(top)]
        return np.array(f, float)
