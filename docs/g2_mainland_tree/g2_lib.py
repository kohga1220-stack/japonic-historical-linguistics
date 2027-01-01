"""G2 の共通部品：データ、鎖の読み込み、収束の量、Delta、SDollo の事後予測。距離と Delta は S1 の K5（ppc_k5.py）と同じ定義。"""
import re, itertools, numpy as np
RY = ['Naze','Okinawa','Hirara','Ikema','Irafu','Tarama','Ishigaki','Taketomi','Hateruma','Yonaguni']; HIST = ['OldJapanese','MiddleJapanese']
def xml_matrix(xml):
    s = dict(re.findall(r'taxon="([^"]+)" totalcount="2" value="([^"]+)"', open(xml).read())); L = sorted(s)
    return L, np.array([[{'0':0,'1':1,'?':-1}[c] for c in s[l]] for l in L], np.int8)
def subset(L, X, which):
    keep = [i for i, l in enumerate(L) if l not in HIST and (which == 'modern57' or (l not in RY and l != 'Hachijyo'))]
    Y = X[keep]; return [L[i] for i in keep], Y[:, (Y == 1).any(0)]
def write_data(path, X):
    ch = np.array(['?','0','1']); open(path, 'w').write(f'{X.shape[0]} {X.shape[1]}\n' + '\n'.join(''.join(ch[r+1]) for r in X) + '\n')
def read_chain(path, bf=0.25):
    rows = [l.rstrip('\n').split('\t') for l in open(path)][1:]; rows = rows[int(len(rows)*bf):]
    num = np.array([[float(x) for x in r[:5]] for r in rows]); tr = [[(int(a), float(b)) for a, b in (t.split(':') for t in r[5].split(','))] for r in rows]
    return num, tr
def ess(x):
    x = x - x.mean(); n = len(x); v = (x*x).mean()
    if v == 0: return 0.0
    f = np.fft.rfft(x, 2*n); ac = np.fft.irfft(f*np.conj(f))[:n]/(v*n); k = np.nonzero(ac < 0)[0]; k = k[0] if len(k) else n
    return float(n/(1 + 2*ac[1:k].sum()))
def psrf(ch):
    n = min(map(len, ch)); c = np.array([x[:n] for x in ch]); W = c.var(1, ddof=1).mean(); B = n*c.mean(1).var(ddof=1)
    return float(np.sqrt(((n-1)/n*W + B/n)/W))
def clades(tr, n):
    N = 2*n-1; m = [1 << i for i in range(n)] + [0]*(n-1)
    for i in sorted(range(N), key=lambda i: tr[i][1]):
        if tr[i][0] >= 0: m[tr[i][0]] |= m[i]
    return frozenset(m[n:])
def asdsf(chs, n, thr=0.10):
    fr = []
    for c in chs:
        d = {}
        for t in c:
            for k in clades(t, n): d[k] = d.get(k, 0) + 1
        fr.append({k: v/len(c) for k, v in d.items()})
    ks = [k for k in set().union(*fr) if max(f.get(k, 0) for f in fr) >= thr]
    sd = [np.std([f.get(k, 0) for f in fr], ddof=1) for k in ks]; return float(np.mean(sd)), float(np.max(sd)), len(ks)
_q = {}
def delta(X, sub=None):
    X = X if sub is None else X[sub]; n = len(X)
    if n not in _q: _q[n] = np.array(list(itertools.combinations(range(n), 4))).T
    o = (X >= 0).astype(np.float32); one = (X == 1).astype(np.float32); it = one @ one.T; u = one @ o.T + o @ one.T - it
    with np.errstate(invalid='ignore', divide='ignore'): D = np.where(u > 0, 1 - it/u, 0.0)
    a, b, c, d = _q[n]; s = np.stack([D[a,b]+D[c,d], D[a,c]+D[b,d], D[a,d]+D[b,c]]); hi = s.max(0); lo = s.min(0); mid = s.sum(0) - hi - lo
    den = hi - lo; ok = den > 1e-6; iu = np.triu_indices(n, 1); single = (X == 1).sum(0) == 1
    return dict(delta=float(((hi-mid)[ok]/den[ok]).mean()), meandist=float(D[iu].mean()), singletons=int(single.sum()))
def sim_sdollo(tr, MISS, ncol, rng):
    """SDollo（mu=1、根に平衡分）で ncol 列を作り、観測の列の欠測を復元抽出して重ねる。1 が残る列だけを数える。"""
    N = len(tr); n = (N+1)//2; par = np.array([p for p, _ in tr]); h = np.array([x for _, x in tr]); root = int(np.nonzero(par < 0)[0][0])
    L = np.where(par >= 0, h[par] - h, 0.0); w = np.where(np.arange(N) == root, 1.0, L); order = sorted(range(N), key=lambda i: -h[i]); out = []; got = 0
    while got < ncol:
        B = 3000; br = rng.choice(N, B, p=w/w.sum()); a = np.zeros((N, B), bool); a[br, np.arange(B)] = rng.random(B) < np.exp(-rng.random(B)*L[br])
        for v in order:
            if par[v] >= 0: a[v] |= a[par[v]] & (rng.random(B) < np.exp(-L[v]))
        X = a[:n].astype(np.int8); X[MISS[:, rng.integers(0, MISS.shape[1], B)]] = -1; X = X[:, (X == 1).any(0)]; out.append(X); got += X.shape[1]
    return np.concatenate(out, 1)[:, :ncol]
def ppc(X, pool, nsim, rng, sub=None):
    obs = delta(X, sub); MISS = X < 0; S = []
    for i in rng.choice(len(pool), nsim, replace=len(pool) < nsim):
        Y = sim_sdollo(pool[i], MISS, X.shape[1], rng); S.append(delta(Y, sub))
    r = {}
    for k, v in obs.items():
        x = np.array([s[k] for s in S], float); r[k] = dict(obs=v, sim_q025=float(np.quantile(x, .025)), sim_median=float(np.median(x)), sim_q975=float(np.quantile(x, .975)), p=float((x < v).mean() + .5*(x == v).mean()))
    return r
