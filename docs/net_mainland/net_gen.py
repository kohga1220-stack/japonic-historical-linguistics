"""網の問い 段1の生成器。実データからは、欠測の有無だけを読む（語形の集合の値は返さない）。
乱数は draw() で先に全部引き、evolve() は引いた値だけで決まる。net_check.py が evolve() を別の書き方で照合する。"""
import csv, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
COORDS = os.path.join(HERE, '..', 'g3_tokyo_layer', 'inputs', 'coords.csv')
NOT_MAIN = {'Naze','Okinawa','Hirara','Ikema','Irafu','Tarama','Ishigaki','Taketomi','Hateruma','Yonaguni','OldJapanese','MiddleJapanese','Hachijyo'}
KMIN = dict(N=0.3, H=0.2, C=0.05); KMAX = dict(N=0.9, H=0.6, C=0.2)
WIN_D = (0.189, 0.249); WIN_S = (1.754, 2.154)
COMBOS = [(n, h, c) for n in (0, 1) for h in (0, 1) for c in (0, 1)]
def km(la, lo, la2, lo2):
    la, lo, la2, lo2 = map(np.radians, (la, lo, la2, lo2))
    return 2*6371*np.arcsin(np.sqrt(np.sin((la-la2)/2)**2 + np.cos(la)*np.cos(la2)*np.sin((lo-lo2)/2)**2))
class Sites:
    def __init__(s, obs_csv):
        rows = list(csv.reader(open(obs_csv))); rows = [r for r in rows[1:] if r[0] not in NOT_MAIN]
        s.names = [r[0] for r in rows]; s.li = {n: i for i, n in enumerate(s.names)}
        O = np.array([[v != '?' and not all(x.startswith('M:') for x in v.split('|')) for v in r[1:]] for r in rows])
        s.O = O[:, O.any(0)]; s.nc = s.O.shape[1]; s.n = len(s.names)
        co = {r['Language_ID']: (float(r['Latitude']), float(r['Longitude'])) for r in csv.DictReader(open(COORDS))}
        s.lat = np.array([co[n][0] for n in s.names]); s.lon = np.array([co[n][1] for n in s.names])
        s.D = km(s.lat[:, None], s.lon[:, None], s.lat[None], s.lon[None])
def make_tree(W, geo, Dt, g, rng):
    """節の番号: 0=根、親が子より先。末端は tip[i]。高さは根が1。geo なら近いまとまりほど先に合わさる。"""
    cl = [([i], None) for i in range(W.n)]; h = 0.0; raw = [(0.0, [], [i]) for i in range(W.n)]; ids = list(range(W.n))
    while len(ids) > 1:
        k = len(ids); h += rng.exponential(1.0)/k
        la = np.array([W.lat[raw[i][2]].mean() for i in ids]); lo = np.array([W.lon[raw[i][2]].mean() for i in ids])
        iu, ju = np.triu_indices(k, 1)
        if geo: d = km(la[iu], lo[iu], la[ju], lo[ju]); p = np.exp(-(d-d.min())/Dt); q = rng.choice(len(iu), p=p/p.sum())
        else: q = rng.integers(len(iu))
        a, b = ids[iu[q]], ids[ju[q]]; raw.append((h, [a, b], raw[a][2]+raw[b][2])); ids = [i for i in ids if i not in (a, b)] + [len(raw)-1]
    top = len(raw)-1; order = []; st = [(top, -1)]; par = []; ht = []; memb = []; tip = np.zeros(W.n, int)
    while st:
        i, p = st.pop(); me = len(order); order.append(i); par.append(p); ht.append((raw[i][0]/h)**g); memb.append(raw[i][2])
        if i < W.n: tip[i] = me
        for c in raw[i][1]: st.append((c, me))
    return dict(par=np.array(par), h=np.array(ht), memb=memb, tip=tip)
def cut_tree(T, hc):
    """高さ hc をまたぐ枝に節を入れる。返り値の cut は入れた節の番号。"""
    par, h, memb, new, cut = [], [], [], {}, []
    for i in range(len(T['par'])):
        p = T['par'][i]
        if p >= 0 and T['h'][i] < hc < T['h'][p]:
            par.append(new[p]); h.append(hc); memb.append(T['memb'][i]); cut.append(len(par)-1); q = len(par)-1
        else: q = new[p] if p >= 0 else -1
        par.append(q); h.append(T['h'][i]); memb.append(T['memb'][i]); new[i] = len(par)-1
    return dict(par=np.array(par), h=np.array(h), memb=memb, tip=np.array([new[t] for t in T['tip']]), cut=cut)
def beta_by_concept(mean, rng, m):
    phi = np.exp(rng.uniform(np.log(2), np.log(50))); return rng.beta(mean*phi, (1-mean)*phi, m)
def copy_probs(D, D0):
    w = np.exp(-D/D0); np.fill_diagonal(w, 0); return w/w.sum(1, keepdims=True)
def draw(W, combo, rng, at_min=False, variant=None):
    """variant: None, 'V1'接触と中心の影響が樹の途中, 'V2'写す単位が5概念のまとまり, 'V3'中心が福岡, 'V4'東京だけが京都の形に替わる"""
    u = lambda k: KMIN[k] if at_min else rng.uniform(KMIN[k], KMAX[k])
    lu = lambda a, b: float(np.exp(rng.uniform(np.log(a), np.log(b))))
    P = dict(kN=u('N') if combo[0] else 0.0, kH=u('H') if combo[1] else 0.0, e=u('C') if combo[2] else 0.0, variant=variant)
    P['geo'] = bool(rng.integers(2)); P['T'] = make_tree(W, P['geo'], lu(50, 200), lu(0.5, 2), rng); P['hub'] = ['Tokyo', 'Kyoto'][rng.integers(2)]
    if variant == 'V3': P['hub'] = 'Fukuoka'
    nc = W.nc; lat, lon = W.lat, W.lon; hubi = W.li[P['hub']]
    if variant == 'V1':
        hc = rng.uniform(0.2, 0.6); T = P['T'] = cut_tree(P['T'], hc); m = len(T['cut'])
        lat = np.array([W.lat[T['memb'][i]].mean() for i in T['cut']]); lon = np.array([W.lon[T['memb'][i]].mean() for i in T['cut']])
        hubi = [j for j, i in enumerate(T['cut']) if hubi in T['memb'][i]][0]
    else: m = W.n
    D = km(lat[:, None], lon[:, None], lat[None], lon[None]); alpha = lu(0.4, 2.0)
    P['gam'] = rng.gamma(alpha, 1/alpha, nc); P['uev'] = rng.random((len(P['T']['par']), nc))
    unit = np.arange(nc)
    if variant == 'V2': unit = rng.permutation(nc)//5
    nu = unit.max()+1
    P['D0'] = lu(50, 400); w = copy_probs(D, P['D0']); pn = beta_by_concept(P['kN'], rng, nu) if P['kN'] else np.zeros(nu)
    P['mN'] = (rng.random((m, nu)) < pn)[:, unit]; P['srcN'] = np.stack([rng.choice(m, nu, p=w[i]) for i in range(m)])[:, unit]
    P['flat'] = bool(rng.integers(2)); L = lu(200, 1000); r = np.ones(m) if P['flat'] else np.exp(-D[hubi]/L)
    o = np.arange(m) != hubi; r = r/r[o].mean(); r[hubi] = 0
    ph = beta_by_concept(P['kH'], rng, nu) if P['kH'] else np.zeros(nu)
    P['mH'] = (rng.random((m, nu)) < np.minimum(r[:, None]*ph, 0.95))[:, unit]; P['hubi'] = hubi; P['Hfirst'] = bool(rng.integers(2))
    P['uC'] = rng.random(nc); P['uCtype'] = rng.random(nc); P['uCa'] = rng.random(nc); P['uCb'] = rng.random(nc); P['qC'] = rng.uniform(0.05, 0.5, nc); P['uCs'] = rng.random((W.n, nc))
    P['mV4'] = rng.random(nc) < 0.526 if variant == 'V4' else np.zeros(nc, bool)
    P['target'] = rng.uniform(*WIN_D); return P
def contact(X, P):
    def N(X):
        return np.where(P['mN'], X[P['srcN'], np.arange(X.shape[1])], X)
    def H(X): return np.where(P['mH'], X[P['hubi']][None], X)
    return N(H(X)) if P['Hfirst'] else H(N(X))
def evolve(W, P, rate):
    """地点×概念の集合ID（概念の中でだけ意味を持つ）。"""
    T = P['T']; par = T['par']; bl = np.where(par >= 0, T['h'][par]-T['h'], 0); nn = len(par)
    ev = P['uev'] < -np.expm1(-rate*bl[:, None]*P['gam']); S = np.zeros((nn, W.nc), np.int64)
    early = P['variant'] == 'V1'
    cutset = set(T['cut']) if early else set()
    if early:
        hc = T['h'][T['cut'][0]]
        for i in range(1, nn):
            if T['h'][i] >= hc: S[i] = np.where(ev[i], i, S[par[i]])
        S[T['cut']] = contact(S[T['cut']], P)
    for i in range(1, nn):
        if early and T['h'][i] >= hc: continue
        S[i] = np.where(ev[i], i, S[par[i]])
    X = S[T['tip']]
    if not early: X = contact(X, P)
    X[W.li['Tokyo'], P['mV4']] = X[W.li['Kyoto'], P['mV4']]
    for c in np.nonzero(P['uC'] < P['e'])[0]:   # C: 観測された集合の2つを合わせるか、1つを割る
        k = np.unique(X[W.O[:, c], c]); n = len(k)
        if n >= 2 and P['uCtype'][c] < 0.5:
            a = int(P['uCa'][c]*n); b = int(P['uCb'][c]*(n-1)); b += b >= a; X[X[:, c] == k[b], c] = k[a]
        else:
            a = int(P['uCa'][c]*n); X[(X[:, c] == k[a]) & (P['uCs'][:, c] < P['qC'][c]), c] = nn
    return X
def pair_counts(X, O):
    both = (O[:, None] & O[None]).sum(2); same = ((X[:, None] == X[None]) & O[:, None] & O[None]).sum(2); return same, both
def seen(W, X):
    """平均距離（二値の列の 1−共有÷和集合）と、概念あたりの集合の数。"""
    s, b = pair_counts(X, W.O); iu = np.triu_indices(W.n, 1); s, b = s[iu], b[iu]; d = 1-s/(2*b-s)
    sets = [len(np.unique(X[W.O[:, c], c])) for c in range(W.nc)]; return float(d.mean()), float(np.mean(sets))
def one_try(W, P):
    """平均距離が目標に来る率を二分法で探し、両方の窓に入れば X を返す。"""
    lo, hi = -6.0, 5.0
    for _ in range(14):
        x = (lo+hi)/2; X = evolve(W, P, np.exp(x)); s, b = pair_counts(X, W.O); iu = np.triu_indices(W.n, 1); d = (1-s[iu]/(2*b[iu]-s[iu])).mean()
        if abs(d-P['target']) < 0.002: break
        if d < P['target']: lo = x
        else: hi = x
    d, k = seen(W, X); ok = WIN_D[0] <= d <= WIN_D[1] and WIN_S[0] <= k <= WIN_S[1]
    return (X if ok else None), dict(rate=float(np.exp(x)), d=d, sets=k)
def sample(W, combo, seed, at_min=False, variant=None, max_try=400):
    """条件に合うまで引き直す。返り値: X、パラメータ、試した回数。"""
    for t, ss in enumerate(np.random.SeedSequence(seed).spawn(max_try), 1):
        P = draw(W, combo, np.random.default_rng(ss), at_min, variant); X, info = one_try(W, P)
        if X is not None: P.update(info); return X, P, t
    return None, None, max_try
