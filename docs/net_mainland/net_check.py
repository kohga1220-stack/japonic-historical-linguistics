"""別の書き方での照合。evolve() と6節の31個の値を、numpyの配列計算を使わず1つずつのループで書き直し、差の最大を出す。使い方: python3 net_check.py <obs_concept_matrix.csv>"""
import sys, os, math, random
from itertools import combinations
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from net_gen import Sites, COMBOS, sample, evolve
from net_feat import Feat, NAMES
def evolve2(W, P, rate):
    T = P['T']; par = [int(x) for x in T['par']]; h = [float(x) for x in T['h']]; nn = len(par); mid = P['variant'] == 'V1'; out = []
    cut = list(T['cut']) if mid else []
    def cont(x, c):
        def n(x): return [x[int(P['srcN'][i, c])] if P['mN'][i, c] else x[i] for i in range(len(x))]
        def hh(x): return [x[P['hubi']] if P['mH'][i, c] else x[i] for i in range(len(x))]
        return n(hh(x)) if P['Hfirst'] else hh(n(x))
    for c in range(W.nc):
        memo = {0: 0}
        def state(i):
            if i in memo: return memo[i]
            p = 1-math.exp(-rate*(h[par[i]]-h[i])*float(P['gam'][c])); r = i if P['uev'][i, c] < p else state(par[i]); memo[i] = r; return r
        if mid:
            new = cont([state(i) for i in cut], c); memo.update(dict(zip(cut, new)))
            keep = {i: memo[i] for i in cut}; memo.clear(); memo.update(keep); memo.setdefault(0, 0)
        x = [state(int(t)) for t in T['tip']]
        if not mid: x = cont(x, c)
        if P['mV4'][c]: x[W.li['Tokyo']] = x[W.li['Kyoto']]
        if P['uC'][c] < P['e']:
            k = sorted({x[i] for i in range(W.n) if W.O[i, c]}); n = len(k)
            if n >= 2 and P['uCtype'][c] < .5:
                a = k[int(P['uCa'][c]*n)]; rest = [q for q in k if q != a]; b = rest[int(P['uCb'][c]*(n-1))]; x = [a if q == b else q for q in x]
            else:
                a = k[int(P['uCa'][c]*n)]; x = [nn if q == a and P['uCs'][i, c] < P['qC'][c] else q for i, q in enumerate(x)]
        out.append(x)
    return [[out[c][i] for c in range(W.nc)] for i in range(W.n)]
def quant(v, q):
    v = sorted(v); p = (len(v)-1)*q; i = int(p); return v[i]+(p-i)*(v[min(i+1, len(v)-1)]-v[i])
def solve3(A, b):
    A = [r[:]+[y] for r, y in zip(A, b)]
    for i in range(3):
        m = max(range(i, 3), key=lambda r: abs(A[r][i])); A[i], A[m] = A[m], A[i]
        for r in range(3):
            if r != i: f = A[r][i]/A[i][i]; A[r] = [x-f*y for x, y in zip(A[r], A[i])]
    return [A[i][3]/A[i][i] for i in range(3)]
mean = lambda v: sum(v)/len(v)
var = lambda v: mean([(x-mean(v))**2 for x in v])
def feat2(W, X):
    n, D = W.n, [[float(x) for x in r] for r in W.D]; O = W.O.tolist(); prs = list(combinations(range(n), 2)); p = {}
    for i, j in prs:
        b = [c for c in range(W.nc) if O[i][c] and O[j][c]]; p[i, j] = sum(X[i][c] == X[j][c] for c in b)/len(b)
    f = []; ed = [0, 100, 200, 400, 800, 1e9]
    for a, b in zip(ed, ed[1:]): f.append(mean([p[q] for q in prs if a <= D[q[0]][q[1]] < b]))
    g = {q: (1.0, math.log(D[q[0]][q[1]]+10)) for q in prs}; c0 = mean([v[1] for v in g.values()])   # 中心化して正規方程式を解く
    B = {q: (1.0, v[1]-c0, (v[1]-c0)**2) for q, v in g.items()}; be = solve3([[sum(B[q][a]*B[q][b] for q in prs) for b in range(3)] for a in range(3)], [sum(B[q][a]*p[q] for q in prs) for a in range(3)])
    E = [0.0]*n
    for q in prs:
        r = p[q]-sum(a*b for a, b in zip(be, B[q])); E[q[0]] += r/(n-1); E[q[1]] += r/(n-1)
    sd = math.sqrt(var(E)); T, K = W.li['Tokyo'], W.li['Kyoto']
    for i in (T, K): f += [E[i], (E[i]-mean(E))/sd, 1+sum(x > E[i] for x in E)]
    f += [sd, (max(E)-mean(E))/sd]
    adj = {i: set() for i in range(n)}
    for i, j in prs:
        if all(D[i][k]**2+D[j][k]**2 >= D[i][j]**2 for k in range(n) if k not in (i, j)): adj[i].add(j); adj[j].add(i)
    ns, top, ratio, ncomp, dis, allc = [], [], [], [], [], []
    for c in range(W.nc):
        ob = [i for i in range(n) if O[i][c]]; sets = {}
        for i in ob: sets.setdefault(X[i][c], []).append(i)
        ns.append(len(sets)); top.append(max(map(len, sets.values()))/len(ob)); base = mean([D[i][j] for i, j in combinations(ob, 2)])
        for m in sets.values():
            allc.append((c, set(m), set(ob)-set(m)))
            if len(m) < 2 or len(m) == len(ob): continue
            ratio.append(mean([D[i][j] for i, j in combinations(m, 2)])/base); ok = set(m) | {i for i in range(n) if not O[i][c]}; left = set(m); k = 0
            while left:
                k += 1; st = [left.pop()]; seen = set(st)
                while st:
                    for y in adj[st.pop()]:
                        if y in ok and y not in seen: seen.add(y); st.append(y)
                left -= seen
            ncomp.append(k)
            if k > 1: dis.append((set(m), len(m)/len(ob)))
    f += [mean(ratio)]+[quant(ratio, q) for q in (.1, .25, .5, .75, .9)]+[len(dis)/len(ncomp), mean(ncomp)]
    ht = [mean([i in m for m, _ in dis]) if dis else 0.0 for i in (T, K)]; ex = mean([e for _, e in dis]) if dis else 0.0; f += ht+[x-ex for x in ht]
    def inc(S):
        S = set(S); L = [(c, a & S, b & S) for c, a, b in allc]; L = [x for x in L if len(x[1]) >= 2 and len(x[2]) >= 2]; t = y = 0
        for (c, a, b), (d, u, v) in combinations(L, 2):
            if c != d: t += 1; y += bool(a & u) and bool(a & v) and bool(b & u) and bool(b & v)
        return y/t if t else 0.0
    f.append(inc(range(n))); near, far = [], []
    for s in range(0, n, 4):
        near.append(inc(sorted(range(n), key=lambda j: (D[s][j], j))[:12])); S = [s]
        while len(S) < 12: S.append(max(range(n), key=lambda j: (min(D[j][k] for k in S), -j)))
        far.append(inc(S))
    return f+[mean(near), mean(far), var(ns), mean(top), var(top)]
if __name__ == '__main__':
    W = Sites(sys.argv[1]); F = Feat(W); worst = [0.0]*len(NAMES); ne = 0; cnt = 0
    for v, k in ((None, 50), ('V1', 8), ('V2', 8), ('V3', 8), ('V4', 8)):
        for i in range(k):
            X, P, _ = sample(W, COMBOS[i % 8], [2027020108, [None, 'V1', 'V2', 'V3', 'V4'].index(v), i], i % 2 == 1, v); X2 = evolve2(W, P, P['rate']); ne += int((X != np.array(X2)).sum())
            a = F(X); b = feat2(W, X.tolist()); worst = [max(w, abs(x-y)) for w, x, y in zip(worst, a, b)]; cnt += 1
    print('sims', cnt, 'state mismatches', ne, 'max abs diff', max(worst), NAMES[worst.index(max(worst))])
