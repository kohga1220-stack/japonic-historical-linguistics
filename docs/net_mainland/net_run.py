"""段1の実行。使い方: python3 net_run.py <obs_concept_matrix.csv> <work> <gen|judge|score>
gen: 模擬を作って値を出す（試験用は正解を truth.json に分ける）。judge: 学習・校正し、正解を読まずに判定を書き、ハッシュを出す。score: 正解と照合し合否を出す。"""
import sys, os, json, hashlib
from multiprocessing import Pool
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from net_gen import Sites, sample, COMBOS, WIN_D, WIN_S
from net_feat import Feat, NAMES
S0 = 2027020101; KS = ['N', 'H', 'C']
SETS = {'train': (S0, 3000, False, None), 'calib': (S0+1, 500, False, None), 'test': (S0+2, 200, True, None),
        'V1': (S0+3, 100, True, 'V1'), 'V2': (S0+4, 100, True, 'V2'), 'V3': (S0+5, 100, True, 'V3'), 'V4': (S0+6, 100, True, 'V4')}
RF_SEED = S0+9; SHUF = S0+10; TESTS = ['test', 'V1', 'V2', 'V3', 'V4']
W = F = None
def init(obs):
    global W, F; W = Sites(obs); F = Feat(W)
def work(a):
    name, ci, i = a; seed, n, mn, var = SETS[name]; X, P, t = sample(W, COMBOS[ci], [seed, ci, i], mn, var)
    if X is None: return name, ci, i, None, None, t
    return name, ci, i, F(X), dict(kN=P['kN'], kH=P['kH'], e=P['e'], hub=P['hub'], flat=P['flat'], geo=P['geo'], D0=P['D0'], d=P['d'], sets=P['sets']), t
def gen(obs, out):
    log = {}; truth = {}
    with Pool(4, init, (obs,)) as pool:
        for name, (seed, n, mn, var) in SETS.items():
            r = pool.map(work, [(name, c, i) for c in range(8) for i in range(n)], chunksize=10)
            log[name] = {str(COMBOS[c]): dict(made=sum(x[3] is not None for x in r if x[1] == c), tries=sum(x[5] for x in r if x[1] == c)) for c in range(8)}
            for v in log[name].values(): v['rejected_share'] = 1-v['made']/v['tries']
            r = [x for x in r if x[3] is not None]
            if name in TESTS:
                p = np.random.default_rng([SHUF, TESTS.index(name)]).permutation(len(r)); r = [r[i] for i in p]
                truth[name] = [dict(combo=x[1], **x[4]) for x in r]; np.savez(f'{out}/{name}.npz', F=np.array([x[3] for x in r]))
            else: np.savez(f'{out}/{name}.npz', F=np.array([x[3] for x in r]), combo=np.array([x[1] for x in r]), meta=np.array([json.dumps(x[4]) for x in r]))
            print(name, len(r), flush=True)
    json.dump(log, open(f'{out}/acceptance.json', 'w'), indent=1); json.dump(truth, open(f'{out}/truth.json', 'w'))
def wq(x, w, q):
    o = np.argsort(x); c = np.cumsum(w[o])/w.sum(); return float(x[o][min(np.searchsorted(c, q), len(x)-1)])
def load(out, name):
    z = np.load(f'{out}/{name}.npz'); m = [json.loads(s) for s in z['meta']]; return z['F'], np.array(COMBOS)[z['combo']], z['combo'], m
def cells(m):
    f = lambda v, w: np.clip(((np.array(v)-w[0])/(w[1]-w[0])*3).astype(int), 0, 2)
    return f([x['d'] for x in m], WIN_D)*3+f([x['sets'] for x in m], WIN_S)
def cell_weight(m, combo, minimum):
    c = cells(m); n = np.zeros((9, 8), int); np.add.at(n, (c, combo), 1); ok = (n >= minimum).all(1); return np.where(ok[c], 1/np.maximum(n[c, combo], 1), 0), n
def judge(out):
    from sklearn.ensemble import RandomForestClassifier as RC, RandomForestRegressor as RR
    Xt, Yt, ct, mt = load(out, 'train'); Xc, Yc, cc, mc = load(out, 'calib'); wt, nt = cell_weight(mt, ct, 20); wcal, _ = cell_weight(mc, cc, 1); res = {}; ver = {}
    par = dict(n_estimators=500, min_samples_leaf=5, max_features='sqrt', n_jobs=4, random_state=RF_SEED); tests = {n: np.load(f'{out}/{n}.npz')['F'] for n in TESTS}
    two = lambda m: np.array([[x['d'], x['sets']] for x in m])
    for j, K in enumerate(KS):
        g = RC(**par).fit(two(mt), Yt[:, j]); pr = g.predict(two(mc)); y = Yc[:, j]; res[K] = dict(shortcut_balanced_accuracy=float((np.mean(pr[y == 1] == 1)+np.mean(pr[y == 0] == 0))/2))
        for tag, w, wc in (('main', np.ones(len(ct)), np.ones(len(cc))), ('weighted', wt, wcal)):
            k = w > 0; g = RC(**par).fit(Xt[k], Yt[k, j], sample_weight=w[k]); s = g.predict_proba(Xc)[:, 1]; kc = wc > 0
            hi = wq(s[(y == 0) & kc], wc[(y == 0) & kc], 0.97); lo = wq(s[(y == 1) & kc], wc[(y == 1) & kc], 0.03)
            res[K][tag] = dict(thr_yes=hi, thr_no=lo, top=[[NAMES[i], float(g.feature_importances_[i])] for i in np.argsort(-g.feature_importances_)[:6]])
            for n, X in tests.items():
                q = g.predict_proba(X)[:, 1]; yes = q > hi; no = q < lo; ver[f'{n}|{K}|{tag}'] = np.where(yes & ~no, 'yes', np.where(no & ~yes, 'no', 'undecided')).tolist()
        k = Yt[:, j] == 1; kc = y == 1; key = dict(N='kN', H='kH', C='e')[K]; a = np.array([m[key] for m in mt]); b = np.array([m[key] for m in mc])
        r = RR(**par).fit(Xt[k], a[k]); p = r.predict(Xc[kc]); res[K]['amount'] = dict(rmse=float(np.sqrt(np.mean((p-b[kc])**2))), sd=float(b[kc].std()), r=float(np.corrcoef(p, b[kc])[0, 1]))
    k = Yt[:, 1] == 1; h = np.array([m['hub'] for m in mt]); g = RC(**par).fit(Xt[k], h[k])
    for n in TESTS: ver[f'{n}|hub'] = g.predict(tests[n]).tolist()
    res['n_cell_combo'] = nt.tolist(); json.dump(res, open(f'{out}/model.json', 'w'), indent=1); json.dump(ver, open(f'{out}/verdicts.json', 'w'))
    print('verdicts sha256', hashlib.sha256(open(f'{out}/verdicts.json', 'rb').read()).hexdigest())
def score(out):
    ver = json.load(open(f'{out}/verdicts.json')); tr = json.load(open(f'{out}/truth.json')); mod = json.load(open(f'{out}/model.json')); R = {}
    co = {n: np.array([x['combo'] for x in tr[n]]) for n in TESTS}; Y = {n: np.array(COMBOS)[co[n]] for n in TESTS}; Y['V3'] = Y['V3'].copy(); Y['V3'][:, 1] = 0   # 福岡中心は「東京か京都の影響なし」
    Ft = np.load(f'{out}/test.npz')['F']; hub = np.array([x['hub'] for x in tr['test']]); hp = Y['test'][:, 1] == 1
    rk = np.where(hub == 'Tokyo', Ft[:, NAMES.index('b_tokyo_rank')], Ft[:, NAMES.index('b_kyoto_rank')]); top2 = float((rk[hp] <= 2).mean())
    hubacc = {h: float((np.array(ver['test|hub'])[hp & (hub == h)] == h).mean()) for h in ('Tokyo', 'Kyoto')}
    for j, K in enumerate(KS):
        for tag in ('main', 'weighted'):
            v = np.array(ver[f'test|{K}|{tag}']); y = Y['test'][:, j]; c = co['test']
            d = dict(false_yes=float((v[y == 0] == 'yes').mean()), false_yes_by_combo={str(COMBOS[q]): float((v[c == q] == 'yes').mean()) for q in range(8) if not COMBOS[q][j]},
                     true_yes=float((v[y == 1] == 'yes').mean()), true_yes_by_combo={str(COMBOS[q]): float((v[c == q] == 'yes').mean()) for q in range(8) if COMBOS[q][j]},
                     true_no=float((v[y == 0] == 'no').mean()), false_no=float((v[y == 1] == 'no').mean()),
                     robust_false_yes={n: float((np.array(ver[f'{n}|{K}|{tag}'])[Y[n][:, j] == 0] == 'yes').mean()) for n in TESTS[1:]})
            J = dict(J1_false_yes=d['false_yes'] <= .05 and max(d['false_yes_by_combo'].values()) <= .10, J2_true_yes=d['true_yes'] >= .80, J3_true_no=d['true_no'] >= .80, J4_robust=max(d['robust_false_yes'].values()) <= .10)
            if K == 'H': J['J5_center_top2'] = top2 >= .80; d['center_top2'] = top2
            R[f'{K}|{tag}'] = dict(**d, **J, passed=all(J.values()))
        sc = mod[K]['shortcut_balanced_accuracy'] > .60; R[K] = dict(shortcut=mod[K]['shortcut_balanced_accuracy'], weighted_required=sc, passed=R[f'{K}|main']['passed'] and (not sc or R[f'{K}|weighted']['passed']))
    R['hub_accuracy'] = hubacc; R['hub_named'] = min(hubacc.values()) >= .80; R['stage1_pass'] = R['H']['passed']; json.dump(R, open(f'{out}/stage1_score.json', 'w'), indent=1, ensure_ascii=False); print(json.dumps(R, indent=1, ensure_ascii=False))
if __name__ == '__main__':
    obs, out, mode = sys.argv[1:4]; os.makedirs(out, exist_ok=True)
    gen(obs, out) if mode == 'gen' else judge(out) if mode == 'judge' else score(out)
