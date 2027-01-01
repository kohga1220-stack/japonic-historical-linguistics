"""G2 の実行と判定。設計は G2_DESIGN.md。
使い方: python3 g2_run.py <bin> <M0.xml> <work> main|aux57 [steps]      鎖4本→収束の関門→事後予測
        python3 g2_run.py <bin> <M0.xml> <work> control <obs_concept_matrix.csv>   答えの分かっている模擬"""
import sys, os, json, subprocess, numpy as np; from concurrent.futures import ThreadPoolExecutor; from g2_lib import *
HERE = os.path.dirname(os.path.abspath(__file__)); binp, xml, work, mode = sys.argv[1:5]; os.makedirs(work, exist_ok=True); LAB = ['loglik','root','length','lambda']
def chain(a): subprocess.run([binp, *map(str, a)], check=True, stderr=open(a[1]+'.acc', 'w'))
def gates(chs, n):
    g = {k: dict(ess=[round(ess(c[0][:, j+1]), 1) for c in chs], psrf=round(psrf([c[0][:, j+1] for c in chs]), 5)) for j, k in enumerate(LAB)}
    a, mx, k = asdsf([c[1] for c in chs], n); g['asdsf'] = round(a, 5); g['max_sd_clade'] = round(mx, 4); g['n_clades'] = k
    g['pass'] = all(min(g[k]['ess']) >= 200 and g[k]['psrf'] < 1.01 for k in LAB) and a < 0.01; return g
if mode in ('main', 'aux57'):
    which = 'mainland46' if mode == 'main' else 'modern57'; steps = int(sys.argv[5]) if len(sys.argv) > 5 else 10_000_000
    L, X = subset(*xml_matrix(xml), which); d = f'{work}/{which}.txt'; write_data(d, X); base = 2027010200 if mode == 'main' else 2027010300
    with ThreadPoolExecutor(4) as ex: list(ex.map(chain, [(d, f'{work}/{which}_{steps}_c{i}.tsv', steps, steps//5000, base+i, 0) for i in range(1, 5)]))
    chs = [read_chain(f'{work}/{which}_{steps}_c{i}.tsv') for i in range(1, 5)]; G = gates(chs, len(L)); res = dict(which=which, steps=steps, taxa=len(L), cols=X.shape[1], gates=G)
    pool = [t for c in chs for t in c[1]]; sub = None if mode == 'main' else [i for i, l in enumerate(L) if l not in RY and l != 'Hachijyo']
    if G['pass']:
        res['ppc'] = ppc(X, pool, 500, np.random.default_rng(base+9), sub); p = res['ppc']['delta']['p']; res['inside_0.025_0.975'] = 0.025 <= p <= 0.975; res['aux_delta_le_0.30'] = res['ppc']['delta']['obs'] <= 0.30
        res['verdict'] = 'pass' if res['inside_0.025_0.975'] else 'fail'
    else: res['verdict'] = 'gates not met'
    json.dump(res, open(f'{work}/g2_{mode}_{steps}.json', 'w'), indent=1); print(json.dumps(res, indent=1))
else:
    sys.path.insert(0, os.path.join(HERE, '..', 'g3_tokyo_layer')); import g3_sim as G3; from s3gen import simulate_states, apply_bias, observe_and_code
    W = G3.World(sys.argv[5]); reps = range(1, 11) if len(sys.argv) < 7 else [int(sys.argv[6])]; steps = 3_000_000 if len(sys.argv) < 7 else 20000
    def make(bg, r):
        code, f, rate, al, r1, r2, r3, lam, kap = G3.BG[bg]; a, b = np.random.SeedSequence([2027010400, code, r]).spawn(2)
        S = simulate_states(W.T[f], W.C.shape[1], rate, al, np.random.default_rng(a)); Y = apply_bias(W.T[f], S, r1, r2, r3, np.random.default_rng(b), W.langs, lam, kap, W.CW)
        return subset(W.langs, observe_and_code(Y, W.C).T, 'mainland46')[1]
    obs = delta(subset(*xml_matrix(xml), 'mainland46')[1]); out = {'observed': obs, 'fitted': {}, 'direct': {}}
    for bg in ('A_T1', 'C_contact'):
        jobs = []
        for r in reps: d = f'{work}/ctl_{bg}_{r}.txt'; write_data(d, make(bg, r)); jobs.append((d, d[:-4]+'.tsv', steps, steps//2000, 2027010500+r, 0))
        with ThreadPoolExecutor(4) as ex: list(ex.map(chain, jobs))
        fit = []
        for r, j in zip(reps, jobs):
            c = read_chain(j[1]); q = ppc(make(bg, r), c[1], 200, np.random.default_rng(2027010600+r)); fit.append(dict(rep=r, min_ess=round(min(ess(c[0][:, k]) for k in (1, 2, 3)), 1), **q['delta'], meandist_p=q['meandist']['p'], singletons_p=q['singletons']['p']))
        v = [delta(make(bg, r)) for r in range(1001, 1001+(200 if len(reps) > 1 else 2))]; x = np.array([t['delta'] for t in v])
        out['fitted'][bg] = dict(n_fail=sum(not 0.025 <= t['p'] <= 0.975 for t in fit), reps=fit)
        out['direct'][bg] = dict(n=len(x), q025=float(np.quantile(x, .025)), median=float(np.median(x)), q975=float(np.quantile(x, .975)), share_below_observed=float((x < obs['delta']).mean()), meandist_median=float(np.median([t['meandist'] for t in v])))
    json.dump(out, open(f'{work}/g2_control{"" if len(reps) > 1 else "_smoke"}.json', 'w'), indent=1)
    print('smoke ok' if len(reps) == 1 else json.dumps({k: (v if k != 'fitted' else {b: t['n_fail'] for b, t in v.items()}) for k, v in out.items()}, indent=1))
