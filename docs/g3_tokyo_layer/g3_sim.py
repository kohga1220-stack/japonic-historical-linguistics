"""G3（候補1「東京の二層性」）の模擬。使い方: python3 g3_sim.py <obs_concept_matrix.csv> <outdir> <verdict|aux|smoke>
設計は G3_DESIGN.md。s3gen.py と s3tree.py は S3 のパッケージの写しで、変えていない。"""
import sys, os, json, csv
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from s3gen import load_obs, Truth, contact_weights, simulate_states, apply_bias
KINKI = ['Kyoto','Osaka','Nara','Shiga','Hyogo','Wakayama']
KANTO = ['Ibaraki','Tochigi','Gunma','Saitama','Chiba','Kanagawa']
RYU = ['Naze','Okinawa','Hirara','Ikema','Irafu','Tarama','Ishigaki','Taketomi','Hateruma','Yonaguni']
NEG = 'Gunma'; SEED = 20270101; ZCRIT = 3.0; MIX = [0.0, 0.05, 0.10, 0.20]
# 背景: 樹, r, alpha, rho1, rho2, rho3, lam, kappa（値はS3の較正のまま）
BG = {'A_T1':      (0, 'truth_T1_ml500.nwk', 1.7e-4, 0.8, 0, 0, 0, 0, 0),
      'B_T2':      (1, 'truth_T2_ml750.nwk', 1.1e-4, 0.8, 0, 0, 0, 0, 0),
      'C_contact': (2, 'truth_T1_ml500.nwk', 1.7e-4, 0.8, 0, 0, 0, 0, 0.7),
      'D_MJstyle': (3, 'truth_T1_ml500.nwk', 1.7e-4, 0.8, 0.517, 0.255, 0, 0.033, 0),
      'E_standard':(4, 'truth_T1_ml500.nwk', 1.7e-4, 0.8, 0, 0, 0.526, 0, 0)}
def group_freq(H, O, idx, need):
    n = O[idx].sum(0); ok = n >= need
    return np.where(ok, (H[idx] & O[idx]).sum(0) / np.maximum(n, 1), np.nan)
def jackknife(num, den):
    """概念1つ抜き。返り値 D, SE, Z。定義できなければ Z は nan（検出に数えない）。"""
    N, M = num.sum(), den.sum()
    if not M > 0: return np.nan, np.nan, np.nan
    d2 = M - den; keep = d2 > 1e-12; v = (N - num[keep]) / d2[keep]; m = len(v)
    if m < 2: return N/M, np.nan, np.nan
    se = float(np.sqrt((m-1)/m*((v-v.mean())**2).sum()))
    return float(N/M), se, (float(N/M/se) if se > 1e-12 else np.nan)
def dstat(X, O, li, p1, p2, mj_only=True):
    """X: 地点×概念の同源集合ID、O: 観測あり。mj_only: 中世語の形だけ。False: 中世語の形でない集合だけ。"""
    gi = [np.array([li[l] for l in g]) for g in (p1, p2, KINKI, RYU)]; need = [(len(g)+1)//2 for g in gi]
    mj = li['MiddleJapanese']; nc = X.shape[1]; num = np.zeros(nc); den = np.zeros(nc); used = np.zeros(nc, bool)
    def add(H, cs):
        f = [group_freq(H, O, g, n) for g, n in zip(gi, need)]
        ok = cs & O[mj] & ~np.isnan(np.array(f)).any(0); a, b, c, d = [np.where(ok, x, 0) for x in f]
        num[:] += np.where(ok, (b-a)*(c-d), 0); den[:] += np.where(ok, (a+b-2*a*b)*(c+d-2*c*d), 0); used[:] |= ok
    if mj_only: add(X == X[mj], np.ones(nc, bool))
    else:
        allg = np.concatenate(gi)
        for c in range(nc):
            one = np.zeros(nc, bool); one[c] = True
            for k in np.unique(X[allg, c][O[allg, c]]):
                if O[mj, c] and k != X[mj, c]: add(X == k, one)
    D, se, z = jackknife(num[used], den[used])
    return dict(D=D, SE=se, Z=z, n_concepts=int(used.sum()), n_informative=int((den[used] > 1e-12).sum()), num=float(num.sum()), den=float(den.sum()))
class World:
    def __init__(s, obs):
        s.C = load_obs(obs); s.langs = list(s.C.index); s.li = {l: i for i, l in enumerate(s.langs)}
        V = s.C.values; s.O = np.array([[v != '?' and not all(x.startswith('M:') for x in v.split('|')) for v in row] for row in V])
        s.T = {f: Truth(os.path.join(HERE, 'inputs', f), s.langs) for f in {b[1] for b in BG.values()}}
        s.CW = contact_weights(s.langs, os.path.join(HERE, 'inputs', 'coords.csv'))
    def rep(s, bg, r):
        """1反復。混合率の間で状態と乱数は共通（混ざる概念は入れ子）。返り値は混ぜる関数。"""
        code, f, rate, al, r1, r2, r3, lam, kap = BG[bg]; a, b, c = np.random.SeedSequence([SEED, code, r]).spawn(3)
        S = simulate_states(s.T[f], s.C.shape[1], rate, al, np.random.default_rng(a))
        X0 = apply_bias(s.T[f], S, r1, r2, r3, np.random.default_rng(b), s.langs, lam, kap, s.CW)
        g = np.random.default_rng(c); u = g.random(X0.shape[1]); src = np.array([s.li[l] for l in KINKI])[g.integers(0, len(KINKI), X0.shape[1])]
        def mix(m, target='Tokyo'):
            X = X0.copy(); h = u < m; X[s.li[target], h] = X0[src[h], np.nonzero(h)[0]]
            return X, int(h.sum()), int((X[s.li[target]] != X0[s.li[target]]).sum())
        return mix
def rows_for(W, bg, r, mixes, full=True):
    mix = W.rep(bg, r); out = []
    for m in mixes:
        X, nh, nch = mix(m); base = dict(bg=bg, rep=r, m=m, n_overwritten=nh, n_changed=nch)
        out.append({**base, 'test': 'main', **dstat(X, W.O, W.li, KANTO, ['Tokyo'])})
        if full:
            out.append({**base, 'test': 'neg_Gunma', **dstat(X, W.O, W.li, [k for k in KANTO if k != NEG], [NEG])})
            out.append({**base, 'test': 'nonMJ', **dstat(X, W.O, W.li, KANTO, ['Tokyo'], mj_only=False)})
            Xh, nh, nch = mix(m, 'Hokkaido')
            out.append({**base, 'n_overwritten': nh, 'n_changed': nch, 'test': 'hokkaido', **dstat(Xh, W.O, W.li, KANTO, ['Hokkaido'])})
    return out
def write(path, rows):
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
def summarise(rows):
    out = {}
    for x in rows: out.setdefault(f"{x['bg']}|{x['test']}|{x['m']:g}", []).append(x)
    s = {}
    for k, v in out.items():
        z = np.array([x['Z'] for x in v], float); fin = z[~np.isnan(z)]
        s[k] = dict(n=len(v), detect=int((fin >= ZCRIT).sum()), n_undefined=int(np.isnan(z).sum()), z_median=float(np.median(fin)) if len(fin) else None,
                    z_max=float(fin.max()) if len(fin) else None, D_mean=float(np.nanmean([x['D'] for x in v])), mean_changed=float(np.mean([x['n_changed'] for x in v])),
                    mean_informative=float(np.mean([x['n_informative'] for x in v])), mean_concepts=float(np.mean([x['n_concepts'] for x in v])))
    return s
if __name__ == '__main__':
    obs, outd, mode = sys.argv[1:4]; os.makedirs(outd, exist_ok=True); W = World(obs)
    if mode == 'verdict':
        rows = [x for bg in BG for r in range(1, 21) for x in rows_for(W, bg, r, MIX)]
        write(f'{outd}/g3_verdict_reps.csv', rows); s = summarise(rows)
        d = lambda bg, t, m: s[f'{bg}|{t}|{m:g}']['detect']
        J = {'J1_falsepos_0pct_le1': d('A_T1','main',0) <= 1, 'J2_detect_10pct_ge16': d('A_T1','main',0.1) >= 16,
             'J3_neg_Gunma_le1_at_0_and_10pct': max(d('A_T1','neg_Gunma',0), d('A_T1','neg_Gunma',0.1)) <= 1,
             'J4_falsepos_0pct_le1_backgrounds': {b: d(b,'main',0) <= 1 for b in BG if b != 'A_T1'}}
        J['G3_pass'] = J['J1_falsepos_0pct_le1'] and J['J2_detect_10pct_ge16']
        J['recommend_real_data'] = J['G3_pass'] and J['J3_neg_Gunma_le1_at_0_and_10pct'] and all(J['J4_falsepos_0pct_le1_backgrounds'].values())
        json.dump({'verdict': J, 'cells': s}, open(f'{outd}/g3_verdict.json', 'w'), indent=1, ensure_ascii=False); print(json.dumps(J, indent=1))
    elif mode == 'aux':   # 判定には使わない。反復の番号は判定用と重ならない
        grid = [0, .05, .1, .2, .3, .4, .5, .7, 1.0]
        rows = [x for bg in BG for r in range(1001, 2001) for x in rows_for(W, bg, r, grid, full=False)]
        write(f'{outd}/g3_aux_reps.csv', rows); json.dump(summarise(rows), open(f'{outd}/g3_aux.json', 'w'), indent=1)
    elif mode == 'smoke':  # 動作確認: 値は表示せず、列の数と有限かどうかだけ
        rows = [x for bg in BG for x in rows_for(W, bg, 900001, MIX)]; print(len(rows), 'rows;', len(rows[0]), 'cols'); write(f'{outd}/smoke.csv', rows)
