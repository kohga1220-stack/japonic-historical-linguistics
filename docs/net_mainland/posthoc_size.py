"""結果を見たあとに足した確認（合否には使わない）。使い方: python3 posthoc_size.py <obs_concept_matrix.csv> <work>
(1) 校正用の模擬で、原因の大きさごとに「要る」と出た割合。境目は段1のもの。(2) NとHで、写したセルのうち形が実際に変わった割合（試験用と同じ条件を50組ずつ作り直す）。"""
import sys, json
import numpy as np
from sklearn.ensemble import RandomForestClassifier as RC
from net_run import load, RF_SEED, S0
from net_gen import Sites, sample, evolve
obs, out = sys.argv[1:3]; mod = json.load(open(f'{out}/model.json')); R = {}
Xt, Yt, ct, mt = load(out, 'train'); Xc, Yc, cc, mc = load(out, 'calib')
for j, (K, key, ed) in enumerate((('N', 'kN', [.3, .45, .6, .75, .9]), ('H', 'kH', [.2, .3, .4, .5, .6]), ('C', 'e', [.05, .0875, .125, .1625, .2]))):
    g = RC(n_estimators=500, min_samples_leaf=5, max_features='sqrt', n_jobs=4, random_state=RF_SEED).fit(Xt, Yt[:, j]); s = g.predict_proba(Xc)[:, 1]; v = np.array([m[key] for m in mc]); t = mod[K]['main']['thr_yes']
    R[K] = {f'{a}-{b}': dict(n=int(((v >= a) & (v < b)).sum()), yes=float((s[(v >= a) & (v < b)] > t).mean())) for a, b in zip(ed, ed[1:])}
W = Sites(obs)
for K, combo, ci in (('N', (1, 0, 0), 4), ('H', (0, 1, 0), 2)):
    hit = chg = 0
    for i in range(50):
        X, P, _ = sample(W, combo, [S0+2, ci, i], True); Q = dict(P); Q['mN'] = np.zeros_like(P['mN']); Q['mH'] = np.zeros_like(P['mH']); X0 = evolve(W, Q, P['rate']); m = P['mN'] if K == 'N' else P['mH']
        hit += (m & W.O).sum(); chg += ((X != X0) & W.O).sum()
    R[K+'_cells'] = dict(copied_share=float(hit/50/W.O.sum()), changed_share=float(chg/50/W.O.sum()), changed_per_site=float(chg/50/W.n))
json.dump(R, open(f'{out}/posthoc_size.json', 'w'), indent=1); print(json.dumps(R, indent=1))
