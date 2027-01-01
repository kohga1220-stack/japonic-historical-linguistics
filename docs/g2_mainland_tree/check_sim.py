"""二つの模擬器の照合。使い方: python3 check_sim.py <data.txt> <chain.tsv>（最後の樹を1本使い、60組ずつの平均の差をzで出す）"""
import sys, random; from g2_lib import *; import g2_check as c
rows = c.rd(sys.argv[1]); enc = lambda z: np.array([[{'0':0,'1':1,'?':-1}[q] for q in r] for r in z], np.int8); X = enc(rows)
print('delta diff', abs(delta(X)['delta'] - c.dl(rows))); t = read_chain(sys.argv[2])[1][-1]; r = np.random.default_rng(1); R = random.Random(3); miss = [''.join(q) for q in zip(*rows)]
a = [delta(sim_sdollo(t, X < 0, X.shape[1], r)) for _ in range(300)]; b = [delta(enc(c.sim(t, miss, len(miss), R))) for _ in range(300)]
for k in a[0]:
    u = np.array([x[k] for x in a], float); v = np.array([x[k] for x in b], float); print(k, 'z %.2f' % ((u.mean()-v.mean())/np.sqrt(u.var()/300+v.var()/300)))
