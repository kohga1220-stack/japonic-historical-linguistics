"""事前分布だけの鎖と、模擬データの尤度の山で、標本器と模擬器を確かめる。使い方: python3 check_sampler.py <bin> <tmpdir>"""
import sys, subprocess, numpy as np; from g2_lib import *
b, t = sys.argv[1:3]; n = 46; write_data(f'{t}/p.txt', np.ones((n, 1), np.int8)); subprocess.run([b, f'{t}/p.txt', f'{t}/prior.tsv', '4000000', '500', '11', '1'], check=True)
x, _ = read_chain(f'{t}/prior.tsv', .1); H = sum(1/i for i in range(2, n+1)); print('prior: lambda mean %.3f (theory 10)  root*lambda %.3f (theory %.3f)  length*lambda %.2f (theory %d)' % (x[:,4].mean(), (x[:,2]*x[:,4]).mean(), H, (x[:,3]*x[:,4]).mean(), n-1))
rng = np.random.default_rng(5); par = [-1]*(2*n-1); h = [0.0]*(2*n-1); act = list(range(n)); T = 0.0
for v in range(n, 2*n-1):
    T += rng.exponential(1/(len(act)*6)); i, j = rng.choice(len(act), 2, replace=False); a, c = act[i], act[j]; par[a] = par[c] = v; h[v] = T; act = [z for z in act if z not in (a, c)] + [v]
tr = list(zip(par, h)); X = sim_sdollo(tr, np.zeros((n, 1), bool), 20000, rng); write_data(f'{t}/s.txt', X); sc = [.7,.8,.9,.95,1,1.05,1.1,1.2,1.3]
out = subprocess.run([b, f'{t}/s.txt', 'eval'], input='\n'.join(f'{p} {y*k!r}' for k in sc for p, y in tr)+'\n', capture_output=True, text=True).stdout.split(); ll = np.array(list(map(float, out)))
print('simulator: loglik - max at scale', dict(zip(sc, np.round(ll-ll.max(), 1))))
