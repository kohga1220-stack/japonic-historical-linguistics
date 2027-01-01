"""自作の尤度を、BEAST（Babel）が seed 105 の鎖に書いた尤度と照合する。使い方: python3 check_likelihood.py <bin> <M0.xml> <trees> <log> <tmpdir>"""
import sys, re, subprocess, numpy as np
binp, xml, trf, logf, tmp = sys.argv[1:6]
seqs = dict(re.findall(r'taxon="([^"]+)" totalcount="2" value="([^"]+)"', open(xml).read())); L = sorted(seqs); li = {l: i for i, l in enumerate(L)}
open(f'{tmp}/chk.txt','w').write(f'{len(L)} {len(seqs[L[0]])}\n' + '\n'.join(seqs[l] for l in L) + '\n')
hd = None; lg = {}
for l in open(logf):
    if l[0] == '#': continue
    x = l.rstrip('\n').split('\t')
    if hd is None: hd = x; continue
    lg[int(x[0])] = (float(x[hd.index('likelihood')]), float(x[hd.index('deathRate.SDollo')]))
tr = {}; intr = False; T = []
for l in open(trf):
    s = l.strip()
    if s == 'Translate': intr = True; continue
    if intr:
        if s == ';': intr = False; continue
        k, v = s.rstrip(',').split(); tr[k] = v; continue
    if s.startswith('tree STATE_'): a, b = s[11:].split('=', 1); T.append((int(a), b))
T = T[::100]; inp = []; ref = []
for st, nw in T:
    t = re.sub(r'\[[^\]]*\]', '', nw).strip().rstrip(';'); toks = re.findall(r'[(),]|[^(),]+', t); par = {}; bl = {}; nxt = len(L); stack = []; last = None
    for k in toks:
        if k == '(': stack.append([nxt]); nxt += 1
        elif k == ',': pass
        elif k == ')': last = stack.pop()[0]; cur = last; (par.__setitem__(cur, stack[-1][0]) if stack else par.__setitem__(cur, -1)); continue
        else:
            nm, _, b = k.partition(':')
            if nm.strip(): cur = li[tr[nm.strip()]]; par[cur] = stack[-1][0]
            bl[cur] = float(b) if b else 0.0
    n = 2*len(L)-1
    def d(i): return 0.0 if par[i] < 0 else bl[i] + d(par[i])
    D = [d(i) for i in range(n)]; top = max(D); mu = lg[st][1]
    inp.append('\n'.join(f'{par[i]} {(top-D[i])*mu!r}' for i in range(n))); ref.append(lg[st][0])
out = subprocess.run([binp, f'{tmp}/chk.txt', 'eval'], input='\n'.join(inp)+'\n', capture_output=True, text=True).stdout.split()
a = np.array(list(map(float, out))); r = np.array(ref); df = a - r
print('trees', len(r), 'ref range', r.min(), r.max(), 'diff mean', df.mean(), 'diff max dev', np.abs(df-np.median(df)).max())
