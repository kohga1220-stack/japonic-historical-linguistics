"""Delta と事後予測の模擬を、行列計算を使わずに1列ずつ書き直して照合する。使い方: python3 g2_check.py <data.txt> <chain.tsv> <n_sims>"""
import sys, random, math
from itertools import combinations
def rd(p): L = open(p).read().split('\n'); return [r for r in L[1:] if r]
def dl(rows):
    n = len(rows); D = [[0.0]*n for _ in range(n)]
    for i, j in combinations(range(n), 2):
        b = u = 0
        for x, y in zip(rows[i], rows[j]):
            if x == '?' or y == '?': continue
            if x == '1' or y == '1': u += 1; b += x == y
        D[i][j] = D[j][i] = 1-b/u if u else 0.0
    t = k = 0
    for a, b, c, d in combinations(range(n), 4):
        x, y, z = sorted((D[a][b]+D[c][d], D[a][c]+D[b][d], D[a][d]+D[b][c]))
        if z-x > 1e-6: t += (z-y)/(z-x); k += 1
    return t/k
def sim(tr, miss, m, R):
    N = len(tr); n = (N+1)//2; kid = [[] for _ in range(N)]; root = 0
    for i, (p, _) in enumerate(tr):
        if p < 0: root = i
        else: kid[p].append(i)
    br = [1.0 if i == root else tr[tr[i][0]][1]-tr[i][1] for i in range(N)]; cols = []
    def down(v, s):
        if v < n: s.add(v)
        for c in kid[v]:
            if R.random() < math.exp(-br[c]): down(c, s)
    while len(cols) < m:
        v = R.choices(range(N), br)[0]; s = set()
        if v == root or R.random() < math.exp(-R.random()*br[v]): down(v, s)   # 根の平衡分は生き残った数なので減らさない
        q = R.choice(miss); c = ''.join('?' if q[i] == '?' else ('1' if i in s else '0') for i in range(n))
        if '1' in c: cols.append(c)
    return [''.join(c[i] for c in cols) for i in range(n)]
if __name__ == '__main__':
    X = rd(sys.argv[1]); R = random.Random(7); T = [l.rstrip().split('\t')[5] for l in open(sys.argv[2])][1:]; T = T[len(T)//4:]; miss = [''.join(c) for c in zip(*X)]
    o = dl(X); S = [dl(sim([(int(a), float(b)) for a, b in (t.split(':') for t in R.choice(T).split(','))], miss, len(miss), R)) for _ in range(int(sys.argv[3]))]
    S.sort(); print('observed %.6f  sims n=%d median %.4f min %.4f max %.4f  share below observed %.3f' % (o, len(S), S[len(S)//2], S[0], S[-1], sum(s < o for s in S)/len(S)))
