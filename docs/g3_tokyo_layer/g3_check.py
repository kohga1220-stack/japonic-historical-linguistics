"""g3_sim.py の D と Z を、numpy も g3_sim の関数も使わずに書き直して照合する（分数で計算）。
使い方: python3 g3_check.py <obs_concept_matrix.csv> <g3_sim が出した反復の csv>   模擬の状態表だけは g3_sim.World から受け取る。"""
import sys, os, csv, math; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
def dz(table, p1, p2, p3, o, mj='MiddleJapanese', mode='MJ'):
    """table[地点][概念] = 集合ID か None。ABBA/BABA の4つの型を定義どおりに足す。"""
    blocks = []
    for c in range(len(table[mj])):
        m = table[mj][c]
        if m is None: continue
        obs = [[table[l][c] for l in g if table[l][c] is not None] for g in (p1, p2, p3, o)]
        if any(2*len(v) < len(g) for v, g in zip(obs, (p1, p2, p3, o))): continue
        sets = [m] if mode == 'MJ' else sorted({x for v in obs for x in v} - {m})
        ab = ba = F(0); 
        for k in sets:
            a, b, x, y = [F(sum(1 for t in v if t == k), len(v)) for v in obs]
            ab += (1-a)*b*x*(1-y) + a*(1-b)*(1-x)*y; ba += a*(1-b)*x*(1-y) + (1-a)*b*(1-x)*y
        if sets: blocks.append((ab, ba))
    A = sum(b[0] for b in blocks); B = sum(b[1] for b in blocks)
    if A + B == 0: return None, None
    D = (A-B)/(A+B); lo = [((A-a)-(B-b))/((A-a)+(B-b)) for a, b in blocks if (A-a)+(B-b) != 0]; n = len(lo)
    if n < 2: return float(D), None
    mu = sum(lo)/n; var = F(n-1, n)*sum((v-mu)**2 for v in lo)
    return float(D), (float(D)/math.sqrt(var) if var > 0 else None)
def toy():
    """手計算できる表。概念1,2: 東京と近畿だけが中世語の形(ABBA)。概念3: 関東と近畿だけ(BABA)。概念4: 全地点が共有(情報なし)。D=(2-1)/3。"""
    t = {'MiddleJapanese':[1,1,1,1],'P1':[0,0,1,1],'P2':[1,1,0,1],'P3':[1,1,1,1],'O':[0,0,0,1]}
    D, Z = dz(t, ['P1'], ['P2'], ['P3'], ['O']); lo = [0, 0, 1, 1/3]; mu = sum(lo)/4; se = math.sqrt(3/4*sum((x-mu)**2 for x in lo))
    assert abs(D-1/3) < 1e-12 and abs(Z-D/se) < 1e-12; return True
if __name__ == '__main__':
    import g3_sim as G
    print('toy', toy()); W = G.World(sys.argv[1]); rows = list(csv.DictReader(open(sys.argv[2]))); cache = {}; mD = mZ = 0.0; n = bad = 0
    for x in rows:
        key = (x['bg'], int(x['rep'])); 
        if key not in cache: cache = {key: W.rep(*key)}
        X, _, _ = cache[key](float(x['m']), 'Hokkaido' if x['test'] == 'hokkaido' else 'Tokyo')
        t = {l: [int(X[i, c]) if W.O[i, c] else None for c in range(X.shape[1])] for l, i in W.li.items()}
        p1, p2 = {'main':(G.KANTO,['Tokyo']),'nonMJ':(G.KANTO,['Tokyo']),'hokkaido':(G.KANTO,['Hokkaido']),'neg_Gunma':([k for k in G.KANTO if k!='Gunma'],['Gunma'])}[x['test']]
        D, Z = dz(t, p1, p2, G.KINKI, G.RYU, mode='notMJ' if x['test']=='nonMJ' else 'MJ'); n += 1
        d0 = float(x['D']) if x['D'] not in ('','nan') else None; z0 = float(x['Z']) if x['Z'] not in ('','nan') else None
        if (D is None) != (d0 is None) or (Z is None) != (z0 is None): bad += 1; continue
        if D is not None: mD = max(mD, abs(D-d0))
        if Z is not None: mZ = max(mZ, abs(Z-z0)); bad += (Z >= 3) != (z0 >= 3)
    print(f'rows {n} mismatch {bad} max|dD| {mD:.2e} max|dZ| {mZ:.2e}')
