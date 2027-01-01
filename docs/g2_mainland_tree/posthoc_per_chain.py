"""事後に足した確認（合否には使わない）。鎖ごとに事後予測と、鎖の間で割れている分岐を出す。使い方: python3 posthoc_per_chain.py <M0.xml> <work> <steps>"""
import sys, json; from concurrent.futures import ProcessPoolExecutor; from g2_lib import *
xml, work, steps = sys.argv[1:4]; L, X = subset(*xml_matrix(xml), 'mainland46')
def one(i):
    c = read_chain(f'{work}/mainland46_{steps}_c{i}.tsv'); q = ppc(X, c[1], 500, np.random.default_rng(2027010700+i)); d = {}
    for t in c[1]:
        for k in clades(t, len(L)): d[k] = d.get(k, 0)+1
    return q, {k: v/len(c[1]) for k, v in d.items()}, float(c[0][:, 1].mean()), float(c[0][:, 1].max())
if __name__ == '__main__':
    with ProcessPoolExecutor(4) as ex: R = list(ex.map(one, (1, 2, 3, 4)))
    ks = set().union(*[r[1] for r in R]); N = lambda k: [L[i] for i in range(len(L)) if k >> i & 1]
    sp = sorted(ks, key=lambda k: -np.std([r[1].get(k, 0) for r in R])); out = dict(steps=int(steps), ppc=[r[0] for r in R], loglik_mean=[round(r[2], 2) for r in R], loglik_max=[round(r[3], 2) for r in R],
        split_clades=[dict(members=N(k), freq=[round(r[1].get(k, 0), 3) for r in R]) for k in sp[:15]], n_clades_sd_gt_0_1=int(sum(np.std([r[1].get(k, 0) for r in R], ddof=1) > .1 for k in ks)), clades_ge_0_95_all=[N(k) for k in ks if 1 < bin(int(k)).count('1') < len(L) and min(r[1].get(k, 0) for r in R) >= .95])
    json.dump(out, open(f'{work}/g2_posthoc_{steps}.json', 'w'), indent=1, ensure_ascii=False, default=float)
    for r in R: print({k: {a: round(b, 4) for a, b in v.items()} for k, v in r[0].items()})
    print(out['loglik_mean'], out['loglik_max'], out['n_clades_sd_gt_0_1']); [print(x) for x in out['split_clades'][:10]]; print(out['clades_ge_0_95_all'])
