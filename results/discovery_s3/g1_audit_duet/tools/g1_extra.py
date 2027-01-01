"""G1 追加検査（Duet、2026-12-18）。本体の eval_s3.py / s3_judge.py には手を入れない。
(1) 2鎖4組の ASDSF（頻度0.10以上の分岐＝根つき樹の分類群集合）と注目5分岐の鎖間差
(2) 全84鎖の開始の樹（STATE_0）の姉妹判定、burn-in 前を含む全樹での姉妹の有無、前半・後半の ASDSF
burn-in 25%（eval_s3.py と同じ）。"""
import sys, os, json, csv, itertools
sys.path.insert(0, '/home/user/w/s3')
from s3tree import read_beast_trees, parse_newick, nodes
RY = {'Naze','Okinawa','Hirara','Ikema','Irafu','Tarama','Ishigaki','Taketomi','Hateruma','Yonaguni'}; HIST = {'OldJapanese','MiddleJapanese'}
KINKI = frozenset({'Kyoto','Osaka','Nara','Shiga','Hyogo','Wakayama'})
def analyse(trf):
    tr, trees = read_beast_trees(trf); out = []
    for st, nw in trees:
        r = parse_newick(nw, tr); ls = {}
        def walk(n):
            s = frozenset([n.name]) if not n.ch else frozenset().union(*[walk(x) for x in n.ch]); ls[id(n)] = s; return s
        ALL = walk(r); inn = [n for n in nodes(r) if n.ch]
        M46 = ALL - RY - HIST - {'Hachijyo'}
        def mrca(X): return min((n for n in inn if X <= ls[id(n)]), key=lambda n: len(ls[id(n)]))
        tips = {n.name: n for n in nodes(r) if not n.ch}
        clades = frozenset(ls[id(n)] for n in inn if 1 < len(ls[id(n)]) < len(ALL))
        mm = ls[id(mrca(M46))]
        f = {'f1_OJMJ_sister': ls[id(tips['MiddleJapanese'].par)] == frozenset(HIST),
             'f2_MJ_in_Kinki': 'MiddleJapanese' in ls[id(mrca(KINKI))],
             'f3_OJ_outside_M46': 'OldJapanese' not in mm,
             'f4_TK_clade': ls[id(mrca(frozenset({'Tokyo','Kyoto'})))],
             'f5_M46_mono': mm == M46}
        out.append((st, clades, f))
    return out
def freqs(ts):
    from collections import Counter
    c = Counter(); [c.update(cl) for _, cl, _ in ts]; n = len(ts); return {k: v/n for k, v in c.items()}
def asdsf(a, b, thr=0.10):
    fa, fb = freqs(a), freqs(b); keys = [k for k in set(fa)|set(fb) if max(fa.get(k,0), fb.get(k,0)) >= thr]
    if not keys: return 0.0, 0
    import statistics
    sds = [abs(fa.get(k,0)-fb.get(k,0))/2**0.5 for k in keys]  # 2本の標本標準偏差 = |差|/√2
    return sum(sds)/len(sds), len(keys)
def focus(ts, tkmode):
    n = len(ts); d = {}
    for k in ['f1_OJMJ_sister','f2_MJ_in_Kinki','f3_OJ_outside_M46','f5_M46_mono']:
        d[k] = sum(f[k] for _,_,f in ts)/n
    d['f4_TK_clade'] = sum(f['f4_TK_clade'] == tkmode for _,_,f in ts)/n
    return d
if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'pair':
        a = analyse(sys.argv[2]); b = analyse(sys.argv[3]); a = a[int(len(a)*.25):]; b = b[int(len(b)*.25):]
        from collections import Counter
        tkmode = Counter(f['f4_TK_clade'] for _,_,f in a+b).most_common(1)[0][0]
        A, n = asdsf(a, b); fa, fb = focus(a, tkmode), focus(b, tkmode)
        res = {'label': sys.argv[4], 'n_trees_c1': len(a), 'n_trees_c2': len(b), 'ASDSF': round(A,5), 'n_splits_ge010': n,
               'focus_c1': {k: round(v,4) for k,v in fa.items()}, 'focus_c2': {k: round(v,4) for k,v in fb.items()},
               'focus_maxdiff': round(max(abs(fa[k]-fb[k]) for k in fa),4), 'TK_clade_mode_size': len(tkmode)}
    else:
        allt = analyse(sys.argv[2]); post = allt[int(len(allt)*.25):]; h = len(post)//2
        A, n = asdsf(post[:h], post[h:])
        res = {'label': sys.argv[3], 'n_all': len(allt), 'state0': allt[0][0], 'state0_sister': bool(allt[0][2]['f1_OJMJ_sister']),
               'n_sister_all_states': sum(f['f1_OJMJ_sister'] for _,_,f in allt), 'n_sister_postburnin': sum(f['f1_OJMJ_sister'] for _,_,f in post),
               'halves_ASDSF': round(A,5), 'halves_n_splits': n}
    print(json.dumps(res, ensure_ascii=False))
