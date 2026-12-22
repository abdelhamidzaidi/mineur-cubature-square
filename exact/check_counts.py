"""Recomputes the columns 'real nodes', 'positive' and 'PI' of Table 11 from the certified classifications
(*.certified_real.json, produced by classify_certified.py) and compares them with summary.json."""
import json, glob
from math import factorial as fa
S = {(r['m'], tuple(r['cfg'])): r for r in json.load(open('summary.json'))}
ok = True
for fn in sorted(glob.glob('*.certified_real.json')):
    k = int(fn.split('_')[1][1:]); cfg = tuple(int(c) for c in fn.split('_')[2].split('.')[0])
    R = json.load(open(fn)); perm = fa(cfg[1]) * fa(cfg[2]) * fa(cfg[3])
    c = [sum(r['real_nodes'] for r in R), sum(r['real_nodes'] and r['positive'] for r in R),
         sum(r['real_nodes'] and r['positive'] and r['interior'] for r in R)]
    free = all(x % perm == 0 for x in c); c = [x // perm for x in c]
    s = S[(2 * k + 1, cfg)]; same = c == [s['real_nodes'], s['positive'], s['PI']]
    undec = sum(any('undecided' in n for n in r['notes']) for r in R)
    ok &= same and free and undec == 0
    print(f"degree {2*k+1} {cfg}: certified formulas (real nodes, positive, PI) = {c}; table = {[s['real_nodes'], s['positive'], s['PI']]}; divisible by |H_c|={perm}: {free}; undecided: {undec}")
print('TABLE 10 COUNTS CONFIRMED:', ok)
from verdict import conclude
conclude([('counts of Table 11 equal the certified classifications, divisibility by |H_c|, no undecided sign', ok)])
