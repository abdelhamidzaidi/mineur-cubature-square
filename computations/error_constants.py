"""Table 13: L(Q) and the two constants of the explicit bound (Section 10), 40-digit arithmetic, from data/nodes_degreeXX.csv."""
import glob, json, mpmath as mp
mp.mp.dps = 40
def nodes(m):
    out = []
    for line in open(f"data/nodes_degree{m:02d}.csv"):
        if line[0] in '#x': continue
        x, y, w = line.strip().split(','); out.append((mp.mpf(x), mp.mpf(y), mp.mpf(w)))
    return out
def mom(i, j): return mp.mpf(0) if (i % 2 or j % 2) else mp.mpf(4) / ((i + 1) * (j + 1))
rows = []
for f in sorted(glob.glob('data/nodes_degree*.csv')):
    m = int(f[-6:-4]); nd = nodes(m); n = m + 1
    L = mp.fsum(abs(mom(i, n - i) - mp.fsum(w * x ** i * y ** (n - i) for x, y, w in nd)) / (mp.factorial(i) * mp.factorial(n - i)) for i in range(n + 1))
    first = (4 * (mp.mpf(2) ** (n + 2) - 2) / ((n + 1) * (n + 2)) + mp.fsum(w * (abs(x) + abs(y)) ** n for x, y, w in nd)) / mp.factorial(n)
    crude = mp.mpf(2) ** (m + 4) / mp.factorial(n)
    rows.append(dict(m=m, N=len(nd), L=mp.nstr(L, 6), first=mp.nstr(first, 6), crude=mp.nstr(crude, 6), ratio=mp.nstr(crude / L, 4)))
    print(rows[-1])
json.dump(rows, open('results/error_constants.json', 'w'), indent=1)
