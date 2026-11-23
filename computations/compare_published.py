"""Compare the certified formulas with the published fully symmetric PI rules of
Diallo and Worku (high-precision 'expanded_hp' files of
https://github.com/mdiallo-fula/SymmetricPositiveInteriorCubatures.jl, data/published-results/sqr)
and of Witherden and Vincent (files witherden-vincent-n*-d*-sp.txt distributed with PyFR,
https://github.com/PyFR/PyFR, pyfr/quadrules/quad).
Usage: python3 compare_published.py <DW expanded_hp dir> <PyFR quad dir>
Orbits are compared type by type after sorting the generators; two rules are reported as
identical when all generators and node weights agree to the precision of the published data."""
import sys, glob, json, mpmath as mp
mp.mp.dps = 60
def load_csv(p):
    pts = []
    for l in open(p):
        a = l.strip().split(',')
        try: pts.append(tuple(mp.mpf(v) for v in a[:3]))
        except Exception: pass
    return pts
def load_wv(p):
    return [tuple(mp.mpf(v) for v in l.split()[:3]) for l in open(p) if len(l.split()) >= 3]
def orbits(pts, tol=mp.mpf(10) ** -30):
    d = {}
    for x, y, w in pts:
        a, b = sorted([abs(x), abs(y)], reverse=True)
        t = 0 if a < tol else (1 if b < tol else (2 if abs(a - b) < tol else 3))
        d.setdefault((t, mp.nstr(a, 25), mp.nstr(b, 25)), (t, a, b, w))
    return sorted(d.values(), key=lambda o: (o[0], o[1], o[2]))
def cfg(O): return tuple(sum(o[0] == t for o in O) for t in range(4))
def u(c): return c[0] + 2 * c[1] + 2 * c[2] + 3 * c[3]
def mom_err(pts, m):
    e = mp.mpf(0)
    for i in range(m + 1):
        for j in range(m + 1 - i):
            ex = 0 if (i % 2 or j % 2) else mp.mpf(4) / ((i + 1) * (j + 1))
            e = max(e, abs(mp.fsum(w * x ** i * y ** j for x, y, w in pts) - ex))
    return e
def relation(O1, O2, tol):
    if cfg(O1) != cfg(O2): return 'different configuration', None
    d = max([max(abs(a[1] - b[1]), abs(a[2] - b[2]), abs(a[3] - b[3])) for a, b in zip(O1, O2)] + [mp.mpf(0)])
    return ('identical' if d < tol else 'same configuration, different solution'), d
dwdir, wvdir = sys.argv[1], sys.argv[2]
out = []
for m in range(1, 24, 2):
    ours = load_csv(f'data/nodes_degree{m:02d}.csv'); O = orbits(ours)
    row = dict(m=m, N=len(ours), ours=cfg(O), ours_minw=float(min(w for *_, w in ours)))
    for name, files, loader, tol in (('DW', glob.glob(f'{dwdir}/(degree,nodes)=({m},*).csv'), load_csv, mp.mpf(10) ** -45),
                                     ('WV', glob.glob(f'{wvdir}/witherden-vincent-n*-d{m}-sp.txt'), load_wv, mp.mpf(10) ** -35)):
        if not files: row[name] = None; continue
        P = loader(files[0]); s = mp.fsum(w for *_, w in P); P = [(x, y, w * 4 / s) for x, y, w in P]
        Q = orbits(P); rel, d = relation(O, Q, tol)
        row[name] = dict(N=len(P), cfg=cfg(Q), u=u(cfg(Q)), relation=rel, maxdiff=None if d is None else float(d),
                         minw=float(min(w for *_, w in P)), moment_error=float(mom_err(P, m)))
    out.append(row); print(row)
json.dump(out, open('results/compare_published.json', 'w'), indent=1)
