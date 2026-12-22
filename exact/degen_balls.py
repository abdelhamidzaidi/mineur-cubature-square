"""Certified nondegeneracy by ball arithmetic: every complex root of f is isolated with Arb, all unknowns
are enclosed through msolve's parametrization, and each degeneracy expression (a weight, a squared
coordinate, P, S^2-4P, differences of orbits of the same type) is shown to exclude zero at every root.
If all balls exclude zero, no solution of the system is degenerate."""
import sys, json, flint
from minpolys import load
from mksys import build
flint.ctx.prec = 2000
def run(k, cfg, parfile):
    names, lf, f, g, P = load(parfile)
    V, _ = build(k, cfg); vs = [str(x) for x in V]
    Pn = {name: (flint.fmpq_poly(p), c) for name, (p, c) in zip(names, P)}
    G = flint.fmpq_poly(g); roots = flint.fmpz_poly(f).complex_roots()
    def ev(q, z):
        acc = flint.acb(0)
        for cf in reversed(q.numer().coeffs()): acc = acc * z + flint.acb(cf)
        return acc / q.denom()
    bad = []; nexpr = 0
    for z, mult in roots:
        assert mult == 1
        gz = ev(G, z)
        val = {n: (-ev(Pn[n][0], z) / (flint.acb(Pn[n][1]) * gz) if n in Pn else z) for n in vs}   # a variable absent from the parametrization is the separating variable t
        E = []
        for n in vs:
            if n[0] in 'WAP': E.append((f'{n}', val[n]))
            if n[0] == 'S': i = n[1:]; E.append((f'S{i}^2-4P{i}', val[n] ** 2 - 4 * val['P' + i]))
        for pre in ('A1', 'A2', 'S'):
            L = [n for n in vs if n.startswith(pre)]
            for a in range(len(L)):
                for b in range(a + 1, len(L)):
                    if pre == 'S':
                        ia, ib = L[a][1:], L[b][1:]
                        # orbits coincide only if S and P both agree; it suffices that one difference excludes 0
                        d1 = val[L[a]] - val[L[b]]; d2 = val['P' + ia] - val['P' + ib]
                        ok = not d1.contains(0) or not d2.contains(0)
                        nexpr += 1
                        if not ok: bad.append((str(z), f'{L[a]}={L[b]}'))
                        continue
                    E.append((f'{L[a]}={L[b]}', val[L[a]] - val[L[b]]))
        for name, e in E:
            nexpr += 1
            if e.contains(0): bad.append((str(z)[:40], name))
    return dict(D=len(roots), deg_f=len(f) - 1, checked=nexpr, undecided=bad)
if __name__ == "__main__":
    k = int(sys.argv[1]); cfg = tuple(int(c) for c in sys.argv[2].split(',')); pf = sys.argv[3]
    r = run(k, cfg, pf); json.dump(r, open(pf + '.degen_balls.json', 'w'), indent=1)
    print(cfg, 'roots', r['D'], 'expressions checked', r['checked'], 'undecided', len(r['undecided']))
    from verdict import conclude
    conclude([('all deg f roots isolated, real and non-real, each simple', r['D'] == r['deg_f']),
              ('every degeneracy expression excludes 0 at every root', len(r['undecided']) == 0 and r['checked'] > 0)])
