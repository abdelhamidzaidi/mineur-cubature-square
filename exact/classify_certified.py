"""Certified classification of the real solutions of a zero-dimensional moment system (Theorem 9.1).
All roots of the eliminating polynomial f are isolated with Arb (python-flint, rigorous ball arithmetic;
real roots are certified real); every unknown is evaluated as a ball through the exact parametrization.
For each real solution with real nodes the script reports certified intervals and which PI condition fails.
Real solutions correspond exactly to real roots of f: t = l(x) for the rational separating form l, checked by
param_check_hom.py, so a real solution gives a real t, and a real t gives a real solution through the
parametrization. All deg f roots must be isolated as simple roots, and any undecided sign fails the check."""
import sys, json, flint
from minpolys import load
from mksys import build
flint.ctx.prec = 2000
def run(k, cfg, parfile):
    names, lf, f, g, P = load(parfile)
    # msolve's parametrization: x_i = -p_i(t) / (c_i g(t)), evaluated directly on certified root balls
    G = flint.fmpq_poly(g)
    V, _ = build(k, cfg); vs = [str(x) for x in V]
    Pn = {name: (flint.fmpq_poly(p), c) for name, (p, c) in zip(names, P)}
    Fz = flint.fmpz_poly(f)
    roots = Fz.complex_roots()
    out = []
    for r, mult in roots:
        assert mult == 1
        if not r.imag == 0: continue          # certified non-real roots are skipped (complex solutions)
        x = r.real
        val = {}
        def ev(q):
            num_ = q.numer(); den = q.denom(); acc = flint.arb(0)
            for cf in reversed(num_.coeffs()): acc = acc * x + flint.arb(cf)
            return acc / den
        gx = ev(G)
        for n in vs:
            if n in Pn:
                p, c = Pn[n]; val[n] = -ev(p) / (flint.arb(c) * gx)
            else:
                val[n] = x                    # the separating variable itself
        out.append(val)
    return vs, out, len(roots), len(f) - 1
def classify(vs, val):
    notes = []; realnodes = True; pos = True; inside = True
    for n in vs:
        b = val[n]
        if n.startswith('W'):
            if b < 0: pos = False; notes.append(f'{n}<0')
            elif not b > 0: notes.append(f'{n} sign undecided')
        if n.startswith('A'):
            if b < 0: realnodes = False; notes.append(f'{n}<0 (non-real node)')
            elif b > 1: inside = False; notes.append(f'{n}>1 (node outside the closed square)')
            elif not (b > 0 and b < 1): notes.append(f'{n} undecided')
        if n.startswith('S'):
            i = n[1:]; S = b; Pp = val['P' + i]; D = S * S - 4 * Pp
            if D < 0 or Pp < 0 or S < 0: realnodes = False; notes.append(f'orbit {i}: non-real coordinates')
            elif D > 0 and Pp > 0 and S > 0:
                big = (S + D.sqrt()) / 2
                if big > 1: inside = False; notes.append(f'orbit {i}: a^2>1 (outside the closed square)')
                elif not big < 1: notes.append(f'orbit {i} undecided')
            else: notes.append(f'orbit {i} undecided')
    return realnodes, pos, inside, notes
if __name__ == "__main__":
    k = int(sys.argv[1]); cfg = tuple(int(c) for c in sys.argv[2].split(',')); pf = sys.argv[3]
    vs, sols, nroots, degf = run(k, cfg, pf)
    res = []
    for s in sols:
        rn, p, ins, notes = classify(vs, s)
        res.append(dict(real_nodes=rn, positive=p, interior=ins, notes=notes, values={n: s[n].str(20, radius=True) for n in vs}))
    json.dump(res, open(pf + '.certified_real.json', 'w'), indent=1)
    from collections import Counter
    print(cfg, 'real solutions:', len(res), Counter((r['real_nodes'], r['positive'], r['interior']) for r in res))
    for r in res:
        if r['real_nodes'] and not (r['positive'] and r['interior']): print('   non-PI:', r['notes'])
        if any('undecided' in n for n in r['notes']): print('   UNDECIDED', r['notes'])
    from verdict import conclude
    conclude([('all deg f roots isolated and simple (real roots certified real; a non-real root gives a non-real solution, since t = l(x) with l real)', nroots == degf),
              ('every real solution classified (no undecided sign or comparison)', not any(any('undecided' in n for n in r['notes']) for r in res))])
