"""Theorem 9.2 for individual formulas: Krawczyk certificates for the three PI formulas with configuration
(0,1,2,2) of degree 11, and a rigorous check that each certified box contains the solution given by the exact
parametrization (so that its squared axis coordinate is a root of the septic)."""
import json, flint, mpmath as mp
import certify as C
from classify_certified import run, classify
flint.ctx.prec = 2000
vs, sols, nroots, degf = run(5, (0,1,2,2), 'sys_k5_0122.ms.par')
pis = [s for s in sols if all(classify(vs, s)[:3])]
seen = []; out = []
for s in pis:
    key = round(float(s['A10'].mid()), 8)
    if key in seen: continue
    seen.append(key)
    # build our variable order: W(O1),W(O2),W(O2'),W(O3),W(O3'), a1, a2, a2', (a,b), (a,b)
    mp.mp.dps = 60
    F = lambda b: mp.mpf(b.mid().str(60, radius=False))
    def ab(S, P):
        S = F(S); P = F(P); d = mp.sqrt(S * S - 4 * P); return [mp.sqrt((S + d) / 2), mp.sqrt((S - d) / 2)]
    z = [F(s['W10']), F(s['W20']), F(s['W21']), F(s['W30']), F(s['W31']), mp.sqrt(F(s['A10'])), mp.sqrt(F(s['A20'])), mp.sqrt(F(s['A21']))] + ab(s['S30'], s['P30']) + ab(s['S31'], s['P31'])
    entry = dict(types=[1, 2, 2, 3, 3], z=[str(v) for v in z], cfg=[0, 1, 2, 2], N=28)
    cert, zc = C.certify(5, entry)
    # containment: the parametrized solution (Arb balls) lies inside the certified enclosure
    enc = cert['enclosure']; names_box = ['W10', 'W20', 'W21', 'W30', 'W31']
    inside = True
    for n, (lo, hi) in zip(names_box, enc[:5]):
        inside &= bool(s[n] > flint.arb(lo) and s[n] < flint.arb(hi))
    for n, (lo, hi) in zip(['A10', 'A20', 'A21'], enc[5:8]):
        inside &= bool(s[n] > flint.arb(lo) ** 2 and s[n] < flint.arb(hi) ** 2)
    for i, (S, P) in enumerate([('S30', 'P30'), ('S31', 'P31')]):
        (la, ha), (lb, hb) = enc[8 + 2 * i], enc[9 + 2 * i]
        d = (s[S] * s[S] - 4 * s[P]).sqrt(); u = (s[S] + d) / 2; v = (s[S] - d) / 2
        inside &= bool(u > flint.arb(la) ** 2 and u < flint.arb(ha) ** 2 and v > flint.arb(lb) ** 2 and v < flint.arb(hb) ** 2)
    res = dict(A10=s['A10'].str(25), krawczyk=cert['krawczyk_inclusion'], rho=cert['krawczyk_radius_ratio'], checks=cert['checks'],
               margins=cert['margins'], parametrized_solution_in_box=inside)
    print(res, flush=True); out.append(res)
    json.dump(cert, open(f'certificate_degree11_0122_A10_{key}.json', 'w'), indent=1)
json.dump(out, open('certify_028.json', 'w'), indent=1)
from verdict import conclude
conclude([('all deg f roots isolated and simple', nroots == degf), ('three PI formulas certified', len(out) == 3)]
         + [(f"formula A10={r['A10'][:12]}: Krawczyk inclusion", r['krawczyk'] is True) for r in out]
         + [(f"formula A10={r['A10'][:12]}: parametrized solution in certified box", r['parametrized_solution_in_box'] is True) for r in out])
