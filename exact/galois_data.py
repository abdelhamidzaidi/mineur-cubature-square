"""Data for Theorem 9.5, written to galois_data.txt:
(1) the characteristic polynomial of multiplication by A10 in Q[t]/(f), from the verified parametrization of the
    configuration (0,1,2,2), equals chi^4 (minpolys.py; read from sys_k5_0122.ms.par.minpolys.json);
(2) chi is irreducible over Z (FLINT), its discriminant and the prime factors of the discriminant (SymPy);
(3) chi modulo 17: leading coefficient and monic irreducible factors (FLINT nmod_poly);
(4) the seven roots of chi isolated by Arb, and for each of the three certified PI formulas the Arb ball of A10
    on the matching parametrized solution and the interval [a_lo^2, a_hi^2] from its Krawczyk certificate."""
import json, glob, flint, sympy as sp
flint.ctx.prec = 400
c = [-1419144, 25506556, -183939960, 692307380, -1482474750, 1821078875, -1195540500, 324930375]
chi = flint.fmpz_poly(c); out = []
mp = json.load(open('sys_k5_0122.ms.par.minpolys.json'))['A10']
out.append(f"minimal polynomial data for A10 from the parametrization: {mp}")
out.append(f"chi = {chi}")
out.append(f"factorization over Z: {chi.factor()}")
x = sp.symbols('x'); D = sp.discriminant(sum(ci * x ** i for i, ci in enumerate(c)), x)
out.append(f"discriminant = {D}"); out.append(f"prime factorization of the discriminant: {sp.factorint(D)}")
out.append(f"17 divides the leading coefficient: {c[-1] % 17 == 0}; 17 divides the discriminant: {D % 17 == 0}")
lc, fac = flint.nmod_poly(c, 17).factor()
out.append(f"chi mod 17 = {lc} * " + " * ".join(f"({h})" for h, e in fac) + f"   degrees {[h.degree() for h, e in fac]}")
roots = [r for r, m in chi.complex_roots()]
out.append("roots of chi (Arb): " + ", ".join(r.str(15, radius=True) for r in roots))
for f in sorted(glob.glob('certificate_degree11_0122_A10_*.json')):
    cert = json.load(open(f)); lo, hi = cert['enclosure'][5]
    box = (flint.arb(lo) ** 2).union(flint.arb(hi) ** 2)
    match = [i for i, r in enumerate(roots) if r.real.overlaps(box)]
    out.append(f"{f}: Krawczyk inclusion {cert['krawczyk_inclusion']}; a^2 in {box.str(30, radius=True)}; overlaps roots of chi with index {match} (1-based {[i + 1 for i in match]})")
for r in json.load(open('certify_028.json')):
    out.append(f"parametrized solution A10 = {r['A10']}: in certified box: {r['parametrized_solution_in_box']}")
open('galois_data.txt', 'w').write("\n".join(out) + "\n"); print("\n".join(out))
from verdict import conclude
conclude([('three parametrized solutions lie in the certified boxes', sum('in certified box: True' in l for l in out) == 3 and not any('in certified box: False' in l for l in out))])
