"""Independent check (FLINT, no Singular, no Macaulay2) of a reduced Groebner basis G stored as text:
every input polynomial reduces to 0 modulo G (I is contained in <G>), every S-polynomial reduces to 0
(Buchberger's criterion), and vdim <G> from the leading monomials. Used for the consistent system (1,2,2,1);
the converse inclusion, G contained in I, is proved by the two-stage cofactor certificate checked in
chaincert_verify.py, so that the two checks together give I = <G>."""
import sys, itertools, flint, sympy as sp
from mksys import build
from nullcert_verify import parse, lm, reduce, divides
k = int(sys.argv[1]); cfg = tuple(int(c) for c in sys.argv[2].split(',')); fn = sys.argv[3]
V, eqs = build(k, cfg); names = [str(v) for v in V]
ctx = flint.fmpq_mpoly_ctx.get(tuple(names), 'degrevlex'); ns = {}
G = [parse(ctx, names, l, ns) for l in open(fn).read().split('\n') if l.strip()]
F = [parse(ctx, names, str(sp.expand(sp.fraction(sp.together(e))[0])), ns) for e in eqs]
LG = [(lm(g), g[lm(g)]) for g in G]
inI = all(reduce(ctx, f, G, LG) == 0 for f in F)
sp_ok = True
for a, b in itertools.combinations(range(len(G)), 2):
    ma, mb = LG[a][0], LG[b][0]
    if all(min(x, y) == 0 for x, y in zip(ma, mb)): continue
    l = tuple(max(x, y) for x, y in zip(ma, mb))
    s = ctx.from_dict({tuple(x - y for x, y in zip(l, ma)): 1 / LG[a][1]}) * G[a] - ctx.from_dict({tuple(x - y for x, y in zip(l, mb)): 1 / LG[b][1]}) * G[b]
    if reduce(ctx, s, G, LG) != 0: sp_ok = False; break
n = len(names); pure = [min((m[v] for m, _ in LG if sum(m) == m[v]), default=None) for v in range(n)]
vdim = None if None in pure else sum(1 for e in itertools.product(*[range(p) for p in pure]) if not any(divides(m, e) for m, _ in LG))
print({'config': cfg, 'F_in_ideal_of_G': inI, 'groebner_basis': sp_ok, 'vdim': vdim})
from verdict import conclude
expect = int(sys.argv[4]) if len(sys.argv) > 4 else None
conclude([('F_in_ideal_of_G (every input polynomial reduces to 0)', inI), ('groebner_basis (Buchberger criterion)', sp_ok)]
         + ([(f'vdim == {expect}', vdim == expect)] if expect is not None else []))
