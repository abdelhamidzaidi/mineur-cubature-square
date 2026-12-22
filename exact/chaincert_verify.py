"""Independent check (FLINT over Q; no Singular, no Macaulay2) of nullcert/chain_k5_1221.txt:
 (1) the twelve moment equations are rebuilt from mksys.build; J and R are the subsets named in the file and
     together use every equation exactly once;
 (2) GJ_k = sum_i T1_ik J_i exactly, for every k, so <GJ> lies in I_c;
 (3) G_k = sum_i T2_ik I2_i exactly, with I2 = (GJ, R), so <G> lies in I_c;
 (4) G coincides, as a set of polynomials, with the reduced basis in the file given as second argument
     (the basis on which gb_check.py verifies Buchberger's criterion and I_c in <G>).
With gb_check.py this gives I_c = <G> by algebraic identities alone."""
import sys, flint, sympy as sp
from mksys import build
from nullcert_verify import parse
fn, gbfile = sys.argv[1], sys.argv[2]
V, eqs = build(5, (1, 2, 2, 1)); names = [str(v) for v in V]
ctx = flint.fmpq_mpoly_ctx.get(tuple(names), 'degrevlex'); ns = {}
F = [parse(ctx, names, str(sp.expand(sp.fraction(sp.together(e))[0])), ns) for e in eqs]
L = open(fn).read().split('\n')
assert L[0] == 'VARS' and L[1] == ','.join(names), 'variables differ from the moment system'
Jidx = [int(x) - 1 for x in L[2].split()[1:]]; Ridx = [int(x) - 1 for x in L[3].split()[1:]]
assert L[2].startswith('JIDX') and L[3].startswith('RIDX') and sorted(Jidx + Ridx) == list(range(len(F)))
J = [F[i] for i in Jidx]; R = [F[i] for i in Ridx]
GJ, G, T = [], [], {'T1': {}, 'T2': {}}; i = 4
while i < len(L):
    if L[i] == 'GJ': GJ.append(parse(ctx, names, L[i + 1], ns)); i += 2
    elif L[i] == 'G': G.append(parse(ctx, names, L[i + 1], ns)); i += 2
    elif L[i][:2] in ('T1', 'T2'):
        tag, a, b = L[i].split(); n = int(L[i + 1].split()[1]); d = {}
        for t in L[i + 2:i + 2 + n]: parse(ctx, names, t, ns, d, build=False)
        T[tag][(int(a) - 1, int(b) - 1)] = ctx.from_dict({m: v for m, v in d.items() if v != 0}); i += 2 + n
    else: i += 1
def check(M, gens, targets):
    for kk, g in enumerate(targets):
        s = ctx.from_dict({})
        for ii, f in enumerate(gens):
            c = M.get((ii, kk))
            if c is not None and c != 0: s += c * f
        if s != g: return False
    return True
I2 = GJ + R
ok1 = check(T['T1'], J, GJ); ok2 = check(T['T2'], I2, G)
ref = [parse(ctx, names, l, ns) for l in open(gbfile).read().split('\n') if l.strip()]
same = len(ref) == len(G) and all(any(g == h for h in ref) for g in G) and all(any(g == h for g in G) for h in ref)
print({'config': (1, 2, 2, 1), 'GJ_in_J': ok1, 'G_in_ideal_of_GJ_and_R': ok2, 'G_equals_reference_basis': same,
       'nGJ': len(GJ), 'nG': len(G), 'G_in_I': ok1 and ok2 and same})
from verdict import conclude
conclude([('cofactor identities of stage 1 (GJ_k = sum_i T1_ik J_i)', ok1),
          ('cofactor identities of stage 2 (G_k = sum_i T2_ik (GJ,R)_i)', ok2),
          ('G equals the reference reduced basis', same)])
