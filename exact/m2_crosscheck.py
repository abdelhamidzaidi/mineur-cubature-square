"""Second, independent deterministic computation of the reduced Groebner basis (Macaulay2, own engine, exact
arithmetic over QQ, GRevLex with the variable order of mksys.build), compared exactly with Singular's reduced
basis (std with redSB). Both are normalized to monic polynomials and compared as sets with FLINT; the reduced
Groebner basis of an ideal for a given monomial order is unique, so the two must coincide. Prints vdim."""
import sys, subprocess, re, sympy as sp, flint, time
from mksys import build
k = int(sys.argv[1]); cfg = tuple(int(c) for c in sys.argv[2].split(','))
V, eqs = build(k, cfg); names = [str(v) for v in V]
ps = [str(sp.expand(sp.fraction(sp.together(e))[0])) for e in eqs]
tag = f"k{k}_{''.join(map(str, cfg))}"
m2 = f"""R = QQ[{','.join(names)}, MonomialOrder=>GRevLex];
I = ideal({','.join(p.replace('**','^') for p in ps)});
G = flatten entries gens gb I;
f = openOut "m2cmp/m2_{tag}.txt"; scan(G, g -> f << toString g << endl); close f;
exit 0
"""
open(f'm2cmp/m2_{tag}.m2', 'w').write(m2)
sg = f"""option(redSB); option(redTail); ring r=0,({','.join(names)}),dp; ideal I={','.join(p.replace('**','^') for p in ps)};
ideal G=std(I); link l=":w m2cmp/sg_{tag}.txt"; int i; for(i=1;i<=ncols(G);i++){{ write(l,string(G[i])); }} close(l); print(vdim(G)); quit;
"""
open(f'm2cmp/sg_{tag}.sing', 'w').write(sg)
t0 = time.time(); r1 = subprocess.run(['M2', '--script', f'm2cmp/m2_{tag}.m2'], capture_output=True, text=True, timeout=3000); t1 = time.time()
r2 = subprocess.run(['Singular', '-q', f'm2cmp/sg_{tag}.sing'], capture_output=True, text=True, timeout=3000)
ctx = flint.fmpq_mpoly_ctx.get(tuple(names), 'degrevlex')
def conv(s):
    d = sp.Poly(sp.sympify(s.replace('^', '**'), locals={n: sp.Symbol(n) for n in names}), *[sp.Symbol(n) for n in names]).as_dict()
    q = ctx.from_dict({tuple(e): flint.fmpq(int(sp.fraction(c)[0]), int(sp.fraction(c)[1])) for e, c in d.items()})
    lc = q.leading_coefficient(); return q / lc
A = set(str(conv(l)) for l in open(f'm2cmp/m2_{tag}.txt').read().split('\n') if l.strip())
B = set(str(conv(l)) for l in open(f'm2cmp/sg_{tag}.txt').read().split('\n') if l.strip())
print(k, cfg, 'M2 basis size', len(A), 'Singular basis size', len(B), 'identical reduced bases:', A == B,
      'Singular vdim', r2.stdout.split()[-1] if r2.stdout.split() else '?', f'M2 seconds {t1-t0:.0f}', flush=True)
from verdict import conclude
conclude([('Macaulay2 and Singular return the same reduced Groebner basis', A == B and len(A) > 0)])
