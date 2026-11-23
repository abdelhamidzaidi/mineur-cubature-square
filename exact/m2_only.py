"""Deterministic Groebner basis over QQ with Macaulay2 (exact arithmetic, GRevLex): prints dim and degree
(= vdim for a zero-dimensional ideal), or 'basis {1}' for an inconsistent system; writes the basis."""
import sys, subprocess, sympy as sp, time
from mksys import build
k = int(sys.argv[1]); cfg = tuple(int(c) for c in sys.argv[2].split(','))
V, eqs = build(k, cfg); names = [str(v) for v in V]
ps = [str(sp.expand(sp.fraction(sp.together(e))[0])).replace('**', '^') for e in eqs]
tag = f"k{k}_{''.join(map(str, cfg))}"
m2 = f"""R = QQ[{','.join(names)}, MonomialOrder=>GRevLex];
I = ideal({','.join(ps)});
G = gb I; L = flatten entries gens G;
f = openOut "m2cmp/m2_{tag}.txt"; scan(L, g -> f << toString g << endl); close f;
J = ideal gens G;
print("RESULT " | (if L == {{1_R}} then "basis {{1}}" else "dim " | toString(dim J) | " degree " | toString(degree J)));
exit 0
"""
open(f'm2cmp/m2_{tag}.m2', 'w').write(m2)
t0 = time.time(); r = subprocess.run(['M2', '--script', f'm2cmp/m2_{tag}.m2'], capture_output=True, text=True)
out = [l for l in r.stdout.split('\n') if l.startswith('RESULT')]
print(k, cfg, out[0] if out else ('FAILED ' + r.stderr[-300:]), f'seconds {time.time()-t0:.0f}', flush=True)
