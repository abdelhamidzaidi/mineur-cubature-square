"""Deterministic Groebner basis over Q (Singular slimgb, exact rational arithmetic, no modular reconstruction):
dim and vdim of the moment ideal of a configuration."""
import sys, subprocess, time, sympy as sp
from mksys import build
k=int(sys.argv[1]); cfg=tuple(int(c) for c in sys.argv[2].split(',')); alg=sys.argv[3] if len(sys.argv)>3 else 'slimgb'
V,eqs=build(k,cfg)
ps=[str(sp.expand(sp.fraction(sp.together(e))[0])).replace('**','^') for e in eqs]
tag=f"k{k}_{''.join(map(str,cfg))}"
open(f'det_{tag}.sing','w').write(f'''ring r=0,({','.join(map(str,V))}),dp;
ideal I={','.join(ps)};
ideal G={alg}(I);
print("DIM"); print(dim(G)); print("VDIM"); print(vdim(G));
write(":w detgb_{tag}.txt",G);
quit;
''')
t0=time.time()
o=subprocess.run(['Singular','-q',f'det_{tag}.sing'],capture_output=True,text=True).stdout.split()
print(k,cfg,alg,'dim',o[o.index('DIM')+1],'vdim',o[o.index('VDIM')+1],round(time.time()-t0,1),'s',flush=True)
