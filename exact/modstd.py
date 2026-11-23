"""Deterministic Groebner bases over Q with Singular's modStd(I,1) (final verification tests enabled):
for each configuration, dim, vdim (number of complex solutions counted with multiplicity), and the basis written to file."""
import sys, subprocess, time, sympy as sp
from mksys import build
def run(k,cfg,timeout=3600):
    V,eqs=build(k,cfg)
    ps=[str(sp.expand(sp.fraction(sp.together(e))[0])).replace('**','^') for e in eqs]
    tag=f"k{k}_{''.join(map(str,cfg))}"
    s=f'''LIB "modstd.lib";
ring r=0,({','.join(map(str,V))}),dp;
ideal I={','.join(ps)};
ideal G=modStd(I,1);
int d=dim(G); int v=vdim(G);
print("DIM"); print(d); print("VDIM"); print(v);
write(":w gb_{tag}.txt",G);
quit;
'''
    open(f'ms_{tag}.sing','w').write(s)
    t0=time.time()
    o=subprocess.run(['Singular','-q',f'ms_{tag}.sing'],capture_output=True,text=True,timeout=timeout).stdout.split()
    d=int(o[o.index('DIM')+1]); v=int(o[o.index('VDIM')+1])
    return d,v,round(time.time()-t0,1)
if __name__=="__main__":
    k=int(sys.argv[1]); cfg=tuple(int(c) for c in sys.argv[2].split(','))
    print(k,cfg,run(k,cfg),flush=True)
