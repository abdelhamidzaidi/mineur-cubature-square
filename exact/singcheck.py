"""Deterministic check with Singular: Groebner basis over Q, dimension and vector-space dimension (number of
complex solutions with multiplicity) of the moment system of each configuration."""
import sys, subprocess, json, sympy as sp
from enumcfg import configs
from mksys import build
def check(k,cfg):
    V,eqs=build(k,cfg)
    ps=[str(sp.expand(sp.fraction(sp.together(e))[0])).replace('**','^') for e in eqs]
    s=f"ring r=0,({','.join(map(str,V))}),dp; ideal I={','.join(ps)}; ideal G=std(I); print(dim(G)); print(vdim(G)); quit;\n"
    open('/tmp/c.sing','w').write(s)
    o=subprocess.run(['Singular','-q','/tmp/c.sing'],capture_output=True,text=True,timeout=3000).stdout.split()
    return int(o[0]), int(o[1])
if __name__=="__main__":
    k=int(sys.argv[1]); out=[]
    cfgs=[c for N,du,c in configs(k,int(sys.argv[2]))] if len(sys.argv)==3 else [tuple(int(x) for x in sys.argv[3].split(','))]
    for c in cfgs:
        d,v=check(k,c); print(k,c,'dim',d,'vdim',v,flush=True); out.append((c,d,v))
    if len(sys.argv)==6:
        from verdict import conclude
        conclude([(f'dim == {sys.argv[4]}', out[0][1]==int(sys.argv[4])), (f'vdim == {sys.argv[5]}', out[0][2]==int(sys.argv[5]))])
