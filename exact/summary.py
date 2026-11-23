import json, math, glob
from enumcfg import configs
from mksys import build
from parsereal import real_solutions, classify
from math import factorial as fa
rows=[]
def info(k,cfg):
    V,_=build(k,cfg); names=[str(v) for v in V]
    tag=''.join(map(str,cfg))
    for fn in (f'run_k{k}_{tag}.ms.out', f'sys_k{k}_{tag}.ms.real'):
        try: s=open(fn).read()
        except FileNotFoundError: continue
        if s.strip().startswith('[-1]'): return dict(status='none')
        sols=real_solutions(fn,names)
        perm=fa(cfg[1])*fa(cfg[2])*fa(cfg[3])
        cl=[classify(x) for x in sols]
        realn=sum(1 for c in cl if c[0])//perm; pos=sum(1 for c in cl if c[0] and c[1])//perm; pi=sum(1 for c in cl if all(c))//perm
        deg=None
        for pf in (f'sys_k{k}_{tag}.ms.par', f'run_k{k}_{tag}.ms.par'):
            try:
                import re; h=open(pf).read()[:200]; nums=re.findall(r'-?\d+',h); deg=int(nums[3])
            except Exception: pass
        return dict(status='zero-dim', complex=deg, formulas=None if deg is None else deg//perm, real_nodes=realn, positive=pos, PI=pi)
    return dict(status='not computed')
out=[]
for k,Nmax in ((4,20),(5,28),(6,36)):
    for N,du,cfg in configs(k,Nmax):
        if du>0: out.append(dict(m=2*k+1,N=N,du=du,cfg=cfg,status='positive-dimensional (not treated)')); continue
        d=info(k,cfg); d.update(m=2*k+1,N=N,du=du,cfg=cfg); out.append(d)
for r in out: print(r)
json.dump(out,open('summary.json','w'),indent=1)
