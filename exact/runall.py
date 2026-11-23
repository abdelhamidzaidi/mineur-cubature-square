import sys, json, subprocess, time
from enumcfg import configs
from mksys import build, to_msolve
import os; MS=os.environ.get('MSOLVE','msolve')
k=int(sys.argv[1]); Nmax=int(sys.argv[2]); sat=len(sys.argv)>3
res=[]
for N,du,cfg in configs(k,Nmax):
    V,eqs=build(k,cfg,sat); fn=f"run_k{k}_{''.join(map(str,cfg))}{'_sat' if sat else ''}.ms"; to_msolve(V,eqs,fn)
    t0=time.time()
    try:
        r=subprocess.run([MS,'-f',fn,'-o',fn+'.out','-t','8'],capture_output=True,text=True,timeout=1800)
        out=open(fn+'.out').read().replace('\n','')
    except subprocess.TimeoutExpired: out='TIMEOUT'
    head=out[:60]
    print(N,du,cfg,round(time.time()-t0,1),'s',head,flush=True)
    res.append(dict(N=N,du=du,cfg=cfg,head=head))
json.dump(res,open(f'runall_k{k}{"_sat" if sat else ""}.json','w'),indent=1)
