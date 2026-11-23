import sys, json, time, numpy as np
from search import Prob, solve
from search_common import configs
k=int(sys.argv[1]); Ns=[int(x) for x in sys.argv[2].split(',')]; tries=int(sys.argv[3]); out=sys.argv[4]
t0=time.time(); res=None
cs=[c for c in configs(k) if c[0] in Ns]
# round-robin in chunks so every configuration gets attempts early
chunk=25; done={c:0 for c in cs}; seed=1000
while res is None and min(done.values())<tries:
    for c in cs:
        if done[c]>=tries: continue
        N,n0,n1,n2,n3=c; seed+=1
        ok,z,nr,tr=solve(k,(n0,n1,n2,n3),chunk,seed=seed)
        done[c]+=chunk
        print(f"k={k} N={N} cfg={(n0,n1,n2,n3)} ok={ok} res={nr:.1e} info={tr} done={done[c]} t={time.time()-t0:.0f}s",flush=True)
        if ok:
            res=(N,(n0,n1,n2,n3),list(map(float,z))); json.dump({str(k):res},open(out,'w')); break
print("RESULT",k,res and res[0],res and res[1],flush=True)
