import numpy as np, sys, json, time
from scipy.optimize import least_squares
from search_common import I, basis_idx, configs

def legvd(x,n):
    P=np.zeros((n+1,len(x))); D=np.zeros_like(P); P[0]=1
    if n>=1: P[1]=x; D[1]=1
    for l in range(1,n):
        P[l+1]=((2*l+1)*x*P[l]-l*P[l-1])/(l+1)
        D[l+1]=D[l-1]+(2*l+1)*P[l]
    return P,D

class Prob:
    def __init__(s,k,cfg):
        s.k=k; s.cfg=cfg; idx=basis_idx(k)
        A=np.array([2*i for i,j in idx]); B=np.array([2*j for i,j in idx])
        s.A,s.B=A,B
        s.c=np.sqrt((2*A+1)*(2*B+1))/2/np.where(A==B,2,np.sqrt(2))
        s.r=np.zeros(len(idx)); s.r[0]=2.0
        n0,n1,n2,n3=cfg; s.no=n0+n1+n2+n3
        # layout: weights first (no), then positions
        s.types=[0]*n0+[1]*n1+[2]*n2+[3]*n3
        s.npos=n1+n2+2*n3; s.nv=s.no+s.npos
    def pts(s,z):
        W=z[:s.no]; p=z[s.no:]; X=[];Y=[];j=0
        for t in s.types:
            if t==0: X.append(0.);Y.append(0.)
            elif t==1: X.append(p[j]);Y.append(0.);j+=1
            elif t==2: X.append(p[j]);Y.append(p[j]);j+=1
            else: X.append(p[j]);Y.append(p[j+1]);j+=2
        return W,np.array(X),np.array(Y)
    def F(s,z):
        W,X,Y=s.pts(z); n=2*s.k
        PX,_=legvd(X,n); PY,_=legvd(Y,n)
        Phi=s.c[:,None]*(PX[s.A]*PY[s.B]+PX[s.B]*PY[s.A])
        return Phi@W-s.r
    def J(s,z):
        W,X,Y=s.pts(z); n=2*s.k
        PX,DX=legvd(X,n); PY,DY=legvd(Y,n); A,B,c=s.A,s.B,s.c[:,None]
        Phi=c*(PX[A]*PY[B]+PX[B]*PY[A]); Fx=c*(DX[A]*PY[B]+DX[B]*PY[A]); Fy=c*(PX[A]*DY[B]+PX[B]*DY[A])
        Jm=np.zeros((len(s.r),s.nv)); Jm[:,:s.no]=Phi; j=s.no
        for o,t in enumerate(s.types):
            if t==1: Jm[:,j]=W[o]*Fx[:,o]; j+=1
            elif t==2: Jm[:,j]=W[o]*(Fx[:,o]+Fy[:,o]); j+=1
            elif t==3: Jm[:,j]=W[o]*Fx[:,o]; Jm[:,j+1]=W[o]*Fy[:,o]; j+=2
        return Jm
    def admissible(s,z,eps=1e-10):
        W,X,Y=s.pts(z)
        if np.any(W<=eps): return False
        P=z[s.no:]
        if np.any(P<=eps) or np.any(P>=1-eps): return False
        for o,t in enumerate(s.types):
            if t==3 and abs(X[o]-Y[o])<1e-7: return False
        key=[(t,round(X[o],7),round(Y[o],7)) for o,t in enumerate(s.types)]
        key=[(t,)+tuple(sorted(v[1:])) if t==3 else v for v,t in zip(key,s.types)]
        return len(set(key))==len(key)

def reason(P,z):
    W,X,Y=P.pts(z); p=z[P.no:]
    r=[]
    if np.any(W<=0): r.append('negw')
    if np.any(np.abs(p)>=1): r.append('ext')
    if np.any(np.abs(p)<1e-10): r.append('degen')
    if not r: r.append('other')
    return '+'.join(r)

def init(P,rng):
    W=rng.dirichlet(np.ones(P.no))*2.0  # sum of orbit*phi00 weights ~ rhs 2? phi00=1/2 -> sum W =4
    W=W*2
    pos=[]
    for t in P.types:
        if t==1 or t==2: pos.append(rng.uniform(0.05,0.95))
        elif t==3:
            a,b=sorted(rng.uniform(0.05,0.95,2)); pos+= [b,a]
    return np.concatenate([W,pos])

def solve(k,cfg,tries,seed=0,tol=1e-12):
    P=Prob(k,cfg); rng=np.random.default_rng(seed); best=(np.inf,None); why=set()
    for t in range(tries):
        z0=init(P,rng)
        try:
            r=least_squares(P.F,z0,jac=P.J,method='lm',xtol=1e-15,ftol=1e-15,gtol=1e-15,max_nfev=80*P.nv)
        except Exception: continue
        nr=np.linalg.norm(r.fun)
        if nr<tol and P.admissible(r.x): return True,r.x,nr,t
        if nr<tol: why.add(reason(P,r.x))
        if nr<best[0]: best=(nr,r.x)
    return False,best[1],best[0],(tries,sorted(why))

if __name__=="__main__":
    k0,k1,tries=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]); extra=int(sys.argv[4]) if len(sys.argv)>4 else 10**9
    res={}
    for k in range(k0,k1+1):
        t0=time.time(); found=None; cs=configs(k)
        for c in cs:
            N,n0,n1,n2,n3=c
            if N>cs[0][0]+extra: break
            ok,z,nr,tr=solve(k,(n0,n1,n2,n3),tries,seed=k)
            print(f"  k={k} N={N} cfg={(n0,n1,n2,n3)} ok={ok} res={nr:.1e} tries={tr} t={time.time()-t0:.0f}s",flush=True)
            if ok: found=(N,(n0,n1,n2,n3),list(map(float,z))); break
        print("k",k,"deg",2*k+1,"found",found and found[0],"cfg",found and found[1],flush=True)
        res[k]=found; json.dump(res,open(f"fast_{k0}_{k1}.json","w"))
