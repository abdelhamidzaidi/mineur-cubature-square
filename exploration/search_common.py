import numpy as np, itertools, sys, json
from numpy.polynomial import legendre as L
from scipy.optimize import least_squares

def I(d):
    if d<0: return 0
    t=d//2; return (t+2)**2//4

def basis_idx(k):
    return [(i,j) for i in range(k+1) for j in range(i+1) if i+j<=k]

def legvals(x,n):
    # P_0..P_n at x (array)
    P=np.zeros((n+1,)+np.shape(x)); P[0]=1
    if n>=1: P[1]=x
    for l in range(1,n):
        P[l+1]=((2*l+1)*x*P[l]-l*P[l-1])/(l+1)
    return P

def phi_matrix(k,X,Y):
    # rows: basis functions, cols: points ; normalized symmetric Legendre
    idx=basis_idx(k); n=2*k
    PX=legvals(X,n); PY=legvals(Y,n)
    M=[]
    for (i,j) in idx:
        a,b=2*i,2*j
        c=np.sqrt((2*a+1)*(2*b+1))/2  # orthonormal on square
        v=c*(PX[a]*PY[b]+PX[b]*PY[a])/ (2 if a==b else np.sqrt(2))
        M.append(v)
    return np.array(M)

def rhs(k):
    r=np.zeros(len(basis_idx(k))); r[0]=4*0.5  # int of orthonormal phi_00 = 1/2 * 4 =2
    return r

def consistent(k,n0,n1,n2,n3):
    return (n0+n1+n2+n3>=I(k) and n1+n3>=I(k-2) and n2+n3>=I(k-2) and n3>=I(k-4)
            and n1+n2+2*n3>=I(k-1)+I(k-3))

def configs(k):
    E=I(2*k)
    out=[]
    for n0 in (0,1):
        for n3 in range(0,E//3+1):
            for n1 in range(0,(E-n0-3*n3)//2+1):
                rem=E-n0-3*n3-2*n1
                if rem<0 or rem%2: continue
                n2=rem//2
                if consistent(k,n0,n1,n2,n3):
                    out.append((n0+4*n1+4*n2+8*n3,n0,n1,n2,n3))
    return sorted(out)

def unpack(z,cfg):
    n0,n1,n2,n3=cfg; p=0; X=[];Y=[];W=[]
    if n0: W.append(z[p]); X.append(0.);Y.append(0.); p+=1
    for _ in range(n1): W.append(z[p]); X.append(z[p+1]); Y.append(0.); p+=2
    for _ in range(n2): W.append(z[p]); X.append(z[p+1]); Y.append(z[p+1]); p+=2
    for _ in range(n3): W.append(z[p]); X.append(z[p+1]); Y.append(z[p+2]); p+=3
    return np.array(X),np.array(Y),np.array(W)

def resid(z,k,cfg):
    X,Y,W=unpack(z,cfg)
    return phi_matrix(k,X,Y)@W - rhs(k)

def bounds(cfg):
    n0,n1,n2,n3=cfg; lo=[];hi=[]
    if n0: lo+=[0];hi+=[4]
    for _ in range(n1): lo+=[0,0];hi+=[4,1]
    for _ in range(n2): lo+=[0,0];hi+=[4,1]
    for _ in range(n3): lo+=[0,0,0];hi+=[4,1,1]
    return np.array(lo),np.array(hi)

def solve(k,cfg,tries=200,seed=0,tol=1e-13):
    rng=np.random.default_rng(seed); lo,hi=bounds(cfg)
    best=None
    for t in range(tries):
        z0=lo+(hi-lo)*rng.random(len(lo))
        # weights initial ~ total 4 spread
        try:
            r=least_squares(resid,z0,args=(k,cfg),bounds=(lo,hi),xtol=1e-15,ftol=1e-15,gtol=1e-15,max_nfev=4000)
        except Exception as e:
            continue
        nr=np.linalg.norm(r.fun)
        if best is None or nr<best[0]: best=(nr,r.x)
        if nr<tol:
            X,Y,W=unpack(r.x,cfg)
            # strict interior & positivity & distinct, n3 a!=b
            ok = np.all(W>1e-12) and np.all(X<1-1e-12) and np.all(Y<1-1e-12) and np.all(X>1e-10)
            if ok: return True,r.x,nr,t
    return False,(best[1] if best else None),(best[0] if best else None),tries

if __name__=="__main__":
    for k in range(int(sys.argv[1]),int(sys.argv[2])+1):
        cs=configs(k)
        print("k",k,"deg",2*k+1,"E",I(2*k),"dimPk",(k+1)*(k+2)//2,"Moller",(k+1)*(k+2)//2+(k+1)//2,"#cfg",len(cs),"minN",cs[0][0],flush=True)
