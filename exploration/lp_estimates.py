import numpy as np, json, sys
from numpy.polynomial import legendre as L
from scipy.optimize import linprog
import mpmath as mp
"""Section 9.3: grid-based LP estimates of the optimal constant C*(Q) (estimates, not bounds)."""
def rule(k):
    rows=[l.strip().split(',') for l in open(f"data/nodes_degree{2*k+1:02d}.csv") if l[0] not in '#x']
    return np.array([[float(a) for a in r] for r in rows])
def run(k,extra,ng=41):
    m=2*k+1; n=m+1+extra; Rn=rule(k)
    # invariant basis: P_a(x)P_b(y)+P_b(x)P_a(y), a,b even, a>=b, a+b<=n, a+b>=m+1 (lower terms irrelevant)
    B=[(a,b) for a in range(0,n+1,2) for b in range(0,a+1,2) if m+1<=a+b<=n]
    # grid on fundamental domain 0<=y<=x<=1 (Chebyshev-like clustering)
    t=(1-np.cos(np.linspace(0,np.pi,ng)))/2
    G=np.array([(x,y) for x in t for y in t if y<=x+1e-12])
    def coef(a,b):
        c=np.zeros((n+1,n+1)); c[a,b]+=1; c[b,a]+=1; return c
    # objective: R[p]=I[p]-Q[p]; I of Legendre product = 4 if a=b=0 else 0 -> zero here (a+b>=m+1>0)
    obj=[]; A=[]
    for (a,b) in B:
        c=coef(a,b)
        Qv=np.sum(Rn[:,2]*L.legval2d(Rn[:,0],Rn[:,1],c))
        obj.append(-(0-Qv))  # maximize R -> minimize -R
    rows=[]
    for i in range(m+2):
        j=m+1-i
        col=[]
        for (a,b) in B:
            c=coef(a,b); d=L.legder(L.legder(c,i,axis=0),j,axis=1) if True else None
            col.append(L.legval2d(G[:,0],G[:,1],d))
        M=np.array(col).T
        rows.append(M); rows.append(-M)
    A=np.vstack(rows); bvec=np.ones(A.shape[0])
    res=linprog(np.array(obj),A_ub=A,b_ub=bvec,bounds=[(None,None)]*len(B),method='highs')
    x=res.x; val=-res.fun
    # rigorous-ish rescale: true max of |d^alpha p| on fine grid of full square
    tf=np.linspace(-1,1,401); X,Y=np.meshgrid(tf,tf); mx=0
    c=sum(xi*coef(a,b) for xi,(a,b) in zip(x,B))
    for i in range(m+2):
        d=L.legder(L.legder(c,i,axis=0),m+1-i,axis=1)
        mx=max(mx,np.abs(L.legval2d(X,Y,d)).max())
    return val, val/mx
if __name__=="__main__":
    sh={r['m']:(r['m'],r['N'],float(r['L']),float(r['first'])) for r in json.load(open('results/error_constants.json'))}
    for k in [int(a) for a in sys.argv[1].split(',')]:
        m=2*k+1
        out=[]
        for e in [0,2,4,8,12,16]:
            try: v,vs=run(k,e); out.append((e,vs))
            except Exception as ex: out.append((e,str(ex)[:30]))
        print("m=%d L=%.3e U=%.3e  LP estimates:"%(m,sh[m][2],sh[m][3]),["e=%d:%.3e"%(e,v) if isinstance(v,float) else (e,v) for e,v in out],flush=True)
