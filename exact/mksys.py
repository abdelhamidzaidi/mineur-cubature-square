"""Moment system of a fully symmetric formula of degree 2k+1 in exact form (for msolve / Singular).
Unknowns: total orbit weights W, squared coordinates A (O1, O2), and S=u+v, P=uv for O3 (u,v squared coords).
Equations: sum_o W_o mu_o(r,s) = 4/((2r+1)(2s+1)), 0<=s<=r, r+s<=k."""
import sys, sympy as sp
from sympy.polys.polyfuncs import symmetrize
def build(k, cfg, sat=False):
    n0,n1,n2,n3 = cfg
    u,v = sp.symbols('u v')
    orbs=[]; V=[]
    for i in range(n0): W=sp.Symbol(f'W0'); orbs.append((0,W,None,None)); V.append(W)
    for i in range(n1): W,A=sp.symbols(f'W1{i} A1{i}'); orbs.append((1,W,A,None)); V+=[W,A]
    for i in range(n2): W,A=sp.symbols(f'W2{i} A2{i}'); orbs.append((2,W,A,None)); V+=[W,A]
    for i in range(n3): W,S,P=sp.symbols(f'W3{i} S3{i} P3{i}'); orbs.append((3,W,S,P)); V+=[W,S,P]
    eqs=[]
    for r in range(k+1):
        for s in range(r+1):
            if r+s>k: continue
            lhs=0
            for t,W,A,B in orbs:
                if t==0: mu=1 if r==s==0 else 0
                elif t==1: mu=sp.Rational(1,2)*((A**r if s==0 else 0)+(A**s if r==0 else 0))
                elif t==2: mu=A**(r+s)
                else:
                    e=sp.Rational(1,2)*(u**r*v**s+u**s*v**r)
                    sym,rem=symmetrize(sp.expand(e),u,v,formal=True)[0], None
                    expr=symmetrize(sp.expand(e),u,v,formal=True)
                    poly,rest,defs=expr[0],expr[1],expr[2]
                    sub={d[0]:(A if d[1]==u+v else B) for d in defs}
                    mu=poly.subs(sub)
                lhs+=W*mu
            eqs.append(sp.expand(lhs-sp.Rational(4,(2*r+1)*(2*s+1))))
    if sat:
        T=sp.Symbol('T'); prod=1
        for t,W,A,B in orbs:
            prod*=W
            if t==3: prod*=(A**2-4*B)*B
            if t in (1,2): prod*=A
        eqs.append(sp.expand(T*prod-1)); V.append(T)
    return V, eqs
def to_msolve(V, eqs, fn):
    lines=[','.join(map(str,V)),'0']
    ps=[]
    for e in eqs:
        e=sp.together(e); n,d=sp.fraction(e); ps.append(str(sp.expand(n)).replace('**','^'))
    with open(fn,'w') as f: f.write('\n'.join(lines)+'\n'+',\n'.join(ps)+'\n')
if __name__=="__main__":
    k=int(sys.argv[1]); cfg=tuple(int(c) for c in sys.argv[2].split(',')); sat=len(sys.argv)>3 and sys.argv[3]=='sat'
    V,eqs=build(k,cfg,sat); fn=f"sys_k{k}_{''.join(map(str,cfg))}{'_sat' if sat else ''}.ms"
    to_msolve(V,eqs,fn); print(fn, len(V), 'vars', len(eqs), 'eqs')
