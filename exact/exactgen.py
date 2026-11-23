"""Radical expressions for a formula given minimal polynomials that split into quadratics over Q(sqrt(D)),
and exact verification of all moment equations."""
import json, sys, sympy as sp
x=sp.symbols('x')
def radical(minpoly, value, D):
    f=sp.sympify(minpoly.replace('^','**'))
    for g,_ in sp.factor_list(f, extension=sp.sqrt(D) if D else None)[1]:
        for r in sp.solve(g,x):
            if abs(complex(sp.N(r,40))-value)<1e-9: return sp.radsimp(r)
    return None
def verify(k, orbits):
    """orbits: list of (type, W, A or u, None or v); exact check of all moment equations."""
    def mu(t,A,B,r,s):
        if t==0: return 1 if r==s==0 else 0
        if t==1: return sp.Rational(1,2)*((A**r if s==0 else 0)+(A**s if r==0 else 0))
        if t==2: return A**(r+s)
        return sp.Rational(1,2)*(A**r*B**s+A**s*B**r)
    ok=True
    for r in range(k+1):
        for s in range(r+1):
            if r+s>k: continue
            d=sum(W*mu(t,A,B,r,s) for t,W,A,B in orbits)-sp.Rational(4,(2*r+1)*(2*s+1))
            if abs(sp.N(d,100))>1e-80: ok=False; print('FAIL',(r,s)); continue
            m=sp.minimal_polynomial(d,x)
            ok &= (m==x)
    return ok
