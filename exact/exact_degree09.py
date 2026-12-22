"""Section 9.3: exact verification of the explicit degree-9 formula, configuration (0,1,2,1).
W1..W4 are total orbit weights; a1..a3 squared coordinates of the axis and diagonal orbits;
a4, b4 squared coordinates of the orbit O3(a,b). All nine moment equations are checked in exact arithmetic."""
import json, sympy as sp
x=sp.symbols('x')
E={k:sp.sympify(v) for k,v in json.load(open('exact_degree09_0121.json')).items()}
def mu(tp,A,B,r,s):
    if tp==1: return sp.Rational(1,2)*(A**r*(1 if s==0 else 0)+A**s*(1 if r==0 else 0))
    if tp==2: return A**(r+s)
    return sp.Rational(1,2)*(A**r*B**s+A**s*B**r)
orb=[(1,E['W1'],E['a1'],None),(2,E['W2'],E['a2'],None),(2,E['W3'],E['a3'],None),(3,E['W4'],E['a4'],E['b4'])]
ok=True
for r in range(5):
    for s in range(r+1):
        if r+s>4: continue
        d=sum(W*mu(tp,A,B,r,s) for tp,W,A,B in orb)-sp.Rational(4,(2*r+1)*(2*s+1))
        m=sp.minimal_polynomial(d,x); print((2*r,2*s), m); ok &= (m==x)
print('all moment equations exact:', ok)
from verdict import conclude
conclude([('all nine moment equations vanish exactly', bool(ok))])
