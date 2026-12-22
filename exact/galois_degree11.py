"""Theorem 9.2: irreducibility of the septic and a Frobenius element of cycle type (2,5) modulo 17."""
import flint, sympy as sp
c=[-1419144,25506556,-183939960,692307380,-1482474750,1821078875,-1195540500,324930375]
f=flint.fmpz_poly(c)
fac=f.factor(); print('factorization over Z:', fac)
x=sp.symbols('x'); F=sum(ci*x**i for i,ci in enumerate(c))
D=sp.discriminant(F,x); print('discriminant factors:', sp.factorint(D))
p=17; assert D%p and c[-1]%p
cc,fp=flint.nmod_poly(c,p).factor(); degs=sorted(h.degree() for h,_ in fp); print('mod 17 factor degrees:', degs)
from verdict import conclude
irr = len(fac[1]) == 1 and fac[1][0][1] == 1 and fac[1][0][0].degree() == 7
conclude([('chi irreducible over Z (one factor of degree 7)', irr), ('17 divides neither disc nor leading coefficient', bool(D % p) and bool(c[-1] % p)),
          ('factor degrees mod 17 are [2, 5] (all multiplicities 1)', degs == [2, 5] and all(e == 1 for _, e in fp))])
