"""Theorem 9.2: irreducibility of the septic and a Frobenius element of cycle type (2,5) modulo 17."""
import flint, sympy as sp
c=[-1419144,25506556,-183939960,692307380,-1482474750,1821078875,-1195540500,324930375]
f=flint.fmpz_poly(c)
fac=f.factor(); print('factorization over Z:', fac)
x=sp.symbols('x'); F=sum(ci*x**i for i,ci in enumerate(c))
D=sp.discriminant(F,x); print('discriminant factors:', sp.factorint(D))
p=17; assert D%p and c[-1]%p
cc,fp=flint.nmod_poly(c,p).factor(); print('mod 17 factor degrees:', sorted(h.degree() for h,_ in fp))
