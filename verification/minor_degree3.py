import sympy as sp, itertools
xs=sp.symbols('x0:4'); ys=sp.symbols('y0:4'); ws=sp.symbols('w0:4')
def mom(i,j): return 0 if (i%2 or j%2) else sp.Rational(4,(i+1)*(j+1))
mons=[(i,j) for i in range(4) for j in range(4-i)]
F=[sum(w*x**i*y**j for w,x,y in zip(ws,xs,ys))-mom(i,j) for i,j in mons]
V=list(ws)+list(xs)+list(ys)
a=1/sp.sqrt(3)
# node order: (a,a),(a,-a),(-a,a),(-a,-a)
pt={**{w:1 for w in ws}, xs[0]:a,ys[0]:a, xs[1]:a,ys[1]:-a, xs[2]:-a,ys[2]:a, xs[3]:-a,ys[3]:-a}
J=sp.Matrix(F).jacobian(V).subs(pt)
names=[str(v) for v in V]
best=None
for drop in itertools.combinations(range(12),2):
    keep=[c for c in range(12) if c not in drop]
    d=sp.nsimplify(sp.simplify(J[:,keep].det()))
    if d!=0:
        best=(drop,d); break
print("monomial order:",mons)
print("dropped columns:",[names[c] for c in best[0]],"det =",best[1])
# also a symmetric-looking choice: drop y2,y3
for drop in [(10,11),(9,11),(8,11)]:
    keep=[c for c in range(12) if c not in drop]
    print("drop",[names[c] for c in drop],"det =",sp.nsimplify(sp.simplify(J[:,keep].det())))
from verdict import conclude
conclude([('det of the 10x10 minor equals -2^14*sqrt(3)/3^7', sp.simplify(best[1] - (-2**14*sp.sqrt(3)/3**7)) == 0)])
