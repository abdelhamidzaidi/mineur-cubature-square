import sys as _s; _s.set_int_max_str_digits(0)
"""Exact minimal polynomials of all unknowns from msolve's rational parametrization:
x_i = -p_i(t)/(c_i g(t)) modulo the eliminating polynomial f(t); the minimal polynomial of x_i is the
squarefree part of the characteristic polynomial of multiplication by x_i in Q[t]/(f)."""
import sys, re, ast, json, flint
def load(fn):
    s=open(fn).read()
    s=s[:s.index(']],[1,')+3] if ']],[1,' in s else s
    # isolate the parametrization part
    m=re.search(r"\[0, \[0,\s*(\d+),\s*(\d+),\s*(\[.*?\]),\s*(\[.*?\]),\s*\[1,\s*\[\[(\d+), (\[.*?\])\],\s*\[(\d+), (\[.*?\])\],\s*\[(.*)", s, re.S)
    nv,deg=int(m.group(1)),int(m.group(2)); names=ast.literal_eval(m.group(3)); lf=ast.literal_eval(m.group(4))
    f=[int(x) for x in re.findall(r'-?\d+', m.group(6))]; g=[int(x) for x in re.findall(r'-?\d+', m.group(8))]
    rest=m.group(9)
    params=re.findall(r"\[\[(\d+), (\[[^\[\]]*\])\],\s*(-?\d+)\]", rest)
    P=[([int(x) for x in re.findall(r'-?\d+', p)],int(c)) for d,p,c in params]
    return names, lf, f, g, P
def minpolys(fn):
    names, lf, f, g, P = load(fn)
    F=flint.fmpq_poly(f); G=flint.fmpq_poly(g)
    d,u,v=flint.fmpq_poly.xgcd(G,F)   # u*G+v*F=d
    assert d.degree()==0
    Ginv=u/d[0]
    n=F.degree(); out={}
    for name,(p,c) in zip(names,P):
        h=(-(flint.fmpq_poly(p))*Ginv % F)/c
        # multiplication matrix
        cols=[]; b=flint.fmpq_poly([1])
        M=flint.fmpq_mat(n,n)
        for j in range(n):
            col=(h*b)%F if j==0 else None
        rows=[]
        basis=[flint.fmpq_poly([0]*j+[1]) for j in range(n)]
        for j in range(n):
            r=(h*basis[j])%F
            for i in range(n): M[i,j]=r[i]
        cp=M.charpoly()
        # squarefree part over Q
        cpz=flint.fmpq_poly(cp)
        fac=cpz.factor()
        out[name]=[(str(fz),e) for fz,e in fac[1]]
    return names,out
if __name__=="__main__":
    names,out=minpolys(sys.argv[1])
    for k,v in out.items(): print(k, [(fl.count('x'), e) for fl,e in v])
    json.dump(out,open(sys.argv[1]+'.minpolys.json','w'),indent=1)
