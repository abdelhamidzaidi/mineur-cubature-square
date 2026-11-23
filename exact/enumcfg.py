import sys
def I(d): return 0 if d<0 else (d//2+2)**2//4
def K(d): return 0 if d<0 else (d//2+1)*(d//2+2)//2
def feasible(k,n0,n1,n2,n3):
    return n0+n1+n2+n3>=I(k) and n1+n3>=I(k-2) and n2+n3>=I(k-2) and n3>=I(k-4) and n1+n2+2*n3>=K(k-1)
def configs(k,Nmax):
    out=[]
    for n0 in (0,1):
        for n3 in range(0,Nmax//8+1):
            for n1 in range(0,Nmax//4+1):
                for n2 in range(0,Nmax//4+1):
                    N=n0+4*n1+4*n2+8*n3
                    if N<=Nmax and feasible(k,n0,n1,n2,n3): out.append((N,n0+2*n1+2*n2+3*n3-I(2*k),(n0,n1,n2,n3)))
    return sorted(out)
if __name__=="__main__":
    k=int(sys.argv[1]); Nmax=int(sys.argv[2])
    for c in configs(k,Nmax): print(c)
