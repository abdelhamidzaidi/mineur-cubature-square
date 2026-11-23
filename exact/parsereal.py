import re, sys, math
from fractions import Fraction as Fr
from mksys import build
def parse_val(t):
    t=t.strip(); m=re.fullmatch(r'(-?\d+)\s*/\s*2\^(\d+)',t)
    return Fr(int(m.group(1)),2**int(m.group(2))) if m else Fr(int(t))
def real_solutions(fn, names):
    s=open(fn).read().replace('\n','')
    sols=[]
    for b in re.findall(r'\[(\[[^\[\]]*\](?:,\s*\[[^\[\]]*\])*)\]',s):
        iv=re.findall(r'\[([^\[\]]*)\]',b)
        if len(iv)!=len(names): continue
        sols.append({n:float((parse_val(p.split(',')[0])+parse_val(p.split(',')[1]))/2) for n,p in zip(names,iv)})
    return sols
def classify(sol):
    """real nodes? positive weights? interior?"""
    realnodes=True; inside=True; pos=True
    for n,v in sol.items():
        if n.startswith('W') and v<=0: pos=False
        if n.startswith('A'):
            if v<=0: realnodes=False
            elif v>=1: inside=False
        if n.startswith('S3'):
            i=n[1:]; S=v; P=sol['P'+i]; d=S*S-4*P
            if d<=0 or P<=0 or S<=0: realnodes=False
            else:
                r1=(S+math.sqrt(d))/2
                if r1>=1: inside=False
    return realnodes,pos,inside
if __name__=="__main__":
    k=int(sys.argv[1]); cfg=tuple(int(c) for c in sys.argv[2].split(','))
    V,_=build(k,cfg); names=[str(v) for v in V]
    sols=real_solutions(f"run_k{k}_{''.join(map(str,cfg))}.ms.out",names)
    from collections import Counter
    print(len(sols), Counter(classify(s) for s in sols))
    for s in sols:
        if classify(s)[0]: print(classify(s), {k_:round(v,4) for k_,v in s.items()})
