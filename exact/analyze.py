"""Run msolve on the exact moment system of a configuration; report the number of complex solutions
(degree of the ideal when zero-dimensional), all real solutions, and those giving PI formulas."""
import sys, subprocess, re, json
from fractions import Fraction as Fr
from mksys import build, to_msolve
import os; MS=os.environ.get('MSOLVE','msolve')
def parse_val(t):
    t=t.strip()
    m=re.fullmatch(r'(-?\d+)\s*/\s*2\^(\d+)',t)
    if m: return Fr(int(m.group(1)),2**int(m.group(2)))
    return Fr(int(t))
def run(k,cfg,threads=8,timeout=3000,sat=False):
    V,eqs=build(k,cfg,sat); fn=f"sys_k{k}_{''.join(map(str,cfg))}{'_sat' if sat else ''}.ms"; to_msolve(V,eqs,fn)
    names=[str(v) for v in V]
    r=subprocess.run([MS,'-f',fn,'-o',fn+'.par','-P','1','-t',str(threads)],capture_output=True,text=True,timeout=timeout)
    head=open(fn+'.par').read()[:300]
    nums=re.findall(r'-?\d+',head)
    r=subprocess.run([MS,'-f',fn,'-o',fn+'.real','-t',str(threads)],capture_output=True,text=True,timeout=timeout)
    s=open(fn+'.real').read().replace('\n','')
    if s.startswith('[1,') or s.startswith('[-1'):
        return dict(names=names, status=s[:40])
    boxes=re.findall(r'\[\[(.*?)\]\]',s)  # each solution: [[lo,hi],[lo,hi],...]
    sols=[]
    for b in re.findall(r'\[(\[[^\[\]]*\](?:,\s*\[[^\[\]]*\])*)\]',s):
        iv=re.findall(r'\[([^\[\]]*)\]',b)
        if len(iv)!=len(names): continue
        sol=[]
        for p in iv:
            lo,hi=p.split(','); sol.append((parse_val(lo),parse_val(hi)))
        sols.append(sol)
    def pi(sol):
        d=dict(zip(names,sol)); ok=True
        for n,(lo,hi) in d.items():
            if n.startswith('W') and not lo>0: ok=False
            if n.startswith('A') and not (lo>0 and hi<1): ok=False
        for n in names:
            if n.startswith('S3'):
                i=n[1:]; S=d['S'+i]; P=d['P'+i]
                Sm=(S[0]+S[1])/2; Pm=(P[0]+P[1])/2; disc=Sm*Sm-4*Pm
                if disc<=0: ok=False; continue
                import math
                r1=(float(Sm)+math.sqrt(float(disc)))/2; r2=(float(Sm)-math.sqrt(float(disc)))/2
                if not (0<r2<r1<1): ok=False
        # distinct orbits of same type (approx)
        return ok
    pis=[s_ for s_ in sols if pi(s_)]
    return dict(names=names, header=nums[:4], n_real=len(sols), n_pi=len(pis),
                pi=[{n:float((lo+hi)/2) for n,(lo,hi) in zip(names,s_)} for s_ in pis],
                real=[{n:float((lo+hi)/2) for n,(lo,hi) in zip(names,s_)} for s_ in sols])
if __name__=="__main__":
    k=int(sys.argv[1]); cfg=tuple(int(c) for c in sys.argv[2].split(','))
    res=run(k,cfg,sat=len(sys.argv)>3)
    print({kk:vv for kk,vv in res.items() if kk not in ('real',)})
    json.dump(res,open(f"res_k{k}_{''.join(map(str,cfg))}.json",'w'),indent=1,default=str)
