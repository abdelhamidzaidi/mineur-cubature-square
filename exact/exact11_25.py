import json, sympy as sp
from exactgen import radical, verify
D=3967
mpj=json.load(open('sys_k5_1221.ms.par.minpolys.json'))
res=json.load(open('res_k5_1221.json'))
seen=set(); out=[]; oks=[]
for s in res['real']:
    key=round(s['W0'],6)
    if key in seen: continue
    seen.add(key)
    ex={n:radical(mpj[n][0][0], s[n], D) for n in s}
    S,P=ex['S30'],ex['P30']; u=(S+sp.sqrt(S**2-4*P))/2; v=(S-sp.sqrt(S**2-4*P))/2
    orbs=[(0,ex['W0'],None,None),(1,ex['W10'],ex['A10'],None),(1,ex['W11'],ex['A11'],None),(2,ex['W20'],ex['A20'],None),(2,ex['W21'],ex['A21'],None),(3,ex['W30'],sp.radsimp(u),sp.radsimp(v))]
    ok=verify(5,orbs); oks.append(bool(ok))
    print('formula W0=%.6f'%s['W0'], 'exact:',ok)
    for n,v_ in ex.items(): print('  ',n,'=',v_)
    out.append({n:str(v_) for n,v_ in ex.items()})
json.dump(out,open('exact_degree11_25nodes.json','w'),indent=1)
from verdict import conclude
conclude([('two formulas verified', len(out) == 2), ('both formulas satisfy all twelve moment equations exactly', all(oks) and len(oks) == 2)])
