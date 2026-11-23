"""Table of the non-PI formulas with real nodes among the minimal and 28-node configurations, with
certified enclosures (Arb) of the quantities that violate the PI conditions."""
import json, re, os
items=[(9,20,'0,2,1,1','sys_k4_0211.ms.par'),(11,25,'1,2,2,1','sys_k5_1221.ms.par'),(11,28,'0,1,2,2','sys_k5_0122.ms.par'),
       (11,28,'0,3,0,2','sys_k5_0302.ms.par'),(13,36,'0,2,3,2','run_k6_0232.ms.par'),(13,36,'0,3,2,2','run_k6_0322.ms.par')]
def short(ball):
    m=re.match(r'\[([-0-9.e]+) \+/- ([0-9.e-]+)\]',ball)
    if not m: return ball
    v=float(m.group(1)); t=f"{v:.6g}"
    if 'e' in t: b,e=t.split('e'); t=f"{b}\\times10^{{{int(e)}}}"
    return t
rows=[]
for m,N,cfg,pf in items:
    fn=pf+'.certified_real.json'
    if not os.path.exists(fn): rows.append(f"{m} & {N} & $({cfg})$ & \\multicolumn{{2}}{{l}}{{not available}}\\\\"); continue
    R=json.load(open(fn)); seen=set()
    for r in R:
        if not r['real_nodes'] or (r['positive'] and r['interior']): continue
        # identify formula by multiset of weights
        key=tuple(sorted(short(v) for k,v in r['values'].items() if k.startswith('W')))
        if key in seen: continue
        seen.add(key)
        viol=[]
        for n in r['notes']:
            mm=re.match(r'(W\w+)<0',n)
            if mm: viol.append(f"${mm.group(1)[0]}={short(r['values'][mm.group(1)])}<0$")
            mm=re.match(r'(A\w+)>1',n)
            if mm:
                nm=mm.group(1); kind='axis' if nm[1]=='1' else 'diagonal'
                viol.append(f"{kind} orbit with $A={short(r['values'][nm])}>1$")
            mm=re.match(r'orbit (\d+): a\^2>1',n)
            if mm:
                i=mm.group(1); S=float(short(r['values']['S'+i])); P=float(short(r['values']['P'+i])); a2=(S+(S*S-4*P)**0.5)/2
                viol.append(f"orbit $\\Orb_3$ with $a^2={a2:.6g}>1$")
        rows.append(f"{m} & {N} & $({cfg})$ & {'; '.join(viol)} & {'weight' if not r['positive'] else ''}{', ' if (not r['positive'] and not r['interior']) else ''}{'exterior node' if not r['interior'] else ''}\\\\")
tab=r"""\begin{table}[ht]
\centering
\caption{FS formulas with real nodes that are not PI, among the configurations of \cref{tab:exact} with the minimal node counts and with $28$ nodes for degree $11$. For each formula the quantities that violate the PI conditions are given; they are certified by Arb ball arithmetic, the values shown being rounded midpoints of balls computed with $2000$-bit precision and stored, printed to $20$ digits, with radius below $10^{-19}$. ``Exterior node'' means a node strictly outside the closed square; no formula has a node on its boundary.}\label{tab:nonpi}
\small
\begin{tabular}{@{}rrcp{7.2cm}l@{}}
\toprule
$m$ & $N$ & configuration & violated condition (certified) & type\\
\midrule
""" + "\n".join(rows) + r"""
\bottomrule
\end{tabular}
\end{table}
"""
open('tab_nonpi.tex','w').write(tab); print(tab)
