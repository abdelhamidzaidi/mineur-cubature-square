import json
R=json.load(open('summary.json'))
V=json.load(open('verification.json'))
rows=[]
for r in R:
    if r['status'].startswith('positive'): continue
    key=f"{r['m']}:{''.join(map(str,r['cfg']))}"
    ver=V.get(key,'M')
    c='$('+','.join(map(str,r['cfg']))+')$'
    du=f"${r['du']}$" if r['du']<0 else '$0$'
    if r['status']=='none': rest='$\\emptyset$ & -- & -- & -- & --'
    else:
        rest=f"{r['complex']} & 0 & {r['real_nodes']} & {r['positive']} & {r['PI']}"
    rows.append(f"{r['m']} & {r['N']} & {c} & {du} & {ver} & {rest}\\\\")
tab=r"""\begin{table}[ht]
\centering
\caption{Complete solution of the moment systems of the feasible configurations with few nodes and $u\le E(k)$; configurations with $u>E(k)$ give positive-dimensional systems and are not included. Columns: $u-E(k)$; the computations establishing the result, as defined in \cref{subsec:exact-method} (D: deterministic Gröbner basis over $\Q$; P: verified rational parametrization and certified classification of the real solutions; M: msolve only; M2: msolve and Singular's \texttt{modStd}); the number $D$ of complex solutions ($\emptyset$: inconsistent system), which equals $\operatorname{vdim}I_c$; the number of degenerate solutions; and the numbers of formulas, that is, of $H_c$-orbits of nondegenerate solutions, with real nodes, with real nodes and positive weights, and PI. A dash means that the column does not apply because the system has no complex solution; a zero means that solutions exist but none of the stated kind. Every feasible configuration with fewer nodes than the minimum, and every one with the minimal node count and $u\le E(k)$, is listed; configurations not in the table were not needed for the results of \cref{subsec:minimal}.}\label{tab:exact}
\small
\setlength{\tabcolsep}{4pt}
\begin{tabular}{@{}rrcrlrrccc@{}}
\toprule
$m$ & $N$ & $(n_0,n_1,n_2,n_3)$ & $u-E$ & verified by & $D$ & degen. & real nodes & positive & PI\\
\midrule
""" + "\n".join(rows) + r"""
\bottomrule
\end{tabular}
\end{table}
"""
open('tab_exact.tex','w').write(tab)
print(tab[-1600:])
