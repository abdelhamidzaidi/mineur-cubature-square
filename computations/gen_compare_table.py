"""LaTeX table (Section 10.1) from compare_published.json."""
import json
R = json.load(open('results/compare_published.json'))
ab = {'identical': 'identical', 'same configuration, different solution': 'other solution', 'different configuration': 'other configuration'}
c = lambda t: '$(' + ','.join(map(str, t)) + ')$'
rows = []
for r in R:
    dw, wv = r['DW'], r['WV']
    rels = [x['relation'] for x in (dw, wv) if x and x['N'] == r['N']]
    status = 'known' if 'identical' in rels else 'new'
    dws = '--' if not dw else f"{c(dw['cfg'])} & {ab[dw['relation']]}"
    if not dw: dws = '-- & --'
    if not wv: wvs = '-- & --'
    elif wv['N'] != r['N']: wvs = f"{c(wv['cfg'])} & $N={wv['N']}$"
    else: wvs = f"{c(wv['cfg'])} & {ab[wv['relation']]}"
    rows.append(f"{r['m']} & {r['N']} & {c(r['ours'])} & {dws} & {wvs} & {status}\\\\")
tab = r"""\begin{table}[ht]
\centering
\caption{Comparison of the certified formulas with the published fully symmetric PI formulas of Diallo and Worku (DW) and of Witherden and Vincent (WV) having the same degree. For each published formula the configuration $(n_0,n_1,n_2,n_3)$ is given, together with its relation to ours: \emph{identical} (all generators and node weights agree to the precision of the published data, $5\times10^{-51}$ for DW and $5\times10^{-39}$ for WV), \emph{other solution} (same configuration, generators differing by more than $0.2$), or \emph{other configuration}. The last column marks as new the formulas that differ from every published formula with the same number of nodes.}\label{tab:identity}
\small
\setlength{\tabcolsep}{4pt}
\begin{tabular}{@{}rrcclclc@{}}
\toprule
 & & & \multicolumn{2}{c}{Diallo--Worku} & \multicolumn{2}{c}{Witherden--Vincent} & \\
\cmidrule(lr){4-5}\cmidrule(lr){6-7}
$m$ & $N$ & this work & configuration & relation & configuration & relation & status\\
\midrule
""" + "\n".join(rows) + r"""
\bottomrule
\end{tabular}
\end{table}
"""
open('results/tab_identity.tex', 'w').write(tab); print(tab)
