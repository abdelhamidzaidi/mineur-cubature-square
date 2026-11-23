"""Tables for Section 10.3 from accuracy_results.json: equal-degree errors (FS vs tensor GL)
and the equal-N error ratios (accuracy_ratio_summary.json). Also writes accuracy_data.csv."""
import json
A = json.load(open('results/accuracy_results.json')); R = json.load(open('results/accuracy_ratio_summary.json'))
fs = {r['degree']: r for r in A['fs']}; gl = {r['degree']: r for r in A['gl']}
keys = ['f1', 'f2', 'f3', 'f4', 'f5', 'f6']
def sci(x):
    if x < 1e-35: return r'$<10^{-35}$'
    s = f"{x:.1e}"; m, e = s.split('e'); return f"${m}\\mathrm{{e}}{{{int(e)}}}$"
with open('results/accuracy_data.csv', 'w') as f:
    f.write('family,degree,N,' + ','.join(keys) + '\n')
    for fam, D in (('FS', A['fs']), ('GL', A['gl'])):
        for r in D: f.write(f"{fam},{r['degree']},{r['N']}," + ','.join(f"{r[k]:.6e}" for k in keys) + '\n')
L = [r"""\begin{table}[ht]
\centering
\caption{Absolute errors at equal degree of exactness $m$: the fully symmetric formula of this work (FS, $N$ nodes) and the tensor Gauss--Legendre formula of the same degree (GL, $(k+1)^2$ nodes). The notation $3.4\mathrm{e}{-3}$ stands for $3.4\times10^{-3}$. All sums and reference values were computed in $40$-digit arithmetic, so that errors are resolved down to about $10^{-35}$.}\label{tab:acc-degree}
\footnotesize
\setlength{\tabcolsep}{3.5pt}
\begin{tabular}{@{}rlr""" + "c" * 6 + r"""@{}}
\toprule
$m$ & rule & $N$ & $f_1$ & $f_2$ & $f_3$ & $f_4$ & $f_5$ & $f_6$\\
\midrule"""]
for m in range(5, 24, 2):
    a, b = fs[m], gl[m]
    L.append(f"{m} & FS & {a['N']} & " + ' & '.join(sci(a[k]) for k in keys) + r"\\")
    L.append(f" & GL & {b['N']} & " + ' & '.join(sci(b[k]) for k in keys) + (r"\\[2pt]" if m < 23 else r"\\"))
L.append(r"""\bottomrule
\end{tabular}
\end{table}""")
L.append(r"""
\begin{table}[ht]
\centering
\caption{Ratio of the error of the FS formula to the error of a tensor Gauss--Legendre formula with the same number of nodes, obtained by log-linear interpolation of the GL errors in $N$, over the FS formulas of degrees $9$ to $23$. Ratios below one favour the FS formulas.}\label{tab:acc-ratio}
\small
\begin{tabular}{@{}lcccccc@{}}
\toprule
 & $f_1$ & $f_2$ & $f_3$ & $f_4$ & $f_5$ & $f_6$\\
\midrule""")
for i, lab in enumerate(['minimum', 'median', 'maximum']):
    L.append(lab + ' & ' + ' & '.join(f"{R[k][i]:.2f}" for k in keys) + r'\\')
L.append(r"""\bottomrule
\end{tabular}
\end{table}""")
open('results/tab_accuracy.tex', 'w').write('\n'.join(L) + '\n')
print('\n'.join(L))
