"""Table for Section 10.2 (unbalanced configurations) from unbalanced_results.json."""
import json, collections
d = json.load(open('results/unbalanced_results.json'))
found = {11: 28, 13: 37, 15: 48, 19: 72}
total = {11: 10, 13: 5, 15: 27, 19: 43}
G = collections.defaultdict(list)
for r in d: G[r['degree']].append(r)
rows = []
for m in sorted(total):
    R = G[m]; lo = sum(r['u_minus_E'] < 0 for r in R); hi = sum(r['u_minus_E'] > 0 for r in R)
    ex = sum(r['outcome'] == 'exact-nonPI' for r in R); pi = sum(r['outcome'] == 'PI' for r in R)
    Ns = [r['N'] for r in R]
    tested = len(R)
    note = '' if tested == total[m] else f" (of {total[m]})"
    rows.append(f"{m} & {found[m]} & {min(Ns)}--{max(Ns)} & {lo} & {hi} & {tested}{note} & {ex} & {pi}\\\\")
tab = r"""\begin{table}[ht]
\centering
\caption{Search over unbalanced feasible configurations with $1\le|u-E(k)|\le2$ and fewer nodes than the formulas of \cref{tab:compare}, with $30$ starts per configuration: number of overdetermined ($u<E$) and underdetermined ($u>E$) configurations tested, and number of configurations for which an exact solution without the PI property, or a PI solution, was found.}\label{tab:unbalanced}
\small
\begin{tabular}{@{}rccccccc@{}}
\toprule
$m$ & reported $N$ & range of $N$ & $u<E$ & $u>E$ & tested & exact, not PI & PI\\
\midrule
""" + "\n".join(rows) + r"""
\bottomrule
\end{tabular}
\end{table}
"""
open('results/tab_unbalanced.tex', 'w').write(tab); print(tab)
