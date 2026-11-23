"""Generate paper/tab_results.tex (Tables: node counts, certification, margins; node figure)
and paper/tab_nodes.tex (appendix, values rounded to 20 significant digits) from the
certificates, cert_table.json and data/orbits_degreeXX.csv."""
import json, glob, mpmath as mp
mp.mp.dps = 60
T = {r['m']: r for r in json.load(open('results/cert_table.json'))}
def I(d): return 0 if d < 0 else (d // 2 + 2) ** 2 // 4
def M(k): return (k + 1) * (k + 2) // 2 + (k + 1) // 2
def B(k): return M(k) + (1 if k % 4 == 2 else 0)
def Nstar(k):
    E = I(2 * k); n3 = I(k - 4); n0 = (E - n3) % 2; return 2 * E + 2 * n3 - n0
def sci(x, d=1):
    x = mp.mpf(x)
    if x == 0: return "0"
    e = int(mp.floor(mp.log10(abs(x)))); m = x / mp.mpf(10) ** e
    if round(float(m), d) >= 10: m /= 10; e += 1
    return f"${float(m):.{d}f}\\times10^{{{e}}}$"
orb = {}
for f in sorted(glob.glob('data/orbits_degree*.csv')):
    deg = int(f[-6:-4]); rows = []
    for line in open(f):
        if line[0] in '#t': continue
        t, a, b, w, W = line.strip().split(','); rows.append((int(t), mp.mpf(a), mp.mpf(b), mp.mpf(w)))
    orb[deg] = rows
def down(v, d=3):
    v = mp.mpf(v); e = int(mp.floor(mp.log10(abs(v)))) - d + 1; q = mp.floor(v / mp.mpf(10) ** e) * mp.mpf(10) ** e
    return mp.nstr(q, d, strip_zeros=False)
def delta(rows):
    return max([0] + [a if t == 1 else (2 * a if t == 2 else (a + b if t == 3 else 0)) for t, a, b, w in rows])
WV = {5: 8, 7: 12, 9: 20, 11: 28, 13: 37, 15: 48, 17: 60, 19: 72, 21: 85}
DW = {5: 8, 7: 12, 9: 20, 11: 28, 13: 37, 15: 48, 17: 57, 19: 72, 21: 85, 23: 101}
MI = {1: 1, 3: 4, 5: 9, 7: 13}
ms = sorted(T)
crow, crt, mar = [], [], []
NMIN = {1: '1$^{a}$', 3: '4$^{a}$', 5: '8$^{a}$', 7: '12$^{a}$', 9: '20$^{b}$', 11: '28$^{b}$', 13: '37$^{c}$'}
for m in ms:
    k = (m - 1) // 2; r = T[m]; N = r['N']
    crow.append(f"{m} & {-(-(m + 1) * (m + 2) // 6)} & {M(k)} & {B(k)} & {Nstar(k)} & {NMIN.get(m, '?')} & {MI.get(m, '--')} & {WV.get(m, '--')} & {DW.get(m, '--')} & {N} & {(k + 1) ** 2}\\\\")
    n0, n1, n2, n3 = r['cfg']
    crt.append(f"{m} & {N} & $({n0},{n1},{n2},{n3})$ & {r['u']} & {sci(r['res'])} & {sci(r['ratio'])} & {sci(r['hw'])} & {sci(r['mon_box'])}\\\\")
    dash = lambda v: '--' if v is None else down(v)
    mar.append(f"{m} & {down(r['minw'])} & {dash(r['minc'])} & {dash(r['bdist'])} & {dash(r['dab'])} & {dash(r['sep'])} & {mp.nstr(delta(orb[m]), 4)} & {(str(int(round(float(r['cond'])))) if float(r['cond'])>=100 else mp.nstr(mp.mpf(r['cond']), 3))}\\\\")
tab = r"""\begin{table}[ht]
\centering
\caption{Node counts for degree $m=2k+1$. Columns 2--6 are counts, not formulas: Mineur's enumerative count $\lceil N_{\mathrm{E}}(m)\rceil$ of \eqref{eq:mineur-count}, Möller's lower bound $M(k)$ for all formulas on $\Om$, the lower bound $B(k)$ of \cref{thm:bound} for all FS formulas, the smallest node count $N^*(k)$ of a balanced feasible configuration (\cref{thm:balanced}), which is not a lower bound for FS formulas, and the minimal number $N_{\min}$ of nodes of an FS formula with positive weights and nodes in the closed square, where it is proved, with the scope of the proof: (a) unconditional, from \cref{thm:bound} and an explicit formula; (b) deterministic exact computation, \cref{thm:minimal}; (c) multimodular computation, \cref{prop:minimal13}; a question mark means that the minimum is not known. Columns 7--11 are node counts of actual formulas: Mineur's formulas, the FS PI formulas of Witherden and Vincent (WV) and of Diallo and Worku (DW), the certified FS PI formulas of this work, and the tensor Gauss--Legendre formula (GL). A dash means that the reference gives no formula of this degree.}\label{tab:compare}
\small
\setlength{\tabcolsep}{4.5pt}
\begin{tabular}{@{}rcccccccccc@{}}
\toprule
 & \multicolumn{5}{c}{Counts and lower bounds} & \multicolumn{5}{c}{Formulas} \\
\cmidrule(lr){2-6}\cmidrule(lr){7-11}
$m$ & $\lceil N_{\mathrm{E}}\rceil$ & $M$ & $B$ & $N^*$ & $N_{\min}$ & Mineur & WV & DW & This work & GL\\
\midrule
""" + "\n".join(crow) + r"""
\bottomrule
\end{tabular}
\end{table}

\begin{table}[ht]
\centering
\caption{Interval certification of the computed formulas (\cref{thm:krawczyk}). Here $u=E(k)$ is the size of the square system, $\|F(z_0)\|_\infty$ the residual at the centre in the basis $\psi_{ij}$, $\rho$ the largest ratio between the radius of a component of $K(X)$ about $z_0$ and the box radius $r=10^{-60}$ (inclusion holds when $\rho<1$), \emph{half-width} the largest half-width of the stored outward-rounded enclosure of the exact zero, and the last column a rigorous bound, valid for every point of the enclosure, for the error of the expanded formula on every monomial $x^iy^j$ with $i+j\le m$.}\label{tab:cert}
\small
\begin{tabular}{@{}rrcrcccc@{}}
\toprule
$m$ & $N$ & $(n_0,n_1,n_2,n_3)$ & $u$ & $\|F(z_0)\|_\infty$ & $\rho$ & half-width & monomial error\\
\midrule
""" + "\n".join(crt) + r"""
\bottomrule
\end{tabular}
\end{table}

\begin{table}[ht]
\centering
\caption{Certified margins of the formulas of \cref{tab:cert}, valid for the exact formulas. Lower bounds are given for the smallest node weight, the smallest orbit coordinate, the distance $1-\max a$ of the nodes to the boundary of $\Om$, the smallest difference $a-b$ over the orbits $\Orb_3(a,b)$, and the smallest distance (maximum norm) between the generators of two orbits of the same type. The last two columns give $\delta=\max_i(|x_i|+|y_i|)$, used in \eqref{eq:explicit}, and the spectral condition number of the Jacobian of \eqref{eq:system} at the solution.}\label{tab:margins}
\small
\begin{tabular}{@{}rccccccc@{}}
\toprule
$m$ & $\min w_i$ & $\min$ coord. & $1-\max a$ & $\min(a-b)$ & separation & $\delta$ & $\cond$\\
\midrule
""" + "\n".join(mar) + r"""
\bottomrule
\end{tabular}
\end{table}

\begin{figure}[ht]
\centering
\includegraphics[width=\textwidth]{fig_nodes.pdf}
\caption{Node sets of some of the computed formulas. Markers distinguish the orbit types $\Orb_0$ (star), $\Orb_1$ (square), $\Orb_2$ (diamond) and $\Orb_3$ (disc); the marker area is proportional to the node weight.}\label{fig:nodes}
\end{figure}
"""
i1 = tab.index('\\begin{table}[ht]\n\\centering\n\\caption{Interval certification'); i2 = tab.index('\\begin{figure}')
open('results/tab_results.tex', 'w').write(tab[:i1] + tab[i2:])
open('results/tab_cert.tex', 'w').write(tab[i1:i2])
L = [r"""\begin{small}
\begin{longtable}{@{}lll@{}}
\caption{Orbit generators and node weights of the computed formulas, rounded to $20$ significant digits for display. The node weight $w$ is the weight of each node of the orbit; the total weight of the orbit is $W_o=|o|\,w$ with $|o|=1,4,4,8$ for the types $\Orb_0,\dots,\Orb_3$. Values to $50$ digits and rigorous enclosures are given in the supplementary files.}\label{tab:nodes}\\
\toprule
Orbit & Generator & Node weight $w$\\
\midrule
\endfirsthead
\toprule
Orbit & Generator & Node weight $w$\\
\midrule
\endhead
\bottomrule
\endfoot"""]
for m in ms:
    L.append(r"\multicolumn{3}{@{}l}{\textit{Degree %d, $N=%d$}}\\[1pt]" % (m, T[m]['N']))
    for t, a, b, w in orb[m]:
        n = lambda v: mp.nstr(v, 20, strip_zeros=False)
        if t == 0: L.append(r"$\Orb_0$ & $(0,0)$ & %s\\" % n(w))
        elif t == 3: L.append(r"$\Orb_3$ & $a=%s,\ b=%s$ & %s\\" % (n(a), n(b), n(w)))
        else: L.append(r"$\Orb_%d$ & $a=%s$ & %s\\" % (t, n(a), n(w)))
    L.append(r"\midrule")
L[-1] = ""
L.append(r"\end{longtable}" + "\n" + r"\end{small}")
open('results/tab_nodes.tex', 'w').write("\n".join(L))
print("ok")
