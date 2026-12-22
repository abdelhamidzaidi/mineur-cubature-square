"""Figure 3 of the paper: absolute error against the number of nodes for the six test integrands.
Each panel has its own logarithmic error range, so that the decay is visible for every integrand.
Input: results/accuracy_data.csv (40-digit errors written by accuracy.py). Output: results/fig_accuracy.pdf."""
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator

plt.rcParams.update({'font.size': 9, 'axes.titlesize': 9, 'axes.labelsize': 9, 'legend.fontsize': 8,
                     'xtick.labelsize': 7, 'ytick.labelsize': 7, 'axes.spines.top': False,
                     'axes.spines.right': False, 'legend.frameon': False, 'pdf.fonttype': 42})
rows = list(csv.DictReader(open('results/accuracy_data.csv')))
titles = {'f1': r'$f_1=\exp(x+y)$', 'f2': r'$f_2=\cos(2x+3y+1)$', 'f3': r'$f_3=1/(1+x^2+y^2)$',
          'f4': r'$f_4=(x^2+y^2)^{3/2}$', 'f5': r'$f_5=\exp(-(4x+y)^2/2)$', 'f6': r'$f_6=\sqrt{x+y+2}$'}
fs = sorted([r for r in rows if r['family'] == 'FS'], key=lambda r: int(r['N']))
gl = sorted([r for r in rows if r['family'] == 'GL'], key=lambda r: int(r['N']))
fig, axs = plt.subplots(2, 3, figsize=(7.2, 4.8))
for ax, f in zip(axs.ravel(), titles):
    xa = [int(r['N']) for r in fs]; ya = [float(r[f]) for r in fs]
    xb = [int(r['N']) for r in gl]; yb = [float(r[f]) for r in gl]
    ax.semilogy(xa, ya, 'o-', color='#1F4E79', ms=3.2, lw=1.3, label='FS (this work)', zorder=3)
    ax.semilogy(xb, yb, 's--', color='#B5651D', ms=3.2, lw=1, label='tensor GL')
    lo, hi = min(ya + yb), max(ya + yb)
    pad = 10 ** (0.08 * np.log10(hi / lo) + 0.3)
    ax.set_ylim(lo / pad, hi * pad)
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=6))
    ax.set_xlim(-5, 205); ax.set_title(titles[f], loc='left'); ax.set_xlabel('number of nodes $N$')
for a in axs[:, 0]:
    a.set_ylabel('absolute error')
axs[0, 0].legend(loc='upper right')
fig.tight_layout(w_pad=1.2, h_pad=1.0)
fig.savefig('results/fig_accuracy.pdf', bbox_inches='tight')
