import json, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
d = json.load(open('results/accuracy_results.json'))
titles = {'f1': r'$f_1=\exp(x+y)$', 'f2': r'$f_2=\cos(2x+3y+1)$', 'f3': r'$f_3=1/(1+x^2+y^2)$',
          'f4': r'$f_4=(x^2+y^2)^{3/2}$', 'f5': r'$f_5=\exp(-(4x+y)^2/2)$', 'f6': r'$f_6=\sqrt{x+y+2}$'}
fig, axs = plt.subplots(2, 3, figsize=(12, 7))
for ax, f in zip(axs.ravel(), titles):
    a = [(r['N'], r[f]) for r in d['fs']]; b = [(r['N'], r[f]) for r in d['gl'] if r['N'] <= 200]
    ax.semilogy([p[0] for p in a], [max(p[1], 1e-36) for p in a], 'o-', color='#1f4e79', ms=4, label='FS (this work)')
    ax.semilogy([p[0] for p in b], [max(p[1], 1e-36) for p in b], 's--', color='#b5651d', ms=4, label='tensor GL')
    ax.axhline(1e-35, color='gray', lw=0.8, ls=':'); ax.text(105, 2e-35, 'arithmetic floor', fontsize=7, color='gray')
    ax.set_title(titles[f], fontsize=10); ax.set_xlabel('number of nodes $N$'); ax.grid(alpha=.3); ax.set_ylim(1e-37, 1e2)
axs[0, 0].set_ylabel('absolute error'); axs[1, 0].set_ylabel('absolute error'); axs[0, 0].legend(fontsize=8)
plt.tight_layout(); plt.savefig('results/fig_accuracy.pdf')
