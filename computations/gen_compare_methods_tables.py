"""LaTeX tables of Section 11.4 from results.json."""
import json
R = json.load(open('results/compare_methods.json'))
def e(v, d=1):
    if v is None: return 'undefined'
    if v == 0: return '0'
    m, x = f"{v:.{d}e}".split('e'); return f"${m}\\times10^{{{int(x)}}}$"
def g(v): return e(v, 1) if 0 < abs(v) < 1e-3 else (f"${v:.3g}$" if v < 0 else f"{v:.3g}")
names = {'this work (PI)': 'this work', 'Witherden-Vincent (PI)': 'Witherden--Vincent', 'Diallo-Worku (PI, u=E+1)': 'Diallo--Worku$^{\\dagger}$',
         '25 nodes, interior, negative weight': '$25$ nodes, $w_0<0$', '25 nodes, positive, exterior node': '$25$ nodes, exterior',
         'tensor Gauss-Legendre 6x6': 'tensor GL $6\\times6$', 'Tchakaloff compression of GL 24x24': 'Tchakaloff'}
L = []
for r in R['degree11']:
    L.append(f"{names[r['name']]} & {r['N']} & {g(r['min_w'])} & {g(r['sum_abs_w'])} & {r['max_coord']:.3f} & {e(r['L'])} & {e(r['err_exp'])} & {e(r['err_pole'])} & {e(r['err_sqrt'])} & {e(r['err_kink'])}\\\\")
open('results/tab_cmp11_rows.tex', 'w').write('\n'.join(L) + '\n')
L = []; last = None
for r in R['same_N']:
    nm = {'this work': 'this work', 'Diallo-Worku': 'Diallo--Worku', 'Witherden-Vincent': 'Witherden--Vincent'}[r['name']]
    first = f"{r['degree']} & {r['N']}" if r['degree'] != last else " & "
    if last is not None and r['degree'] != last: L.append('\\addlinespace')
    last = r['degree']
    L.append(f"{first} & {nm} & {g(r['min_w'])} & {e(r['L'])} & {e(r['err_exp'])} & {e(r['err_pole'])} & {e(r['err_sqrt'])}\\\\")
open('results/tab_cmpN_rows.tex', 'w').write('\n'.join(L) + '\n')
P = {(r['name'], r['degree']): r for r in R['precision']}
L = []
for nm, lab in (('this work (110-digit centre)', 'this work, $110$-digit centres'), ('Diallo-Worku hp file', 'Diallo--Worku, high-precision files'),
                ('Witherden-Vincent file', 'Witherden--Vincent, PyFR files'), ('Diallo-Worku double file', 'Diallo--Worku, double-precision files')):
    a, b = P.get((nm, 11)), P.get((nm, 21))
    fa = (lambda r: '$<10^{-80}$' if r['moment_error'] < 1e-80 else e(r['moment_error']))
    L.append(f"{lab} & {fa(a) if a else '--'} & {fa(b) if b else '--'}\\\\")
open('results/tab_cmpprec_rows.tex', 'w').write('\n'.join(L) + '\n')
print('written: results/tab_cmp11_rows.tex, results/tab_cmpN_rows.tex, results/tab_cmpprec_rows.tex')
