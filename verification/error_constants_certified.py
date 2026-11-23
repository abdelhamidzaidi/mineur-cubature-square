"""Rigorous enclosures of the constants of Table 12 (Section 10) for the exact formulas, computed in outward-rounded
interval arithmetic (mpmath.iv, 60 digits) over the certified enclosures stored in certificates/:
  L(Q)  = sum_j |R[x^{m+1-j} y^j]| / ((m+1-j)! j!)                       (proven lower bound for C*(Q), eq. (10.2))
  C1(Q) = (4(2^{m+3}-2)/((m+2)(m+3)) + 4 delta^{m+1}) / (m+1)!,  delta = max_i (|x_i|+|y_i|)   (first constant of (10.1))
  C2    = 2^{m+4}/(m+1)!                                                   (second constant of (10.1), exact rational)
Printed values: L rounded down, C1 and C2 rounded up, to three significant digits, so that each printed lower bound
is below, and each printed upper bound above, the exact value. Writes results/error_constants_certified.json."""
import json, glob, mpmath as mp
iv = mp.iv; iv.dps = 60; mp.mp.dps = 60
SIZE = {0: 1, 1: 4, 2: 4, 3: 8}
def X(pair): return iv.mpf([pair[0], pair[1]])
def nodes(c):
    t = c['orbit_types']; e = [X(p) for p in c['enclosure']]; no = len(t); j = no; out = []
    for o, ty in enumerate(t):
        w = e[o] / SIZE[ty]
        if ty == 0: pts = [(iv.mpf(0), iv.mpf(0))]
        elif ty == 1: a = e[j]; j += 1; pts = [(a, iv.mpf(0)), (-a, iv.mpf(0)), (iv.mpf(0), a), (iv.mpf(0), -a)]
        elif ty == 2: a = e[j]; j += 1; pts = [(s * a, r * a) for s in (1, -1) for r in (1, -1)]
        else:
            a, b = e[j], e[j + 1]; j += 2
            pts = [(s * p, r * q) for (p, q) in ((a, b), (b, a)) for s in (1, -1) for r in (1, -1)]
        out += [(x, y, w) for x, y in pts]
    return out
def mom(i, j): return iv.mpf(0) if (i % 2 or j % 2) else iv.mpf(4) / ((i + 1) * (j + 1))
def absI(v): return iv.mpf([0, max(abs(v.a), abs(v.b))]) if v.a <= 0 <= v.b else iv.mpf([min(abs(v.a), abs(v.b)), max(abs(v.a), abs(v.b))])
def down(v): return mp.nstr(mp.mpf(v) * (1 - mp.mpf(10) ** -3) if v > 0 else v, 3)
def sig3(v, up):
    e = int(mp.floor(mp.log10(v))); s = mp.mpf(10) ** (e - 2)
    q = (mp.ceil if up else mp.floor)(mp.mpf(v) / s) * s
    return mp.nstr(q, 3), q
rows = []
for f in sorted(glob.glob('certificates/certificate_degree*.json')):
    c = json.load(open(f)); m = c['degree']; n = m + 1; nd = nodes(c)
    L = iv.mpf(0)
    for i in range(n + 1):
        R = mom(i, n - i) - sum((w * x ** i * y ** (n - i) for x, y, w in nd), iv.mpf(0))
        L += absI(R) / (mp.factorial(i) * mp.factorial(n - i))
    delta = max(mp.mpf(absI(x).b) + mp.mpf(absI(y).b) for x, y, w in nd)
    C1 = (iv.mpf(4) * (iv.mpf(2) ** (m + 3) - 2) / ((m + 2) * (m + 3)) + 4 * iv.mpf(delta) ** n) / mp.factorial(n)
    C2 = iv.mpf(2) ** (m + 4) / mp.factorial(n)
    Ls, Lq = sig3(L.a, False); C1s, _ = sig3(C1.b, True); C2s, C2q = sig3(C2.b, True)
    rows.append(dict(m=m, N=c['N'], L_lower=Ls, L_enclosure=[mp.nstr(mp.mpf(L.a), 15), mp.nstr(mp.mpf(L.b), 15)], C1_upper=C1s,
                     delta_upper=mp.nstr(delta, 12), C2_upper=C2s, ratio_C2_over_L=sig3((C2 / L).b, True)[0]))
    print(rows[-1], flush=True)
json.dump(rows, open('results/error_constants_certified.json', 'w'), indent=1)
def tex(v):
    m_ = mp.mpf(v); e = int(mp.floor(mp.log10(m_))); return f"${mp.nstr(m_ / mp.mpf(10) ** e, 3, strip_zeros=False)}\\times10^{{{e}}}$"
with open('results/tab_optimal_rows.tex', 'w') as g:
    for r in rows: g.write(f"{r['m']} & {r['N']} & {tex(r['L_lower'])} & {tex(r['C1_upper'])} & {tex(r['C2_upper'])} & {tex(r['ratio_C2_over_L'])}\\\\\n")
