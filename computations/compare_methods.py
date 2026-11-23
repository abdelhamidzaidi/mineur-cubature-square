"""Comparison of the constructions discussed in Section 11.3 on selected integrands (80-digit arithmetic).
Formulas: this work (certified centres, 110 digits), Witherden-Vincent (PyFR files), Diallo-Worku (high-precision
and double-precision files), the two 25-node FS formulas of degree 11 (exact, Prop. 9.4), tensor Gauss-Legendre,
a Tchakaloff-compressed positive rule of degree 11, Radon's 7-point formula, Mineur's 9- and 13-point formulas.
Usage (from the root of the supplementary archive):
  python3 computations/compare_methods.py <DW 'published-results/sqr' dir> <PyFR 'quadrules/quad' dir>
The published data are not redistributed; see compare_published.py for the repositories. Writes results/compare_methods.json."""
import json, glob, sys, mpmath as mp, numpy as np, sympy as sp
from scipy.optimize import nnls
mp.mp.dps = 80
DWDIR, WVDIR = sys.argv[1], sys.argv[2]
SIZE = {0: 1, 1: 4, 2: 4, 3: 8}

def expand(types, W, coords):
    pts = []; j = 0
    for t, Wo in zip(types, W):
        w = Wo / SIZE[t]
        if t == 0: P = [(0, 0)]
        elif t == 1: a = coords[j]; j += 1; P = [(a, 0), (-a, 0), (0, a), (0, -a)]
        elif t == 2: a = coords[j]; j += 1; P = [(s * a, r * a) for s in (1, -1) for r in (1, -1)]
        else:
            a, b = coords[j], coords[j + 1]; j += 2
            P = [(s * p, r * q) for (p, q) in ((a, b), (b, a)) for s in (1, -1) for r in (1, -1)]
        pts += [(mp.mpf(x), mp.mpf(y), w) for x, y in P]
    return pts

def ours(m):
    c = json.load(open(f'certificates/certificate_degree{m:02d}.json'))
    z = [mp.mpf(v) for v in c['centre']]; n = len(c['orbit_types'])
    return expand(c['orbit_types'], z[:n], z[n:])

def wv(m):
    f = glob.glob(f'{WVDIR}/witherden-vincent-n*-d{m}-sp.txt')
    return [tuple(mp.mpf(v) for v in l.split()[:3]) for l in open(f[0])] if f else None

def dw(m, hp=True):
    f = glob.glob(f'{DWDIR}/{"expanded_hp" if hp else "expanded"}/(degree,nodes)=({m},*).csv')
    if not f: return None
    out = []
    for l in open(f[0]).read().split('\n')[1:]:
        if l.strip(): out.append(tuple(mp.mpf(v) for v in l.split(',')[:3]))
    return out

def minimal25(which):
    d = json.load(open('exact/results/exact_degree11_25nodes.json'))
    s3967 = sp.sqrt(3967)
    E = {k: sp.sympify(v) for k, v in d[0].items()}
    if which == 'exterior': E = {k: v.subs(s3967, -s3967) for k, v in E.items()}
    ev = lambda k: mp.mpf(sp.N(E[k], 90))
    S, P = ev('S30'), ev('P30'); disc = mp.sqrt(S * S - 4 * P)
    a, b = mp.sqrt((S + disc) / 2), mp.sqrt((S - disc) / 2)
    types = [0, 1, 1, 2, 2, 3]
    W = [ev('W0'), ev('W10'), ev('W11'), ev('W20'), ev('W21'), ev('W30')]
    co = [mp.sqrt(ev('A10')), mp.sqrt(ev('A11')), mp.sqrt(ev('A20')), mp.sqrt(ev('A21')), a, b]
    return expand(types, W, co)

def gauss(n):
    x, w = zip(*[(mp.mpf(xi), mp.mpf(wi)) for xi, wi in zip(*mp.gauss_quadrature(n, 'legendre'))]) if hasattr(mp, 'gauss_quadrature') else (None, None)
    return [(xi, yj, wi * wj) for xi, wi in zip(x, w) for yj, wj in zip(x, w)]

def gl_nodes(n):
    # Newton on Legendre polynomials in 80 digits
    xs, ws = [], []
    for i in range(1, n + 1):
        x = mp.cos(mp.pi * (i - mp.mpf(1) / 4) / (n + mp.mpf(1) / 2))
        for _ in range(100):
            p0, p1 = mp.mpf(1), x
            for k in range(2, n + 1): p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1); dx = p1 / dp; x -= dx
            if abs(dx) < mp.mpf(10) ** -78: break
        xs.append(x); ws.append(2 / ((1 - x * x) * dp * dp))
    return [(xi, yj, wi * wj) for xi, wi in zip(xs, ws) for yj, wj in zip(xs, ws)]

def tchakaloff(m, n=24):
    """positive rule of degree m with at most dim P_m nodes, selected from the n x n Gauss-Legendre grid by NNLS
    (Caratheodory-Tchakaloff compression), then the weights recomputed in 80 digits on the selected support"""
    G = gl_nodes(n)
    X = np.array([[float(x), float(y)] for x, y, _ in G]); w0 = np.array([float(w) for _, _, w in G])
    from numpy.polynomial.legendre import legval
    basis = [(i, j) for i in range(m + 1) for j in range(m + 1 - i)]
    def L(k, t): c = np.zeros(k + 1); c[k] = 1; return legval(t, c)
    A = np.array([L(i, X[:, 0]) * L(j, X[:, 1]) for i, j in basis])
    b = A @ w0
    wt, res = nnls(A, b, maxiter=50 * A.shape[1])
    sel = np.nonzero(wt > 1e-14)[0]
    # refine the weights on the support in 80 digits (least squares on the moment equations)
    def Lm(k, t):
        p0, p1 = mp.mpf(1), t
        if k == 0: return p0
        for q in range(2, k + 1): p0, p1 = p1, ((2 * q - 1) * t * p1 - (q - 1) * p0) / q
        return p1
    M = mp.matrix([[Lm(i, G[s][0]) * Lm(j, G[s][1]) for s in sel] for i, j in basis])
    rhs = mp.matrix([4 if (i, j) == (0, 0) else 0 for i, j in basis])
    wq = mp.lu_solve(M.T * M, M.T * rhs)
    return [(G[s][0], G[s][1], wq[k]) for k, s in enumerate(sel)], float(res)

def radon7():
    r = mp.sqrt(mp.mpf(14) / 15); s = mp.sqrt(mp.mpf(3) / 5); t = mp.sqrt(mp.mpf(1) / 3)
    return [(0, 0, mp.mpf(8) / 7), (0, r, mp.mpf(20) / 63), (0, -r, mp.mpf(20) / 63)] + \
           [(sx * s, sy * t, mp.mpf(5) / 9) for sx in (1, -1) for sy in (1, -1)]

def mineur9():
    y, z = mp.sqrt((7 - mp.sqrt(14)) / 15), mp.sqrt((7 + mp.sqrt(14)) / 15)
    return expand([0, 3], [mp.mpf(8) / 7, 8 * mp.mpf(5) / 14], [z, y])

def mineur13():
    y, z = mp.sqrt(mp.mpf(3) / 5 - 3 * mp.sqrt(186) / 155), mp.sqrt(mp.mpf(3) / 5 + 3 * mp.sqrt(186) / 155)
    u = mp.sqrt(mp.mpf(12) / 35)
    return expand([0, 1, 3], [mp.mpf(4) / 81, 4 * mp.mpf(49) / 81, 8 * mp.mpf(31) / 162], [u, z, y])

# integrands, chosen to separate the properties of the formulas
F = {
 'exp': (lambda x, y: mp.exp(x + y), (mp.e - 1 / mp.e) ** 2),
 'pole': (lambda x, y: 1 / (mp.mpf('1.1') - x), 2 * mp.log(21)),
 'sqrt': (lambda x, y: mp.sqrt((1 - x * x) * (1 - y * y)) if abs(x) <= 1 and abs(y) <= 1 else mp.nan, (mp.pi / 2) ** 2),
 'kink': (lambda x, y: (x * x + y * y) ** mp.mpf(1.5), None),
 'exp21': (lambda x, y: mp.exp(2 * x + y), mp.sinh(2) * (mp.e - 1 / mp.e)),
 'exp12': (lambda x, y: mp.exp(x + 2 * y), mp.sinh(2) * (mp.e - 1 / mp.e)),
}
F['kink'] = (F['kink'][0], mp.mpf(8) / 5 * mp.quad(lambda t: mp.sec(t) ** 5, [0, mp.pi / 4]))

def Q(pts, f):
    try: return mp.fsum(w * f(x, y) for x, y, w in pts)
    except (ValueError, TypeError): return mp.nan

def props(pts):
    W = [w for _, _, w in pts]
    out_ = sum(1 for x, y, _ in pts if max(abs(x), abs(y)) > 1)
    return dict(N=len(pts), min_w=float(min(W)), sum_abs_w=float(mp.fsum(abs(w) for w in W)), exterior_nodes=out_,
                max_coord=float(max(max(abs(x), abs(y)) for x, y, _ in pts)))

def moment_err(pts, m):
    e = mp.mpf(0)
    for i in range(m + 1):
        for j in range(m + 1 - i):
            ex = 0 if (i % 2 or j % 2) else mp.mpf(4) / ((i + 1) * (j + 1))
            e = max(e, abs(mp.fsum(w * x ** i * y ** j for x, y, w in pts) - ex))
    return e

def LQ(pts, m):
    s = mp.mpf(0)
    for j in range(m + 2):
        i = m + 1 - j
        ex = 0 if (i % 2 or j % 2) else mp.mpf(4) / ((i + 1) * (j + 1))
        s += abs(ex - mp.fsum(w * x ** i * y ** j for x, y, w in pts)) / (mp.factorial(i) * mp.factorial(j))
    return s

def row(name, pts, m, fs=('exp', 'pole', 'sqrt', 'kink')):
    r = dict(name=name, degree=m, **props(pts), moment_error=float(moment_err(pts, m)), L=float(LQ(pts, m)))
    for k in fs:
        v = Q(pts, F[k][0]); r['err_' + k] = None if v != v else float(abs(v - F[k][1]))
    return r

res = {}
tk, tkres = tchakaloff(11)
res['degree11'] = [row('this work (PI)', ours(11), 11), row('Witherden-Vincent (PI)', wv(11), 11),
                   row('Diallo-Worku (PI, u=E+1)', dw(11), 11),
                   row('25 nodes, interior, negative weight', minimal25('interior'), 11),
                   row('25 nodes, positive, exterior node', minimal25('exterior'), 11),
                   row('tensor Gauss-Legendre 6x6', gl_nodes(6), 11),
                   row('Tchakaloff compression of GL 24x24', tk, 11)]
res['tchakaloff_nnls_residual'] = tkres
res['same_N'] = []
for m in (15, 19, 21, 23):
    for nm, fn in (('this work', ours), ('Diallo-Worku', dw), ('Witherden-Vincent', wv)):
        p = fn(m)
        if p: res['same_N'].append(row(nm, p, m, fs=('exp', 'pole', 'sqrt')))
# precision of the stored data: error on a polynomial of the exact degree
def polytest(pts, m):
    f = lambda x, y: (1 + x + 2 * y) ** m
    x, y = sp.symbols('x y'); ex = sp.integrate(sp.integrate((1 + x + 2 * y) ** m, (x, -1, 1)), (y, -1, 1))
    return float(abs(Q(pts, f) - mp.mpf(sp.Rational(ex).p) / sp.Rational(ex).q) / abs(mp.mpf(sp.Rational(ex).p) / sp.Rational(ex).q))
res['precision'] = []
for m in (11, 21):
    for nm, p in (('this work (110-digit centre)', ours(m)), ('Diallo-Worku hp file', dw(m)),
                  ('Diallo-Worku double file', dw(m, hp=False)), ('Witherden-Vincent file', wv(m))):
        if p: res['precision'].append(dict(name=nm, degree=m, rel_err_poly=polytest(p, m), moment_error=float(moment_err(p, m))))
# symmetry: Radon (centrally symmetric, not FS) against FS formulas of degree 5
res['symmetry'] = []
for nm, p in (('Radon 7 points', radon7()), ('this work 8 points (FS)', ours(5)), ('Mineur 9 points (FS)', mineur9())):
    a, b = Q(p, F['exp21'][0]), Q(p, F['exp12'][0])
    res['symmetry'].append(dict(name=nm, N=len(p), err_exp21=float(abs(a - F['exp21'][1])), err_exp12=float(abs(b - F['exp12'][1])), difference=float(abs(a - b))))
# Mineur's 13 points against our 12 points (degree 7)
res['mineur7'] = [row('Mineur 13 points', mineur13(), 7, fs=('exp', 'pole', 'sqrt', 'kink', 'exp21')),
                  row('this work 12 points', ours(7), 7, fs=('exp', 'pole', 'sqrt', 'kink', 'exp21')),
                  row('tensor Gauss-Legendre 4x4', gl_nodes(4), 7, fs=('exp', 'pole', 'sqrt', 'kink', 'exp21'))]
# noise amplification: worst case and an example with uniform noise of size 1e-6 at the nodes
rng = np.random.default_rng(2026)
res['noise'] = []
for r_, p in zip(res['degree11'], (ours(11), wv(11), dw(11), minimal25('interior'), minimal25('exterior'), gl_nodes(6), tk)):
    errs = []
    for _ in range(200):
        eta = rng.uniform(-1, 1, len(p))
        errs.append(abs(float(mp.fsum(w * mp.mpf(float(e)) for (_, _, w), e in zip(p, eta)))) * 1e-6)
    res['noise'].append(dict(name=r_['name'], sum_abs_w=r_['sum_abs_w'], rms_noise_error=float(np.sqrt(np.mean(np.square(errs)))), worst_case=1e-6 * r_['sum_abs_w']))
json.dump(res, open('results/compare_methods.json', 'w'), indent=1)
for k, v in res.items():
    print('==', k)
    if isinstance(v, list):
        for r in v: print({a: (f'{b:.3g}' if isinstance(b, float) else b) for a, b in r.items()})
    else: print(v)
