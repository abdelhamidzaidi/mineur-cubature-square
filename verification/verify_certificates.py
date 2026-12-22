"""Independent verification of the Krawczyk certificates (Section 8.2).

Reads only the certificate files (orbit types, variable order, centre z0, box radius r) and re-runs the
Krawczyk-Moore test with code that shares nothing with the search or certification scripts:
  * the moment equations are written in Mineur's monomial form (5.2) with exact rational right-hand
    sides 4/((2r+1)(2s+1)), not in the Legendre basis used for certification; both systems have the
    same zero set, because the two bases of the invariant polynomials are related by an invertible
    rational matrix;
  * the Jacobian is coded separately from the same formulas;
  * all quantities in K(X) are evaluated in mpmath.iv interval arithmetic (outward rounding), the
    centre and the box are converted from their decimal strings to enclosing intervals, and Y is an
    approximate inverse of the midpoint Jacobian (any real matrix is admissible in Theorem 8.1).
For every certificate the script reports: inclusion K(X) in int(X) (True/False), the largest radius
of K(X) about z0 relative to r (rho), interval checks of positivity, interiority, a>b and distinct
generators on K(X), and writes a worked-example file for degree 5."""
import json, glob, sys, mpmath as mp
iv = mp.iv
PREC = 130
def mu_and_grad(ctx, t, W, coords, r, s):
    """value of the orbit mean of x^{2r}y^{2s} and its partial derivatives w.r.t. the coordinates"""
    one = ctx.mpf(1); half = ctx.mpf(1) / 2; zero = ctx.mpf(0)
    if t == 0:
        return (one if r == s == 0 else zero), []
    if t == 1:
        a, = coords
        val = half * ((a ** (2 * r) if s == 0 else zero) + (a ** (2 * s) if r == 0 else zero))
        der = half * ((2 * r * a ** (2 * r - 1) if (s == 0 and r > 0) else zero) + (2 * s * a ** (2 * s - 1) if (r == 0 and s > 0) else zero))
        return val, [der]
    if t == 2:
        a, = coords; n = 2 * (r + s)
        return a ** n, [n * a ** (n - 1) if n > 0 else zero]
    a, b = coords
    val = half * (a ** (2 * r) * b ** (2 * s) + a ** (2 * s) * b ** (2 * r))
    da = half * ((2 * r * a ** (2 * r - 1) * b ** (2 * s) if r > 0 else zero) + (2 * s * a ** (2 * s - 1) * b ** (2 * r) if s > 0 else zero))
    db = half * ((2 * s * a ** (2 * r) * b ** (2 * s - 1) if s > 0 else zero) + (2 * r * a ** (2 * s) * b ** (2 * r - 1) if r > 0 else zero))
    return val, [da, db]
def system(ctx, k, types, z, jac=True):
    no = len(types); ncoord = {0: 0, 1: 1, 2: 1, 3: 2}
    cols = []; c = no
    for t in types: cols.append(list(range(c, c + ncoord[t]))); c += ncoord[t]
    eqs = [(r, s) for r in range(k + 1) for s in range(r + 1) if r + s <= k]
    F = []; J = []
    for r, s in eqs:
        f = -ctx.mpf(4) / ((2 * r + 1) * (2 * s + 1)); row = [ctx.mpf(0)] * len(z)
        for o, t in enumerate(types):
            val, ders = mu_and_grad(ctx, t, z[o], [z[i] for i in cols[o]], r, s)
            f += z[o] * val
            if jac:
                row[o] = val
                for i, d in zip(cols[o], ders): row[i] = z[o] * d
        F.append(f); J.append(row)
    return F, J, cols
def verify(cert):
    k = cert['k']; types = cert['orbit_types']
    mp.mp.dps = PREC; iv.dps = PREC
    z0s = cert['centre']; r = iv.mpf(cert['box_radius'])
    Z0 = [iv.mpf(v) for v in z0s]                    # enclosure of the decimal centre
    rr = mp.mpf(cert['box_radius'])
    X = [iv.mpf([mp.mpf(v) - rr, mp.mpf(v) + rr]) for v in z0s]
    zm = [mp.mpf(v) for v in z0s]
    _, Jm, cols = system(mp, k, types, zm)
    Y = mp.inverse(mp.matrix(Jm))
    F0, _, _ = system(iv, k, types, Z0, jac=False)
    _, JX, _ = system(iv, k, types, X)
    u = len(z0s); K = []
    for i in range(u):
        yf = iv.mpf(0)
        for l in range(u): yf += iv.mpf(Y[i, l]) * F0[l]
        acc = iv.mpf(0)
        for j in range(u):
            m = iv.mpf(1 if i == j else 0)
            for l in range(u): m -= iv.mpf(Y[i, l]) * JX[l][j]
            acc += m * (X[j] - Z0[j])
        K.append(Z0[i] - yf + acc)
    inside = all(K[i].a > X[i].a and K[i].b < X[i].b for i in range(u))
    mp.mp.dps = PREC + 20
    rho = max(max(abs(mp.mpf(K[i].a) - zm[i]), abs(mp.mpf(K[i].b) - zm[i])) for i in range(u)) / rr
    no = len(types)
    pos = all(K[o].a > 0 for o in range(no))
    coords = [K[i] for o in range(no) for i in cols[o]]
    interior = all(c.a > 0 and c.b < 1 for c in coords)
    ab = all(K[cols[o][0]].a > K[cols[o][1]].b for o, t in enumerate(types) if t == 3)
    def sep(o1, o2): return any(K[i].b < K[j].a or K[j].b < K[i].a for i, j in zip(cols[o1], cols[o2]))
    distinct = all(sep(o1, o2) for o1 in range(no) for o2 in range(o1 + 1, no) if types[o1] == types[o2] and types[o1] > 0)
    hw = max((mp.mpf(Ki.b) - mp.mpf(Ki.a)) / 2 for Ki in K)
    centre_in_box = all(Z0[i].a > X[i].a and Z0[i].b < X[i].b for i in range(u))
    # the stored enclosure E is checked on its own: E lies in X, and the Krawczyk test applied to the box E
    # (centre = midpoint of E, 260-digit intervals) gives K(E) in int(E), so E contains a zero of F; by the
    # uniqueness in X it is the zero certified above
    E = [iv.mpf([lo, hi]) for lo, hi in cert['enclosure']]
    enclosure_in_box = len(E) == u and all(E[i].a > X[i].a and E[i].b < X[i].b for i in range(u))
    enclosure_ok = enclosure_in_box and krawczyk_on_box(k, types, cert['enclosure'])
    mp.mp.dps = PREC; iv.dps = PREC
    # stored PI margins must be implied by the stored enclosure
    size = {0: 1, 1: 4, 2: 4, 3: 8}; mg = cert['margins']; M = lambda v: iv.mpf(v)
    cs = [E[i] for o in range(no) for i in cols[o]]
    margins_ok = (M(mg['min_node_weight']).b <= min(E[o].a / size[t] for o, t in enumerate(types))
                  and (not cs or (M(mg['min_coordinate']).b <= min(c.a for c in cs) and M(mg['max_coordinate']).a >= max(c.b for c in cs)))
                  and (mg['min_a_minus_b'] is None or M(mg['min_a_minus_b']).b <= min(E[cols[o][0]].a - E[cols[o][1]].b for o, t in enumerate(types) if t == 3)))
    N_ok = sum(size[t] for t in types) == cert['N'] and [types.count(t) for t in range(4)] == list(cert['configuration'])
    return dict(degree=cert['degree'], inclusion=bool(inside), rho=mp.nstr(rho, 4), max_half_width_K=mp.nstr(hw, 3),
                positive_weights=bool(pos), interior=bool(interior), a_greater_b=bool(ab), distinct_generators=bool(distinct),
                centre_in_box=bool(centre_in_box), stored_enclosure_certified=bool(enclosure_ok), stored_margins_valid=bool(margins_ok),
                configuration_consistent=bool(N_ok)), (Y, F0, JX, K, X)
def passed(res):
    return all(res[key] for key in ('inclusion', 'positive_weights', 'interior', 'a_greater_b', 'distinct_generators',
                                     'centre_in_box', 'stored_enclosure_certified', 'stored_margins_valid', 'configuration_consistent'))
def krawczyk_on_box(k, types, enc, prec=260):
    """Krawczyk test with X = the stored enclosure itself; True if K(X) lies in the interior of X"""
    mp.mp.dps = prec; iv.dps = prec
    E = [iv.mpf([lo, hi]) for lo, hi in enc]; u = len(E)
    c = [(mp.mpf(e.a) + mp.mpf(e.b)) / 2 for e in E]; C = [iv.mpf(x) for x in c]
    _, Jm, _ = system(mp, k, types, c); Y = mp.inverse(mp.matrix(Jm))
    F0, _, _ = system(iv, k, types, C, jac=False); _, JX, _ = system(iv, k, types, E)
    for i in range(u):
        yf = iv.mpf(0)
        for l in range(u): yf += iv.mpf(Y[i, l]) * F0[l]
        acc = iv.mpf(0)
        for j in range(u):
            m = iv.mpf(1 if i == j else 0)
            for l in range(u): m -= iv.mpf(Y[i, l]) * JX[l][j]
            acc += m * (E[j] - C[j])
        Ki = C[i] - yf + acc
        if not (Ki.a > E[i].a and Ki.b < E[i].b): return False
    return True
def rounding_selftest(n=2000):
    """outward rounding of mpmath.iv (+, -, *, /) checked against exact rational arithmetic on random data"""
    from fractions import Fraction as Fr
    from mpmath.libmp import to_rational
    import random
    R = lambda x: Fr(*to_rational(x))
    old = iv.dps; iv.dps = 30; random.seed(1); ok = True
    for _ in range(n):
        p, q, s, t = (random.randint(-10**40, 10**40) for _ in range(4)); q = q or 1; t = t or 1
        A = iv.mpf(p) / q; B = iv.mpf(s) / t
        for op, ex in ((A * B, Fr(p, q) * Fr(s, t)), (A + B, Fr(p, q) + Fr(s, t)), (A - B, Fr(p, q) - Fr(s, t)), (A / B, Fr(p, q) / Fr(s, t))):
            lo, hi = op._mpi_
            ok &= (R(lo) <= ex <= R(hi))
    iv.dps = old
    return ok
if __name__ == "__main__":
    rst = rounding_selftest(); print('mpmath', mp.__version__, '| outward-rounding self-test:', rst)
    allok = True; ncert = 0
    for f in sorted(glob.glob(sys.argv[1] + '/certificate_degree*.json')):
        cert = json.load(open(f)); res, data = verify(cert); print(res, flush=True)
        allok &= passed(res); ncert += 1
        if cert['degree'] == 5:
            Y, F0, JX, K, X = data
            with open('results/worked_example_degree05.txt', 'w') as g:
                g.write('Degree 5, configuration (0,1,1,0); unknowns (W1, W2, a1, a2)\n')
                g.write('Monomial-form equations for x^{2r}y^{2s}, (r,s) in [(0,0),(1,0),(1,1),(2,0)]\n\n')
                g.write('F(z0) enclosures:\n' + '\n'.join(str(v) for v in F0) + '\n\nY (approximate inverse of the midpoint Jacobian):\n')
                g.write('\n'.join(' '.join(mp.nstr(Y[i, j], 25) for j in range(Y.cols)) for i in range(Y.rows)) + '\n\nInterval Jacobian J(X):\n')
                g.write('\n'.join(' '.join(str(e) for e in row) for row in JX) + '\n\nX and K(X):\n')
                g.write('\n'.join(f'X_{i+1} = {X[i]}\nK_{i+1} = {K[i]}' for i in range(len(K))) + '\n')
    print('ALL CERTIFICATES VERIFIED:', allok)
    from verdict import conclude
    conclude([('outward rounding of mpmath.iv agrees with exact rational arithmetic', rst is True),
              ('twelve certificates read', ncert == 12), ('every certificate passes every check', bool(allok))])
