"""Interval (Krawczyk) certification of the computed fully symmetric formulas.

For each formula: (1) Newton refinement of the centre z0 in mp arithmetic;
(2) Krawczyk test on the box X = z0 + [-r,r]^u in outward-rounded interval arithmetic
(mpmath.iv):  K(X) = z0 - Y F(z0) + (I - Y J(X)) (X - z0),  Y ~ J(z0)^{-1}.
If K(X) lies in the interior of X, F has exactly one zero z* in X (Krawczyk 1969, Moore 1977).
(3) Interval checks on X: positive weights, interior coordinates, a > b for 8-point orbits,
disjoint generators. (4) Independent post-validation: monomial moments of the expanded
formula at z0 (mp), and rigorous interval enclosure of all monomial errors over X."""
import json, sys, time, mpmath as mp
def LO(x): return mp.make_mpf(x._mpi_[0])   # exact lower endpoint of an mpmath.iv interval
def HI(x): return mp.make_mpf(x._mpi_[1])   # exact upper endpoint
def DOWN(v, d=130): return mp.nstr(v - abs(v) * mp.mpf(10) ** -125 - mp.mpf(10) ** -140, d)
def UP(v, d=130): return mp.nstr(v + abs(v) * mp.mpf(10) ** -125 + mp.mpf(10) ** -140, d)
from fs_system import F_and_J, index_set, orbit_layout

DPS = 110; R = mp.mpf(10) ** -60

def refine(k, types, z):
    mp.mp.dps = DPS
    z = [mp.mpf(v) for v in z]
    for _ in range(40):
        F, J = F_and_J(mp, k, types, z)
        nr = mp.norm(mp.matrix(F))
        if nr < mp.mpf(10) ** -(DPS - 15): break
        dz = mp.lu_solve(mp.matrix(J), mp.matrix(F))
        z = [z[i] - dz[i] for i in range(len(z))]
    F, J = F_and_J(mp, k, types, z)
    return z, mp.norm(mp.matrix(F), mp.inf), J

def krawczyk(k, types, z0, Jmid):
    iv = mp.iv; iv.dps = DPS + 10
    u = len(z0)
    Y = mp.inverse(mp.matrix(Jmid))                    # approximate inverse (point matrix)
    Z0 = [iv.mpf(v) for v in z0]
    X = [iv.mpf([v - R, v + R]) for v in z0]
    F0, _ = F_and_J(iv, k, types, Z0, jac=False)
    _, JX = F_and_J(iv, k, types, X, jac=True)
    Yiv = [[iv.mpf(Y[i, j]) for j in range(u)] for i in range(u)]
    D = [X[i] - Z0[i] for i in range(u)]               # = [-R, R] (enclosed)
    K = []
    worst = mp.mpf(0)
    for i in range(u):
        yf = iv.mpf(0)
        for l in range(u): yf += Yiv[i][l] * F0[l]
        acc = iv.mpf(0)
        for j in range(u):
            m = iv.mpf(1 if i == j else 0)
            for l in range(u): m -= Yiv[i][l] * JX[l][j]
            acc += m * D[j]
        Ki = Z0[i] - yf + acc
        K.append(Ki)
        # radius of K_i relative to R (must be < 1 together with containment)
        mp.mp.dps = 200
        rad = max(abs(HI(Ki) - z0[i]), abs(LO(Ki) - z0[i]))
        mp.mp.dps = DPS
        worst = max(worst, rad / R)
    inside = all(K[i].a > X[i].a and K[i].b < X[i].b for i in range(u))
    return inside, worst, K, X

def expand(types, z):
    no, cols, nv = orbit_layout(types); nodes = []
    for o, t in enumerate(types):
        W = z[o]
        if t == 0: nodes.append((z[0] * 0, z[0] * 0, W))
        elif t == 1:
            a = z[cols[o][0]]; nodes += [(a, 0 * a, W / 4), (-a, 0 * a, W / 4), (0 * a, a, W / 4), (0 * a, -a, W / 4)]
        elif t == 2:
            a = z[cols[o][0]]; nodes += [(sx * a, sy * a, W / 4) for sx in (1, -1) for sy in (1, -1)]
        else:
            a, b = z[cols[o][0]], z[cols[o][1]]
            nodes += [(sx * p, sy * q, W / 8) for (p, q) in ((a, b), (b, a)) for sx in (1, -1) for sy in (1, -1)]
    return nodes

def monomial_errors(ctx, nodes, m):
    worst = ctx.mpf(0); out = []
    for i in range(m + 1):
        for j in range(m + 1 - i):
            ex = ctx.mpf(0) if (i % 2 or j % 2) else ctx.mpf(4) / ((i + 1) * (j + 1))
            q = ctx.mpf(0)
            for x, y, w in nodes: q += w * x ** i * y ** j
            out.append(q - ex)
    return out

def certify(k, entry):
    t0 = time.time()
    types = entry['types']; z, res, J = refine(k, types, entry['z'])
    inside, ratio, K, X = krawczyk(k, types, z, J)
    no, cols, nv = orbit_layout(types)
    iv = mp.iv
    # enclosure of the exact zero: K ∩ X
    enc = [iv.mpf([max(K[i].a, X[i].a), min(K[i].b, X[i].b)]) for i in range(nv)]
    w_pos = all(enc[o].a > 0 for o in range(no))
    coords = [enc[c] for o in range(no) for c in cols[o]]
    interior = all(c.a > 0 and c.b < 1 for c in coords)
    ab_ok = all(enc[cols[o][0]].a > enc[cols[o][1]].b for o, t in enumerate(types) if t == 3)
    # disjoint generators within each type
    def disjoint(I1, I2): return I1.b < I2.a or I2.b < I1.a
    gens = {1: [], 2: [], 3: []}
    for o, t in enumerate(types):
        if t in (1, 2): gens[t].append((enc[cols[o][0]],))
        elif t == 3: gens[t].append((enc[cols[o][0]], enc[cols[o][1]]))
    distinct = True
    for t, L in gens.items():
        for p in range(len(L)):
            for q in range(p + 1, len(L)):
                if not any(disjoint(L[p][c], L[q][c]) for c in range(len(L[p]))): distinct = False
    # post-validation
    mp.mp.dps = DPS
    m = 2 * k + 1
    mon_mp = max(abs(e) for e in monomial_errors(mp, expand(types, z), m))
    iv.dps = DPS + 10
    mon_iv = monomial_errors(iv, expand(types, enc), m)
    mp.mp.dps = 200
    mon_iv_bound = max(max(abs(LO(e)), abs(HI(e))) for e in mon_iv)
    margins = dict(min_node_weight=min(LO(enc[o]) / {0: 1, 1: 4, 2: 4, 3: 8}[t] for o, t in enumerate(types)),
                   min_coordinate=min(LO(c) for c in coords) if coords else None,
                   max_coordinate=max(HI(c) for c in coords) if coords else None,
                   min_a_minus_b=min((LO(enc[cols[o][0]]) - HI(enc[cols[o][1]]) for o, t in enumerate(types) if t == 3), default=None))
    cert = dict(degree=m, k=k, configuration=entry['cfg'], N=entry['N'], orbit_types=types,
                variable_order="W_1..W_n (total orbit weights, orbit order), then coordinates (type1: a; type2: a; type3: a,b with a>b)",
                basis="psi_{2i,2j}(x,y)=P_{2i}(x)P_{2j}(y)+P_{2j}(x)P_{2i}(y), 0<=j<=i, i+j<=k; RHS 8 for (0,0), 0 otherwise",
                centre=[mp.nstr(v, 110) for v in z], residual_inf_norm_at_centre=mp.nstr(res, 5),
                box_radius=mp.nstr(R, 5), krawczyk_inclusion=bool(inside), krawczyk_radius_ratio=mp.nstr(ratio, 5),
                enclosure=[[DOWN(LO(e)), UP(HI(e))] for e in enc], enclosure_note='endpoints are outward-rounded decimal bounds of the exact interval endpoints',
                checks=dict(positive_weights=bool(w_pos), interior=bool(interior), a_greater_b=bool(ab_ok), distinct_generators=bool(distinct)),
                margins={kk: (None if v is None else mp.nstr(v + abs(v) * mp.mpf(10) ** -28, 30) if kk == 'max_coordinate' else mp.nstr(v - abs(v) * mp.mpf(10) ** -28, 30)) for kk, v in margins.items()},   # rounded outward
                max_monomial_error_at_centre=mp.nstr(mon_mp, 5), max_monomial_error_bound_on_box=mp.nstr(mon_iv_bound, 5),
                precision_digits=DPS, mpmath_version=mp.__version__, seconds=round(time.time() - t0, 1))
    return cert, z

if __name__ == "__main__":
    src = json.load(open(sys.argv[1])); ks = [int(a) for a in sys.argv[2].split(',')] if len(sys.argv) > 2 else sorted(map(int, src))
    for k in ks:
        cert, z = certify(k, src[str(k)])
        json.dump(cert, open(f"certificates/certificate_degree{2*k+1:02d}.json", "w"), indent=1)
        print(k, cert['degree'], cert['N'], "Krawczyk:", cert['krawczyk_inclusion'], "ratio", cert['krawczyk_radius_ratio'],
              cert['checks'], "monomial(centre)", cert['max_monomial_error_at_centre'], "monomial(box)", cert['max_monomial_error_bound_on_box'],
              f"{cert['seconds']}s", flush=True)
