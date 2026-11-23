"""Moment system of fully symmetric cubature on [-1,1]^2 (generalized Mineur system).

Unknown vector z = (W_1,...,W_n, coordinates), where W_o is the TOTAL weight of orbit o
(node weight = W_o/|o|, |o| = 1,4,4,8 for types 0,1,2,3), followed by the orbit coordinates
in the order of the orbits: type 1 -> a  (generator (a,0)); type 2 -> a (generator (a,a));
type 3 -> a, b (generator (a,b), a > b > 0).
Equations, for (i,j) with 0 <= j <= i, i+j <= k:
    sum_o W_o * psi_{2i,2j}(xi_o) - I[psi_{2i,2j}] = 0,
    psi_{a,b}(x,y) = P_a(x)P_b(y) + P_b(x)P_a(y)   (P_n Legendre),
    I[psi_{0,0}] = 8 and I[psi_{a,b}] = 0 otherwise.
The functions are written for a generic mpmath context (mp or iv)."""

def index_set(k):
    return [(i, j) for i in range(k + 1) for j in range(i + 1) if i + j <= k]

def legendre(ctx, x, n):
    P = [ctx.mpf(1), x]; D = [ctx.mpf(0), ctx.mpf(1)]
    for l in range(1, n):
        P.append(((2 * l + 1) * x * P[l] - l * P[l - 1]) / (l + 1))
        D.append(D[l - 1] + (2 * l + 1) * P[l])
    return P[:n + 1], D[:n + 1]

def orbit_layout(types):
    nvar = {0: 0, 1: 1, 2: 1, 3: 2}
    no = len(types); cols = []; c = no
    for t in types:
        cols.append(list(range(c, c + nvar[t]))); c += nvar[t]
    return no, cols, c

def F_and_J(ctx, k, types, z, jac=True):
    idx = index_set(k); E = len(idx); n = 2 * k
    no, cols, nv = orbit_layout(types)
    F = [ctx.mpf(0)] * E
    J = [[ctx.mpf(0)] * nv for _ in range(E)] if jac else None
    zero = ctx.mpf(0)
    for o, t in enumerate(types):
        W = z[o]
        if t == 0: x, y = zero, zero
        elif t == 1: x, y = z[cols[o][0]], zero
        elif t == 2: x = y = z[cols[o][0]]
        else: x, y = z[cols[o][0]], z[cols[o][1]]
        PX, DX = legendre(ctx, x, n); PY, DY = legendre(ctx, y, n)
        for r, (i, j) in enumerate(idx):
            a, b = 2 * i, 2 * j
            f = PX[a] * PY[b] + PX[b] * PY[a]
            F[r] += W * f
            if jac:
                fx = DX[a] * PY[b] + DX[b] * PY[a]
                fy = PX[a] * DY[b] + PX[b] * DY[a]
                J[r][o] = f
                if t == 1: J[r][cols[o][0]] = W * fx
                elif t == 2: J[r][cols[o][0]] = W * (fx + fy)
                elif t == 3:
                    J[r][cols[o][0]] = W * fx; J[r][cols[o][1]] = W * fy
    F[0] -= 8
    return F, J
