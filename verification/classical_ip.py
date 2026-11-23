"""Section 7: minimum number of points under the classical consistency conditions of
Mantel and Rabinowitz (1977) (as given in Cools, Acta Numerica 1997, Section 10.2), compared
with N*(k) (balanced configurations satisfying the necessary orbit conditions (6.1))."""
def I(d): return 0 if d < 0 else (d // 2 + 2) ** 2 // 4
def E(k): return I(2 * k) if k >= 0 else 0
def K(d): return 0 if d < 0 else (d // 2 + 1) * (d // 2 + 2) // 2
def orbit_ok(k, n0, n1, n2, n3):
    return (n0 + n1 + n2 + n3 >= I(k) and n1 + n3 >= I(k - 2) and n2 + n3 >= I(k - 2)
            and n3 >= I(k - 4) and n1 + n2 + 2 * n3 >= K(k - 1))
def classical_ok(k, n0, n1, n2, n3):
    return (n0 + 2 * n1 + 2 * n2 + 3 * n3 >= E(k) and 2 * n2 + 3 * n3 >= E(k - 2)
            and 2 * n1 + 3 * n3 >= E(k - 2) and 3 * n3 >= E(k - 4))
R = range(0, 25)
for k in range(0, 12):
    cl = min((n0 + 4 * n1 + 4 * n2 + 8 * n3, (n0, n1, n2, n3)) for n0 in (0, 1) for n1 in R for n2 in R for n3 in R if classical_ok(k, n0, n1, n2, n3))
    ns = min((n0 + 4 * n1 + 4 * n2 + 8 * n3, (n0, n1, n2, n3)) for n0 in (0, 1) for n1 in R for n2 in R for n3 in R
             if orbit_ok(k, n0, n1, n2, n3) and n0 + 2 * n1 + 2 * n2 + 3 * n3 == E(k))
    print(f"degree {2*k+1:2d}: classical minimum {cl[0]:3d} {cl[1]}   N* {ns[0]:3d} {ns[1]}")
