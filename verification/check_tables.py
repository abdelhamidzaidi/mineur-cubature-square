"""Independent cross-check of the numbers reported in the tables (configuration counts,
node and parameter totals, bounds, savings, L(Q)). Writes check_report.txt."""
import json, glob, math, mpmath as mp
mp.mp.dps = 60
def I(d):
    if d < 0: return 0
    t = d // 2; return (t + 2) ** 2 // 4
def K(d):
    if d < 0: return 0
    s = d // 2; return (s + 1) * (s + 2) // 2
def consistent(k, n0, n1, n2, n3):
    return (n0 + n1 + n2 + n3 >= I(k) and n1 + n3 >= I(k - 2) and n2 + n3 >= I(k - 2) and n3 >= I(k - 4) and n1 + n2 + 2 * n3 >= K(k - 1))
def M(k): return (k + 1) * (k + 2) // 2 + (k + 1) // 2
def B_bruteforce(k):
    best = None; R = I(k) + 2
    for n0 in (0, 1):
        for n3 in range(R):
            for n1 in range(R):
                for n2 in range(R):
                    if consistent(k, n0, n1, n2, n3):
                        N = n0 + 4 * n1 + 4 * n2 + 8 * n3; best = N if best is None else min(best, N)
    return best
def Nstar_bruteforce(k):
    E = I(2 * k); best = None
    for n0 in (0, 1):
        for n3 in range(E // 3 + 1):
            for n1 in range(E // 2 + 1):
                rem = E - n0 - 3 * n3 - 2 * n1
                if rem < 0 or rem % 2: continue
                n2 = rem // 2
                if consistent(k, n0, n1, n2, n3):
                    N = n0 + 4 * n1 + 4 * n2 + 8 * n3; best = N if best is None else min(best, N)
    return best
def Nstar_formula(k):
    E = (k + 2) ** 2 // 4; n3 = ((k // 2) ** 2) // 4; n0 = (E - n3) % 2
    return 2 * E + 2 * n3 - n0
lines = []; ok = True
lines.append("1. Counting functions and bounds, k = 0..200")
for k in range(201):
    if Nstar_formula(k) != Nstar_bruteforce(k): ok = False; lines.append(f"   N* mismatch at k={k}")
    if k <= 30 and B_bruteforce(k) != M(k) + (1 if k % 4 == 2 else 0): ok = False; lines.append(f"   B mismatch at k={k}")
    if K(k) != I(k) + I(k - 2): ok = False; lines.append(f"   K identity fails at k={k}")
    if I(k) + 2 * I(k - 2) + I(k - 4) + 2 * K(k - 1) != (k + 1) * (k + 2) // 2: ok = False; lines.append(f"   dimension identity fails k={k}")
lines.append("   N*(k) closed form = brute force for k<=200; B(k)=M(k)+[k=2 mod 4] by brute force for k<=30; identities (2.3) and Lemma 6.2 checked: " + ("OK" if ok else "FAILED"))
lines.append("2. Computed formulas (from certificates)")
WV = {5: 8, 7: 12, 9: 20, 11: 28, 13: 37, 15: 48, 17: 60, 19: 72, 21: 85}
DW = {5: 8, 7: 12, 9: 20, 11: 28, 13: 37, 15: 48, 17: 57, 19: 72, 21: 85, 23: 101}
for f in sorted(glob.glob('certificates/certificate_degree*.json')):
    c = json.load(open(f)); m = c['degree']; k = (m - 1) // 2; n0, n1, n2, n3 = c['configuration']
    N = n0 + 4 * n1 + 4 * n2 + 8 * n3; u = n0 + 2 * n1 + 2 * n2 + 3 * n3
    nodes = [l for l in open(f"data/nodes_degree{m:02d}.csv") if l[0] not in '#x']
    tests = dict(N_matches=(N == c['N'] == len(nodes)), balanced=(u == I(2 * k)), consistent=consistent(k, n0, n1, n2, n3),
                 types_match=(sorted(c['orbit_types']) == sorted([0] * n0 + [1] * n1 + [2] * n2 + [3] * n3)),
                 certified=c['krawczyk_inclusion'] and all(c['checks'].values()),
                 at_least_published=(m not in DW or N >= DW[m]))
    W = [mp.mpf(l.split(',')[2]) for l in nodes]
    tests['weights_sum_4'] = abs(mp.fsum(W) - 4) < mp.mpf(10) ** -45
    save = f"{100 * (1 - N / (k + 1) ** 2):.1f}%"
    allok = all(tests.values()); ok = ok and allok
    lines.append(f"   degree {m:2d}: N={N:3d} u={u:2d} E={I(2*k):2d} B={M(k)+(1 if k%4==2 else 0):3d} N*={Nstar_formula(k):3d} GL={(k+1)**2:3d} saving={save:>6s} ceil(N_E)={math.ceil((m+1)*(m+2)/6):3d} WV={WV.get(m,'-')} DW={DW.get(m,'-')} checks={'OK' if allok else tests}")
lines.append("OVERALL: " + ("all checks passed" if ok else "SOME CHECKS FAILED"))
open('results/check_report.txt', 'w').write("\n".join(lines) + "\n"); print("\n".join(lines))
