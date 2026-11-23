"""Sensitivity study: consistent but UNBALANCED configurations (u != E(k)) with fewer nodes
than the formulas reported in the paper. Each configuration is searched with a fixed number
of random starts (trust-region reflective least squares, which allows u > E)."""
import sys, json, time, numpy as np
from scipy.optimize import least_squares
sys.path.insert(0, '.')
from search_common import I, consistent
from search import Prob, init
def configs_unbalanced(k, Nmax, du):
    E = I(2 * k); out = []
    for n0 in (0, 1):
        for n3 in range(0, E + 3):
            for n1 in range(0, E + 3):
                for n2 in range(0, E + 3):
                    u = n0 + 2 * n1 + 2 * n2 + 3 * n3; N = n0 + 4 * n1 + 4 * n2 + 8 * n3
                    if u != E and abs(u - E) <= du and N < Nmax and consistent(k, n0, n1, n2, n3):
                        out.append((N, u - E, (n0, n1, n2, n3)))
    return sorted(out)
def search(k, cfg, tries, seed):
    P = Prob(k, cfg); rng = np.random.default_rng(seed); best = np.inf; nonPI = 0
    for t in range(tries):
        z0 = init(P, rng)
        r = least_squares(P.F, z0, jac=P.J, method='trf', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=150 * P.nv)
        nr = np.linalg.norm(r.fun); best = min(best, nr)
        if nr < 1e-12:
            if P.admissible(r.x): return 'PI', nr, t
            nonPI += 1
    return ('exact-nonPI' if nonPI else 'none'), best, tries
if __name__ == "__main__":
    found = {5: 28, 6: 37, 7: 48, 9: 72}
    tries = int(sys.argv[2]); res = []
    for k in [int(a) for a in sys.argv[1].split(',')]:
        cs = configs_unbalanced(k, found[k], 2)
        print(f"k={k} degree={2*k+1} E={I(2*k)} unbalanced consistent configs with N<{found[k]}, |u-E|<=2: {len(cs)}", flush=True)
        for N, du, cfg in cs:
            st, nr, t = search(k, cfg, tries, seed=1000 + N)
            res.append(dict(degree=2 * k + 1, N=N, u_minus_E=du, cfg=cfg, outcome=st, best_residual=float(nr), starts=tries))
            print(f"   N={N} u-E={du:+d} cfg={cfg} -> {st} (best residual {nr:.1e})", flush=True)
            json.dump(res, open('results/unbalanced_results.json', 'w'), indent=1)
