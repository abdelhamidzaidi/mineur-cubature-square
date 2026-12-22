"""Exact checks of msolve's rational parametrization without inverting g modulo f (faster variant of
param_check.py, same conclusions). With x_i = -p_i(t)/(c_i g(t)) and gcd(f, g) = 1, a polynomial e of total
degree d in the unknowns vanishes at the solution attached to a root t0 of f if and only if
H_e(t) = g(t)^d e(x(t)) = sum_m coef_m prod_i (-p_i(t)/c_i)^{m_i} g(t)^{d-|m|}, a polynomial, vanishes at t0.
Hence: (1) every equation gives H_e = 0 mod f  <=>  every root of f gives a solution (soundness);
(2) the number of solutions with e = 0 is deg gcd(f, H_e mod f); (3) the separating linear form is recovered:
with l the linear form of msolve's output, restricted to the unknowns of the system, s * l(x(t)) = t in Q[t]/(f)
for s = 1 or s = -1 (msolve's sign convention), checked after clearing the denominator g as
s * sum_i l_i * g(t) x_i(t) - t g(t) = 0 mod f. Then distinct roots of f give distinct values of l, hence
distinct solutions, so a squarefree f of degree D gives exactly D distinct solutions. All arithmetic is exact (FLINT)."""
import sys, json, flint, sympy as sp
from minpolys import load
from mksys import build
def run(k, cfg, parfile):
    names, lf, f, g, P = load(parfile)
    F = flint.fmpq_poly(f); G = flint.fmpq_poly(g)
    squarefree = F.gcd(F.derivative()).degree() == 0
    coprime = F.gcd(G).degree() == 0
    V, eqs = build(k, cfg); vs = [str(x) for x in V]
    # numerators kept unreduced (exact products in Q[t] are cheap); a single reduction modulo f per expression
    Pn = {name: -flint.fmpq_poly(p) / c for name, (p, c) in zip(names, P)}
    t = flint.fmpq_poly([0, 1])
    for n in vs:
        if n not in Pn: Pn[n] = t * G     # the separating variable itself: x = t = (t g)/g
    cache = {}
    def pw(name, e):
        key = (name, e)
        if key not in cache:
            base = G if name == '__g' else Pn[name]
            cache[key] = flint.fmpq_poly([1]) if e == 0 else pw(name, e - 1) * base
        return cache[key]
    def H(expr):
        poly = sp.Poly(sp.expand(sp.fraction(sp.together(expr))[0]), *V)
        d = poly.total_degree(); acc = flint.fmpq_poly([0])
        for mon, coef in poly.terms():
            n_, d_ = sp.fraction(coef)
            term = flint.fmpq_poly([flint.fmpq(int(n_), int(d_))])
            for var, e in zip(vs, mon):
                if e: term = term * pw(var, e)
            term = term * pw('__g', d - sum(mon))
            acc += term
        return acc % F
    sound = all(H(e) == 0 for e in eqs)
    # (3) separating linear form: l over the unknowns of the system (msolve may append one extra variable,
    # which is the separating parameter itself and is excluded here)
    lsum = flint.fmpq_poly([0])
    for n, a in zip(names, lf):
        if a and n in vs: lsum += a * Pn[n]          # Pn[n] = g(t) x_n(t), a polynomial
    sep_sign = next((s for s in (1, -1) if (s * lsum - t * G) % F == 0), None)
    lf_support = [n for n, a in zip(names, lf) if a and n in vs]
    S = {str(x): x for x in V}; deg = {}
    def count(expr):
        r = H(expr); return F.degree() if r == 0 else F.gcd(r).degree()
    for n in vs:
        if n[0] in 'WAP': deg[f'{n}=0'] = count(S[n])
        if n[0] == 'S': i = n[1:]; deg[f'S{i}^2-4P{i}=0'] = count(S[n] ** 2 - 4 * S['P' + i])
    for pre in ('A1', 'A2'):
        L = [n for n in vs if n.startswith(pre)]
        for a in range(len(L)):
            for b in range(a + 1, len(L)): deg[f'{L[a]}={L[b]}'] = count(S[L[a]] - S[L[b]])
    L = [n[1:] for n in vs if n[0] == 'S']
    for a in range(len(L)):
        for b in range(a + 1, len(L)):
            # orbits coincide iff S and P agree: count common roots of both
            r1 = H(S['S' + L[a]] - S['S' + L[b]]); r2 = H(S['P' + L[a]] - S['P' + L[b]])
            deg[f'S{L[a]}=S{L[b]} and P{L[a]}=P{L[b]}'] = F.gcd(r1).gcd(r2).degree() if (r1 != 0 or r2 != 0) else F.degree()
    return dict(D=F.degree(), squarefree=squarefree, g_coprime_to_f=coprime, sound=sound,
                separating_form_recovered=sep_sign is not None, separating_sign=sep_sign, separating_form_support=lf_support, degenerate_solutions_any_criterion=sum(deg.values()), degeneracies=deg)
if __name__ == "__main__":
    k = int(sys.argv[1]); cfg = tuple(int(c) for c in sys.argv[2].split(',')); pf = sys.argv[3]
    r = run(k, cfg, pf); print(json.dumps(r)); json.dump(r, open(pf + '.check_hom.json', 'w'), indent=1)
    from verdict import conclude
    conclude([('f squarefree', r['squarefree'] is True), ('gcd(f, g) = 1', r['g_coprime_to_f'] is True),
              ('sound (every generator vanishes on the parametrization)', r['sound'] is True),
              ('separating linear form recovered, l(x(t)) = t mod f (distinct roots give distinct solutions)', r['separating_form_recovered'] is True),
              ('no degenerate solution', r['degenerate_solutions_any_criterion'] == 0)])
