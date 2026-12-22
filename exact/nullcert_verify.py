"""Independent verification of the certificates written by nullcert_gen.py, in exact rational arithmetic
(FLINT multivariate polynomials over Q), without Singular:
 (1) the generators F in the certificate are the moment equations of the configuration, rebuilt here from
     mksys.build (denominators cleared);
 (2) G_j = sum_i T_ij F_i for every j, so that <G> is contained in I;
 (3) if G = {1}: I contains 1, the system has no complex solution (Nullstellensatz certificate);
     otherwise every F_i reduces to 0 modulo G and every S-polynomial of G reduces to 0 modulo G
     (Buchberger's criterion, degree reverse lexicographic order), so G is a Groebner basis of I;
     the number of standard monomials is then vdim I, computed from the leading monomials of G."""
import sys, re, itertools, flint, sympy as sp
from mksys import build
def parse(ctx, names, s, ns, d=None, build=True):
    """exact parser for Singular's output format: terms  [+-][num[/den]*]var[^e]*...  (no eval);
    with build=False the terms are accumulated into the dictionary d and no polynomial is built"""
    s = s.replace(' ', '').replace('**', '^')
    pos = {n: i for i, n in enumerate(names)}
    if d is None: d = {}
    if s in ('', '0'): return ctx.from_dict({}) if build else d
    for sign, body in re.findall(r'([+-]?)([^+-]+)', s):
        c = flint.fmpq(1); e = [0] * len(names)
        for f in body.split('*'):
            if re.fullmatch(r'\d+/\d+', f): a, b = f.split('/'); c *= flint.fmpq(int(a), int(b))
            elif re.fullmatch(r'\d+', f): c *= int(f)
            else:
                v, _, p = f.partition('^'); e[pos[v]] += int(p) if p else 1
        if sign == '-': c = -c
        d[tuple(e)] = d.get(tuple(e), 0) + c
    if not build: return d
    return ctx.from_dict({m: v for m, v in d.items() if v != 0})
def lm(p):
    return max(p.monoms(), key=lambda e: (sum(e), tuple(-x for x in reversed(e))))   # degrevlex
def lt(p):
    m = lm(p); return m, p.coefficient(p.monoms().index(m)) if False else p[m]
def divides(a, b): return all(x <= y for x, y in zip(a, b))
def reduce(ctx, p, G, LG):
    r = ctx.from_dict({}); p = p
    while p != 0:
        m = lm(p); c = p[m]
        for g, (mg, cg) in zip(G, LG):
            if divides(mg, m):
                q = ctx.from_dict({tuple(x - y for x, y in zip(m, mg)): c / cg}); p = p - q * g; break
        else:
            t = ctx.from_dict({m: c}); r += t; p -= t
    return r
def run(k, cfg, fn):
    V, eqs = build(k, cfg); names0 = [str(v) for v in V]
    L0 = open(fn).readline() and open(fn).read().split('\n', 2)
    names = L0[1].split(',')                      # the certificate may use any permutation of the variables
    assert sorted(names) == sorted(names0), 'variables differ from the moment system'
    ctx = flint.fmpq_mpoly_ctx.get(tuple(names), 'degrevlex')
    gens = ctx.gens(); ns = dict(zip(names, gens)); ns['Q'] = flint.fmpq
    L = open(fn).read().split('\n'); i = 0; F = []; G = []; T = {}
    assert L[0] == 'VARS' and L[1] == ','.join(names), 'malformed certificate header'
    while i < len(L):
        if L[i] == 'F': F.append(parse(ctx, names, L[i + 1], ns)); i += 2
        elif L[i] == 'G': G.append(parse(ctx, names, L[i + 1], ns)); i += 2
        elif L[i].startswith('T '):
            _, a, b = L[i].split()
            if L[i + 1].startswith('TERMS '):               # cofactor written one term per line
                n = int(L[i + 1].split()[1]); d = {}
                for t in range(n): parse(ctx, names, L[i + 2 + t], ns, d, build=False)
                T[(int(a), int(b))] = ctx.from_dict({m: c for m, c in d.items() if c != 0}); i += 2 + n
            else:
                T[(int(a), int(b))] = parse(ctx, names, L[i + 1], ns); i += 2
        else: i += 1
    ref = [parse(ctx, names, str(sp.expand(sp.fraction(sp.together(e))[0])), ns) for e in eqs]
    same_system = len(ref) == len(F) and all(a == b for a, b in zip(ref, F))
    cof = all(G[j - 1] == sum((T[(i, j)] * F[i - 1] for i in range(1, len(F) + 1)), ctx.from_dict({})) for j in range(1, len(G) + 1))
    one = ctx.from_dict({tuple([0] * len(names)): 1})
    res = dict(config=cfg, degree=2 * k + 1, generators=len(F), same_system=same_system, cofactors_ok=cof)
    if len(G) == 1 and G[0].is_constant() and G[0] != 0:
        res.update(inconsistent=True, certificate='1 = sum_i T_i F_i (after division by the constant G_1)'); return res
    LG = [(lm(g), g[lm(g)]) for g in G]
    inI = all(reduce(ctx, f, G, LG) == 0 for f in F)
    spairs = True
    for a, b in itertools.combinations(range(len(G)), 2):
        ma, mb = LG[a][0], LG[b][0]
        if all(min(x, y) == 0 for x, y in zip(ma, mb)): continue          # coprime leading monomials
        l = tuple(max(x, y) for x, y in zip(ma, mb))
        s = ctx.from_dict({tuple(x - y for x, y in zip(l, ma)): 1 / LG[a][1]}) * G[a] - ctx.from_dict({tuple(x - y for x, y in zip(l, mb)): 1 / LG[b][1]}) * G[b]
        if reduce(ctx, s, G, LG) != 0: spairs = False; break
    # standard monomials (zero-dimensional iff every variable has a pure power among the leading monomials)
    n = len(names); pure = [min((m[v] for m, _ in LG if sum(m) == m[v]), default=None) for v in range(n)]
    vdim = None
    if None not in pure:
        vdim = sum(1 for e in itertools.product(*[range(p) for p in pure]) if not any(divides(m, e) for m, _ in LG))
    res.update(inconsistent=False, F_in_ideal_of_G=inI, groebner_basis=spairs, zero_dimensional=None not in pure, vdim=vdim)
    return res
if __name__ == "__main__":
    # usage: nullcert_verify.py k n0,n1,n2,n3 certificate [expected vdim, or 'inconsistent']
    from verdict import conclude
    k = int(sys.argv[1]); cfg = tuple(int(c) for c in sys.argv[2].split(',')); fn = sys.argv[3]
    expect = sys.argv[4] if len(sys.argv) > 4 else 'inconsistent'
    res = run(k, cfg, fn); print(res)
    cond = [('same_system (F rebuilt from the configuration)', res['same_system']),
            ('cofactors_ok (G_j = sum_i T_ij F_i for every j)', res['cofactors_ok'])]
    if expect == 'inconsistent':
        cond.append(('inconsistent (G = {1})', res['inconsistent']))
    else:
        cond += [('consistent (G != {1})', res['inconsistent'] is False),
                 ('F_in_ideal_of_G (every F_i reduces to 0)', res.get('F_in_ideal_of_G')),
                 ('groebner_basis (Buchberger criterion)', res.get('groebner_basis')),
                 ('zero_dimensional', res.get('zero_dimensional')),
                 (f'vdim == {expect}', res.get('vdim') == int(expect))]
    conclude(cond)
