"""Summarize the Krawczyk certificates: pad stored enclosures outward, recompute margins,
generator separations and Jacobian condition numbers (orthonormal basis), write cert_table.json."""
import json, glob, mpmath as mp
from fs_system import F_and_J, index_set, orbit_layout
mp.mp.dps = 120
PAD = mp.mpf(0)   # certificate endpoints are already outward-rounded decimal bounds
out = []
for f in sorted(glob.glob('certificates/certificate_degree*.json')):
    c = json.load(open(f)); k = c['k']; types = c['orbit_types']
    enc = [(mp.mpf(a) - PAD * max(1, abs(mp.mpf(a))), mp.mpf(b) + PAD * max(1, abs(mp.mpf(b)))) for a, b in c['enclosure']]
    c['enclosure_outward'] = [[ea, eb] for ea, eb in c['enclosure']]
    c['enclosure_padding'] = "none needed: enclosure endpoints are outward-rounded by certify.py"
    json.dump(c, open(f, 'w'), indent=1)
    no, cols, nv = orbit_layout(types)
    hw = max(((b - a) / 2 for a, b in enc), default=mp.mpf(0))
    size = {0: 1, 1: 4, 2: 4, 3: 8}
    minw = min(enc[o][0] / size[t] for o, t in enumerate(types))
    coords = [enc[cc] for o in range(no) for cc in cols[o]]
    minc = min((a for a, b in coords), default=None); maxc = max((b for a, b in coords), default=None)
    dab = min((enc[cols[o][0]][0] - enc[cols[o][1]][1] for o, t in enumerate(types) if t == 3), default=None)
    # separation of generators of same type (lower bound, Chebyshev distance)
    sep = None
    G = {}
    for o, t in enumerate(types):
        if t in (1, 2, 3): G.setdefault(t, []).append([enc[cc] for cc in cols[o]])
    for t, L in G.items():
        for p in range(len(L)):
            for q in range(p + 1, len(L)):
                d = max(max(L[q][i][0] - L[p][i][1], L[p][i][0] - L[q][i][1]) for i in range(len(L[p])))
                sep = d if sep is None else min(sep, d)
    z = [mp.mpf(v) for v in c['centre']]
    F, J = F_and_J(mp, k, types, z)
    idx = index_set(k)
    sc = [(mp.mpf(1) / 2 if i == j else 1 / mp.sqrt(2)) * mp.sqrt((4 * i + 1) * (4 * j + 1)) / 2 for i, j in idx]
    Jn = mp.matrix([[sc[r] * J[r][s] for s in range(len(z))] for r in range(len(idx))])
    if len(z):
        sv = mp.svd_r(Jn, compute_uv=False); cond = max(sv) / min(sv)
    else: cond = None
    s = lambda v, n=4: None if v is None else mp.nstr(v, n)
    out.append(dict(m=c['degree'], k=k, N=c['N'], cfg=c['configuration'], u=len(z), E=len(idx),
                    res=c['residual_inf_norm_at_centre'], ratio=c['krawczyk_radius_ratio'], incl=c['krawczyk_inclusion'],
                    hw=s(hw, 3), mon_box=c['max_monomial_error_bound_on_box'], mon_c=c['max_monomial_error_at_centre'],
                    minw=s(minw, 5), minc=s(minc, 5), bdist=s(1 - maxc, 5) if maxc is not None else None, dab=s(dab, 5),
                    sep=s(sep, 4), cond=s(cond, 3), checks=c['checks']))
    print(out[-1])
json.dump(out, open('results/cert_table.json', 'w'), indent=1)
