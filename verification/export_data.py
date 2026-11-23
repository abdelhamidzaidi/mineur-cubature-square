"""Write full-precision orbit and node files from the interval certificates.
Orbit files: one line per orbit with type, generator, node weight, total orbit weight,
each given as the midpoint (50 significant digits) of the certified enclosure, and the
enclosure half-width. Node files: every node with its weight (50 digits)."""
import json, glob, mpmath as mp
from fs_system import orbit_layout
mp.mp.dps = 120
size = {0: 1, 1: 4, 2: 4, 3: 8}
for f in sorted(glob.glob('certificates/certificate_degree*.json')):
    c = json.load(open(f)); types = c['orbit_types']; no, cols, nv = orbit_layout(types)
    enc = [(mp.mpf(a), mp.mpf(b)) for a, b in c['enclosure_outward']]
    mid = [(a + b) / 2 for a, b in enc]; hw = max((b - a) / 2 for a, b in enc)
    deg = c['degree']
    with open(f"data/orbits_degree{deg:02d}.csv", "w") as g:
        g.write(f"# fully symmetric formula of degree {deg}, N = {c['N']} nodes, configuration (n0,n1,n2,n3) = {tuple(c['configuration'])}\n")
        g.write(f"# values are midpoints of the certified enclosures rounded to 50 significant digits; enclosure half-widths <= {mp.nstr(hw, 3)}; full enclosures in enclosures_degree{deg:02d}.csv\n")
        g.write("type,a,b,node_weight,orbit_total_weight\n")
        for o, t in enumerate(types):
            W = mid[o]
            a = mid[cols[o][0]] if t in (1, 2, 3) else mp.mpf(0)
            b = mid[cols[o][1]] if t == 3 else (a if t == 2 else mp.mpf(0))
            g.write(",".join([str(t), mp.nstr(a, 50), mp.nstr(b, 50), mp.nstr(W / size[t], 50), mp.nstr(W, 50)]) + "\n")
    names = [f"W_{o+1}" for o in range(no)] + [f"{nm}_{o+1}" for o in range(no) for nm in (("a",) if types[o] in (1, 2) else ("a", "b") if types[o] == 3 else ())]
    with open(f"data/enclosures_degree{deg:02d}.csv", "w") as g:
        g.write(f"# rigorous (outward-rounded) enclosures of the exact zero of the moment system, degree {deg}; variable order as in the certificate (total orbit weights, then coordinates)\nvariable,lower,upper\n")
        for nm, (a, b) in zip(names, c['enclosure_outward']): g.write(f"{nm},{a},{b}\n")   # the certificate's outward-rounded decimal endpoints, copied verbatim
    with open(f"data/nodes_degree{deg:02d}.csv", "w") as g:
        g.write(f"# all {c['N']} nodes of the fully symmetric formula of degree {deg}\nx,y,weight\n")
        for o, t in enumerate(types):
            W = mid[o]
            if t == 0: pts = [(0, 0)]
            elif t == 1: a = mid[cols[o][0]]; pts = [(a, 0), (-a, 0), (0, a), (0, -a)]
            elif t == 2: a = mid[cols[o][0]]; pts = [(s * a, r * a) for s in (1, -1) for r in (1, -1)]
            else:
                a, b = mid[cols[o][0]], mid[cols[o][1]]
                pts = [(s * p, r * q) for (p, q) in ((a, b), (b, a)) for s in (1, -1) for r in (1, -1)]
            for x, y in pts: g.write(f"{mp.nstr(mp.mpf(x), 50)},{mp.nstr(mp.mpf(y), 50)},{mp.nstr(W / size[t], 50)}\n")
    print(deg, c['N'], "half-width", mp.nstr(hw, 3))
