"""Negative control for the Krawczyk test: shift one coordinate of the degree-23 centre by 1e-20
(no Newton step afterwards); the inclusion test must fail."""
import json, mpmath as mp
import certify as C
from fs_system import F_and_J
src = json.load(open('verification/source_formulas.json')); k = 11; e = src[str(k)]
z, res, J = C.refine(k, e['types'], e['z'])
z = list(z); z[5] = z[5] + mp.mpf(10) ** -20
F, J = F_and_J(mp, k, e['types'], z)
ins, ratio, K, X = C.krawczyk(k, e['types'], z, J)
print("inclusion:", ins, "ratio:", mp.nstr(ratio, 3))
from verdict import conclude
conclude([('Krawczyk inclusion fails for the shifted centre', ins is False)])
