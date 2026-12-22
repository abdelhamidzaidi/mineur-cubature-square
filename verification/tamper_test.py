"""The certificate checker must fail visibly on corrupted certificates. Five corruptions of the degree-11
certificate are made in memory and passed to verify_certificates.verify; each must be rejected."""
import json, copy, mpmath as mp
import verify_certificates as V
base = json.load(open('certificates/certificate_degree11.json'))
def corrupt(name, f):
    c = copy.deepcopy(base); f(c)
    try: res, _ = V.verify(c); ok = V.passed(res)
    except Exception as e: ok = False; res = {'exception': type(e).__name__}
    print(f"{name}: {'REJECTED' if not ok else 'ACCEPTED (error)'}", {k: v for k, v in res.items() if v is False or k == 'exception'}, flush=True)
    return not ok
def shift_centre(c): mp.mp.dps = 130; c['centre'][6] = mp.nstr(mp.mpf(c['centre'][6]) + mp.mpf(10) ** -40, 110)
def bad_enclosure(c):
    mp.mp.dps = 140; lo, hi = (mp.mpf(v) for v in c['enclosure'][6]); m = (lo + hi) / 2
    c['enclosure'][6] = [mp.nstr(m + (hi - m) / 2, 130), c['enclosure'][6][1]]          # lower half removed
def bad_margin(c): c['margins']['min_node_weight'] = '0.5'
def bad_config(c): c['configuration'] = [1, 1, 2, 2]
def flipped_weight(c): c['centre'][0] = '-' + c['centre'][0]
checks = [corrupt('centre shifted by 1e-40', shift_centre), corrupt('enclosure endpoint moved', bad_enclosure),
          corrupt('margin overstated', bad_margin), corrupt('configuration altered', bad_config),
          corrupt('weight sign flipped', flipped_weight)]
res, _ = V.verify(base); print('unmodified certificate accepted:', V.passed(res))
print('TAMPER TEST PASSED:', all(checks) and V.passed(res))
from verdict import conclude
conclude([('each of the five corrupted certificates is rejected', all(checks) and len(checks) == 5), ('the unmodified certificate is accepted', bool(V.passed(res)))])
