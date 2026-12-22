"""Negative control for the algebraic certificates: the independent checker must reject (1) a Nullstellensatz
certificate in which one coefficient of one cofactor has been changed, (2) a certificate whose stored system
differs from the moment system of the configuration in one coefficient, and (3) a valid certificate presented
for another configuration. The certificate of (0,3,1,1), degree 11, is used; the copies are written to a
temporary folder and the stored file is not modified. Run inside exact/results."""
import os, re, tempfile
from nullcert_verify import run
from verdict import conclude
src = open('nullcert/cert_k5_0311.txt').read()
tmp = tempfile.mkdtemp()
def write(name, text):
    p = os.path.join(tmp, name); open(p, 'w').write(text); return p
# (1) change the constant 475/64 of the cofactor T_9 into 476/64
bad_cof = src.replace('-4375/192*P30+475/64', '-4375/192*P30+476/64', 1)
assert bad_cof != src
r1 = run(5, (0, 3, 1, 1), write('cofactor.txt', bad_cof)); print('altered cofactor:', r1)
# (2) change the right-hand side 4 of the third stored equation into 5
bad_sys = src.replace('9*W20*A20^2+9*W30*P30-4', '9*W20*A20^2+9*W30*P30-5', 1)
assert bad_sys != src
r2 = run(5, (0, 3, 1, 1), write('system.txt', bad_sys)); print('altered system:', r2)
# (3) the unchanged certificate checked against the configuration (1,3,1,1), which has one more unknown
try:
    r3 = run(5, (1, 3, 1, 1), 'nullcert/cert_k5_0311.txt'); rejected3 = not (r3['same_system'] and r3['cofactors_ok'])
except AssertionError as e:
    print('other configuration: rejected by the checker:', e); rejected3 = True
r0 = run(5, (0, 3, 1, 1), 'nullcert/cert_k5_0311.txt'); print('unchanged certificate:', r0)
conclude([('altered cofactor rejected (cofactors_ok is False)', r1['cofactors_ok'] is False),
          ('altered system rejected (same_system is False)', r2['same_system'] is False),
          ('certificate presented for another configuration rejected', rejected3),
          ('unchanged certificate accepted', r0['same_system'] and r0['cofactors_ok'] and r0.get('inconsistent') is True)])
