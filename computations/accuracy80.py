"""Repeat of the accuracy study (Section 11.3) at increased precision, for all six integrands and all plotted rules.
* arithmetic: 80 significant digits for the cubature sums; reference integrals computed at 90 digits;
* FS rules: the 110-digit certified centres z0 of certificates/certificate_degreeXX.json (not the 50-digit data);
* GL rules: nodes by Newton's method on P_q at 90 digits (stopping test 1e-85), weights 2/((1-x^2) P_q'(x)^2);
* references: closed forms for f1, f2, f4, f6; for f3 and f5 two independent forms each, a one-dimensional
  integral and the two-dimensional tanh-sinh quadrature, which must agree to 70 digits.
Output: results/accuracy_data_80.csv (same layout as accuracy_data.csv) and results/accuracy_compare_40_80.csv
(per integrand: smallest error, largest absolute and relative change between the 40- and 80-digit runs)."""
import csv, glob, json, mpmath as mp

def gl(q, dps):
    with mp.workdps(dps):
        xs, ws = [], []
        for i in range(1, q + 1):
            x = mp.cos(mp.pi * (i - mp.mpf(1) / 4) / (q + mp.mpf(1) / 2))
            for _ in range(200):
                p0, p1 = mp.mpf(1), x
                for l in range(1, q): p0, p1 = p1, ((2 * l + 1) * x * p1 - l * p0) / (l + 1)
                dp = q * (x * p1 - p0) / (x * x - 1); dx = p1 / dp; x -= dx
                if abs(dx) < mp.mpf(10) ** -(dps - 5): break
            p0, p1 = mp.mpf(1), x
            for l in range(1, q): p0, p1 = p1, ((2 * l + 1) * x * p1 - l * p0) / (l + 1)
            dp = q * (x * p1 - p0) / (x * x - 1)
            xs.append(+x); ws.append(2 / ((1 - x * x) * dp * dp))
        return xs, ws

def references():
    with mp.workdps(90):
        r = {}
        r['f1'] = (mp.e - 1 / mp.e) ** 2
        r['f2'] = mp.cos(1) * mp.sin(2) * 2 * mp.sin(3) / 3
        s, t = mp.sec(mp.pi / 4), mp.tan(mp.pi / 4)                    # int_0^{pi/4} sec^5 in closed form
        r['f4'] = mp.mpf(8) / 5 * (s ** 3 * t / 4 + mp.mpf(3) / 8 * (s * t + mp.log(s + t)))
        r['f6'] = mp.mpf(4) / 15 * (32 - 8 * mp.sqrt(2))
        f3a = 4 * mp.quad(lambda x: mp.atan(1 / mp.sqrt(1 + x * x)) / mp.sqrt(1 + x * x), [0, 1])
        f3b = mp.quad(lambda x, y: 1 / (1 + x * x + y * y), [-1, 0, 1], [-1, 0, 1])
        f5a = mp.sqrt(mp.pi / 2) * mp.quad(lambda x: mp.erf((4 * x + 1) / mp.sqrt(2)) - mp.erf((4 * x - 1) / mp.sqrt(2)),
                                           [-1, -mp.mpf(1) / 4, 0, mp.mpf(1) / 4, 1])
        f5b = mp.quad(lambda x, y: mp.exp(-(4 * x + y) ** 2 / 2), [-1, -0.5, 0, 0.5, 1], [-1, 0, 1])
        f4b = mp.mpf(8) / 5 * mp.quad(lambda th: mp.sec(th) ** 5, [0, mp.pi / 4])
        agree = {'f3': abs(f3a - f3b), 'f5': abs(f5a - f5b), 'f4': abs(r['f4'] - f4b)}
        r['f3'], r['f5'] = f3a, f5a
        return r, agree

INTEG = {'f1': lambda x, y: mp.exp(x + y), 'f2': lambda x, y: mp.cos(2 * x + 3 * y + 1),
         'f3': lambda x, y: 1 / (1 + x * x + y * y), 'f4': lambda x, y: (x * x + y * y) ** mp.mpf(1.5),
         'f5': lambda x, y: mp.exp(-(4 * x + y) ** 2 / 2), 'f6': lambda x, y: mp.sqrt(x + y + 2)}
SIZE = {0: 1, 1: 4, 2: 4, 3: 8}

def fs_rule(cert):
    """expand the certified centre (110 digits) into nodes and node weights"""
    types = cert['orbit_types']; z = [mp.mpf(v) for v in cert['centre']]
    no = len(types); c = no; pts = []
    for o, t in enumerate(types):
        w = z[o] / SIZE[t]
        if t == 0: nodes = [(0, 0)]
        elif t == 1: a = z[c]; c += 1; nodes = [(a, 0), (-a, 0), (0, a), (0, -a)]
        elif t == 2: a = z[c]; c += 1; nodes = [(a, a), (a, -a), (-a, a), (-a, -a)]
        else:
            a, b = z[c], z[c + 1]; c += 2
            nodes = [(sa * a, sb * b) for sa in (1, -1) for sb in (1, -1)] + [(sb * b, sa * a) for sa in (1, -1) for sb in (1, -1)]
        pts += [(mp.mpf(x), mp.mpf(y), w) for x, y in nodes]
    return pts

def run(root='.'):
    ref, agree = references()
    mp.mp.dps = 80
    rows = []
    for f in sorted(glob.glob(f'{root}/certificates/certificate_degree*.json')):
        cert = json.load(open(f)); pts = fs_rule(cert)
        row = {'family': 'FS', 'degree': cert['degree'], 'N': len(pts)}
        for k, g in INTEG.items(): row[k] = abs(mp.fsum(w * g(x, y) for x, y, w in pts) - ref[k])
        rows.append(row)
    for q in range(1, 15):
        xs, ws = gl(q, 90)
        row = {'family': 'GL', 'degree': 2 * q - 1, 'N': q * q}
        for k, g in INTEG.items():
            row[k] = abs(mp.fsum(ws[i] * ws[j] * g(xs[i], xs[j]) for i in range(q) for j in range(q)) - ref[k])
        rows.append(row)
    return ref, agree, rows

if __name__ == '__main__':
    ref, agree, rows = run()
    with open('results/accuracy_data_80.csv', 'w', newline='') as fh:
        w = csv.writer(fh); w.writerow(['family', 'degree', 'N'] + list(INTEG))
        for r in rows: w.writerow([r['family'], r['degree'], r['N']] + [mp.nstr(r[k], 15) for k in INTEG])
    old = {(r['family'], int(r['N'])): r for r in csv.DictReader(open('results/accuracy_data.csv'))}
    with open('results/accuracy_compare_40_80.csv', 'w', newline='') as fh:
        w = csv.writer(fh); w.writerow(['integrand', 'smallest_error_80', 'largest_abs_change', 'largest_rel_change', 'rule_with_largest_rel_change'])
        for k in INTEG:
            ch = [(abs(float(old[(r['family'], r['N'])][k]) - float(r[k])), abs(float(old[(r['family'], r['N'])][k]) - float(r[k])) / float(r[k]), f"{r['family']} N={r['N']}") for r in rows]
            a = max(c[0] for c in ch); rel = max(ch, key=lambda c: c[1])
            w.writerow([k, f"{float(min(r[k] for r in rows)):.3e}", f'{a:.3e}', f'{rel[1]:.3e}', rel[2]])
    print('reference agreement:', {k: mp.nstr(v, 3) for k, v in agree.items()})
    print(open('results/accuracy_compare_40_80.csv').read())
