"""Accuracy study (Section 10.3). All sums and reference values in 40-digit arithmetic (mpmath),
so errors are resolved down to about 1e-35; FS nodes/weights from data/nodes_degreeXX.csv (50 digits);
tensor Gauss-Legendre nodes computed in mpmath by Newton's method on P_q."""
import glob, json, mpmath as mp
mp.mp.dps = 40
def gl(q):
    xs, ws = [], []
    for i in range(1, q + 1):
        x = mp.cos(mp.pi * (i - mp.mpf(1) / 4) / (q + mp.mpf(1) / 2))
        for _ in range(100):
            p0, p1 = mp.mpf(1), x
            for l in range(1, q): p0, p1 = p1, ((2 * l + 1) * x * p1 - l * p0) / (l + 1)
            dp = q * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp; x -= dx
            if abs(dx) < mp.mpf(10) ** -45: break
        p0, p1 = mp.mpf(1), x
        for l in range(1, q): p0, p1 = p1, ((2 * l + 1) * x * p1 - l * p0) / (l + 1)
        dp = q * (x * p1 - p0) / (x * x - 1)
        xs.append(x); ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws
F = {
 'f1': (lambda x, y: mp.exp(x + y), lambda: (mp.e - 1 / mp.e) ** 2, 'exp(x+y)'),
 'f2': (lambda x, y: mp.cos(2 * x + 3 * y + 1), lambda: mp.cos(1) * mp.sin(2) * 2 * mp.sin(3) / 3, 'cos(2x+3y+1)'),
 'f3': (lambda x, y: 1 / (1 + x * x + y * y), lambda: mp.quad(lambda x, y: 1 / (1 + x * x + y * y), [-1, 0, 1], [-1, 0, 1]), '1/(1+x^2+y^2)'),
 'f4': (lambda x, y: (x * x + y * y) ** mp.mpf(1.5), lambda: mp.mpf(8) / 5 * mp.quad(lambda t: mp.sec(t) ** 5, [0, mp.pi / 4]), '(x^2+y^2)^(3/2)'),
 'f5': (lambda x, y: mp.exp(-(4 * x + y) ** 2 / 2), lambda: mp.quad(lambda x, y: mp.exp(-(4 * x + y) ** 2 / 2), [-1, 0, 1], [-1, 0, 1]), 'exp(-(4x+y)^2/2)'),
 'f6': (lambda x, y: mp.sqrt(x + y + 2), lambda: mp.mpf(4) / 15 * (32 - 8 * mp.sqrt(2)), 'sqrt(x+y+2)'),
}
ref = {k: v[1]() for k, v in F.items()}
fs = []
for f in sorted(glob.glob('data/nodes_degree*.csv')):
    deg = int(f[-6:-4]); pts = []
    for line in open(f):
        if line[0] in '#x': continue
        x, y, w = line.strip().split(','); pts.append((mp.mpf(x), mp.mpf(y), mp.mpf(w)))
    fs.append((deg, pts))
out = {'reference': {k: mp.nstr(v, 30) for k, v in ref.items()}, 'fs': [], 'gl': []}
for deg, pts in fs:
    row = {'degree': deg, 'N': len(pts)}
    for k, (f, _, _) in F.items(): row[k] = float(abs(mp.fsum(w * f(x, y) for x, y, w in pts) - ref[k]))
    out['fs'].append(row)
for q in range(1, 15):
    xs, ws = gl(q); row = {'degree': 2 * q - 1, 'N': q * q}
    for k, (f, _, _) in F.items():
        row[k] = float(abs(mp.fsum(ws[i] * ws[j] * f(xs[i], xs[j]) for i in range(q) for j in range(q)) - ref[k]))
    out['gl'].append(row)
json.dump(out, open('results/accuracy_results.json', 'w'), indent=1)
for r in out['fs']: print('FS', r)
for r in out['gl']: print('GL', r)
