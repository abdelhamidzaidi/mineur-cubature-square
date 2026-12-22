"""Check of the precision of the accuracy study: the errors of f1, f2 and f6, whose integrals are known in
closed form, are recomputed in 80-digit arithmetic and compared with the 40-digit values of
results/accuracy_data.csv. Output: results/accuracy_recheck80.txt."""
import glob, csv, mpmath as mp
old = {(r['family'], int(r['N'])): r for r in csv.DictReader(open('results/accuracy_data.csv'))}
mp.mp.dps = 80
def gl(q):
    xs, ws = [], []
    for i in range(1, q + 1):
        x = mp.cos(mp.pi * (i - mp.mpf(1) / 4) / (q + mp.mpf(1) / 2))
        for _ in range(200):
            p0, p1 = mp.mpf(1), x
            for l in range(1, q): p0, p1 = p1, ((2 * l + 1) * x * p1 - l * p0) / (l + 1)
            dp = q * (x * p1 - p0) / (x * x - 1); dx = p1 / dp; x -= dx
            if abs(dx) < mp.mpf(10) ** -75: break
        p0, p1 = mp.mpf(1), x
        for l in range(1, q): p0, p1 = p1, ((2 * l + 1) * x * p1 - l * p0) / (l + 1)
        dp = q * (x * p1 - p0) / (x * x - 1); xs.append(x); ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws
F = {'f1': (lambda x, y: mp.exp(x + y), (mp.e - 1 / mp.e) ** 2),
     'f2': (lambda x, y: mp.cos(2 * x + 3 * y + 1), mp.cos(1) * mp.sin(2) * 2 * mp.sin(3) / 3),
     'f6': (lambda x, y: mp.sqrt(x + y + 2), mp.mpf(4) / 15 * (32 - 8 * mp.sqrt(2)))}
out, worst = [], {k: 0.0 for k in F}
def record(fam, N, k, e):
    o = float(old[(fam, N)][k]); rel = abs(o - e) / e
    worst[k] = max(worst[k], rel); out.append(f'{fam},{N},{k},{o:.6e},{e:.6e},{rel:.2e}')
for q in range(1, 15):
    xs, ws = gl(q)
    for k, (f, I) in F.items():
        record('GL', q * q, k, float(abs(mp.fsum(ws[i] * ws[j] * f(xs[i], xs[j]) for i in range(q) for j in range(q)) - I)))
for fn in sorted(glob.glob('data/nodes_degree*.csv')):
    pts = []
    for line in open(fn):
        if line[0] in '#x': continue
        x, y, w = line.strip().split(','); pts.append((mp.mpf(x), mp.mpf(y), mp.mpf(w)))
    for k, (f, I) in F.items():
        record('FS', len(pts), k, float(abs(mp.fsum(w * f(x, y) for x, y, w in pts) - I)))
summary = 'largest relative change of an error, 40 -> 80 digits: ' + ', '.join(f'{k} {v:.2e}' for k, v in worst.items())
open('results/accuracy_recheck80.txt', 'w').write('family,N,integrand,error_40_digits,error_80_digits,relative_change\n' + '\n'.join(out) + '\n# ' + summary + '\n')
print(summary)
