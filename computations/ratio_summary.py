"""Equal-N comparison (Table 14): for each FS formula of degree 9..23, the GL error at the same
number of nodes is obtained by linear interpolation of log(error) in N between consecutive
tensor GL rules; reports min/median/max of FS error / interpolated GL error per integrand."""
import json, math, statistics
A = json.load(open('results/accuracy_results.json'))
gl = sorted(A['gl'], key=lambda r: r['N'])
out = {}
for f in ['f1', 'f2', 'f3', 'f4', 'f5', 'f6']:
    rat = []
    for r in A['fs']:
        if r['degree'] < 9: continue
        N = r['N']
        for a, b in zip(gl, gl[1:]):
            if a['N'] <= N <= b['N']:
                t = (N - a['N']) / (b['N'] - a['N'])
                g = math.exp((1 - t) * math.log(a[f]) + t * math.log(b[f])); break
        rat.append(r[f] / g)
    out[f] = [min(rat), statistics.median(rat), max(rat)]
json.dump(out, open('results/accuracy_ratio_summary.json', 'w'), indent=1); print(out)
