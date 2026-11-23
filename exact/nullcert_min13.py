"""Find a small subsystem that is inconsistent modulo the prime 32003 (greedy removal of equations, Singular std
over Z/32003), then compute over Q, with Singular's lift, a Nullstellensatz certificate 1 = sum_i T_i f_i using
only that subsystem. The certificate (cofactors of the other equations are 0) is written in the format of
nullcert_gen.py and verified independently by nullcert_verify.py; the modular step only selects equations."""
import sys, subprocess, time, sympy as sp
from mksys import build
def sing(script, timeout):
    return subprocess.run(['Singular', '-q'], input=script, capture_output=True, text=True, timeout=timeout).stdout
import os; MS = os.environ.get('MSOLVE', 'msolve')
def inconsistent_modp(V, ps, idx):
    """msolve over F_65521 (fast F4); used only to choose which equations enter the certificate"""
    if not idx: return False
    open('/tmp/nm.ms', 'w').write(','.join(map(str, V)) + "\n65521\n" + ',\n'.join(ps[i] for i in idx) + "\n")
    try: subprocess.run([MS, '-f', '/tmp/nm.ms', '-o', '/tmp/nm.out'], capture_output=True, timeout=300)
    except subprocess.TimeoutExpired: return False
    return open('/tmp/nm.out').read().strip().startswith('[-1]')
def inconsistent_modp_singular(V, ps, idx):
    if not idx: return False
    s = f"ring r=32003,({','.join(map(str, V))}),dp; ideal I={','.join(ps[i] for i in idx)}; ideal G=std(I); print(dim(G)); quit;\n"
    try: return sing(s, 20).split()[0] == '-1'
    except subprocess.TimeoutExpired: return False          # treated as 'keep the equation'
def run(k, cfg, per_try=120):
    V, eqs = build(k, cfg)
    ps = [str(sp.expand(sp.fraction(sp.together(e))[0])).replace('**', '^') for e in eqs]
    # candidate subsystems: the full system, then the systems without the last 1, 2, ... equations, and without
    # each single equation; a candidate is tried over Q only if it is inconsistent modulo 32003
    n = len(ps); cands = [list(range(n))] + [list(range(n - d)) for d in range(1, 4)] + [[j for j in range(n) if j != i] for i in range(n - 1, -1, -1)]
    seen = set()
    for idx in cands:
        if tuple(idx) in seen or not inconsistent_modp(V, ps, idx): continue
        seen.add(tuple(idx))
        r = attempt(k, cfg, V, ps, idx, per_try)
        if r['done']: return r
    return dict(done=False)
def attempt(k, cfg, V, ps, idx, timeout):
    tag = f"k{k}_{''.join(map(str, cfg))}"; out = f"nullcert/cert_{tag}.txt"
    sub = ','.join(ps[i] for i in idx)
    s = f'''option(redSB);
ring r=0,({','.join(map(str, V))}),dp;
ideal I={','.join(ps)};
ideal J={sub};
ideal G=std(J);
matrix T=lift(J,G);
link l=":w {out}";
write(l,"VARS"); write(l,"{','.join(map(str, V))}");
int i; int j;
for(i=1;i<=ncols(I);i++){{ write(l,"F"); write(l,string(I[i])); }}
write(l,"NG"); write(l,string(ncols(G)));
for(j=1;j<=ncols(G);j++){{ write(l,"G"); write(l,string(G[j])); }}
'''
    pos = {i: n + 1 for n, i in enumerate(idx)}
    for i in range(len(ps)):
        if i in pos: s += f'for(j=1;j<=ncols(G);j++){{ write(l,"T {i+1} "+string(j)); write(l,string(T[{pos[i]},j])); }}\n'
        else: s += f'for(j=1;j<=ncols(G);j++){{ write(l,"T {i+1} "+string(j)); write(l,"0"); }}\n'
    s += 'close(l); print("DONE"); quit;\n'
    t0 = time.time()
    try: o = sing(s, timeout)
    except subprocess.TimeoutExpired: o = ''
    return dict(subsystem=[i + 1 for i in idx], file=out, done='DONE' in o, seconds=round(time.time() - t0, 1))
if __name__ == "__main__":
    k = int(sys.argv[1]); cfg = tuple(int(c) for c in sys.argv[2].split(','))
    print(k, cfg, run(k, cfg, int(sys.argv[3]) if len(sys.argv) > 3 else 120), flush=True)
