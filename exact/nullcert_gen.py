"""Generate independently checkable certificates for a moment system with Singular over Q:
the reduced Groebner basis G of I (degree reverse lexicographic order, variables in the order of mksys.build)
and a cofactor matrix T with G_j = sum_i T_ij f_i (Singular's lift). For an inconsistent system G = {1}
and T is a Nullstellensatz certificate 1 = sum_i T_i f_i. Output: nullcert/cert_kK_CCCC.txt"""
import os, sys, subprocess, time, sympy as sp
from mksys import build
def gen(k, cfg, timeout=3000, coords_first=False):
    V, eqs = build(k, cfg)
    if coords_first: V = [x for x in V if not str(x).startswith('W')] + [x for x in V if str(x).startswith('W')]
    ps = [str(sp.expand(sp.fraction(sp.together(e))[0])).replace('**', '^') for e in eqs]
    tag = f"k{k}_{''.join(map(str, cfg))}"; out = f"nullcert/cert_{tag}.txt"
    s = f'''option(redSB); option(redTail);
ring r=0,({','.join(map(str, V))}),dp;
ideal I={','.join(ps)};
ideal G=std(I);
matrix T=lift(I,G);
link l=":w {out}";
write(l,"VARS"); write(l,"{','.join(map(str, V))}");
write(l,"NGENS"); write(l,string(ncols(I)));
int i; int j;
for(i=1;i<=ncols(I);i++){{ write(l,"F"); write(l,string(I[i])); }}
write(l,"NG"); write(l,string(ncols(G)));
for(j=1;j<=ncols(G);j++){{ write(l,"G"); write(l,G[j]); }}
poly q; int t;
for(j=1;j<=ncols(G);j++){{ for(i=1;i<=ncols(I);i++){{ write(l,"T "+string(i)+" "+string(j)); q=T[i,j]; write(l,"TERMS "+string(size(q))); for(t=1;t<=size(q);t++){{ write(l,string(q[t])); }} }} }}
close(l);
quit;
'''
    fn = f"nullcert/gen_{tag}.sing"; open(fn, 'w').write(s)
    t0 = time.time()
    r = subprocess.run(['Singular', '-q', fn], capture_output=True, text=True, timeout=timeout)
    if r.returncode != 0 or not os.path.exists(out) or 'error' in (r.stdout + r.stderr).lower():
        raise SystemExit(f"Singular failed (exit {r.returncode}): {(r.stdout + r.stderr)[-500:]}")
    return out, round(time.time() - t0, 1)
if __name__ == "__main__":
    k = int(sys.argv[1]); cfg = tuple(int(c) for c in sys.argv[2].split(','))
    print(k, cfg, gen(k, cfg, int(sys.argv[3]) if len(sys.argv) > 3 else 3000, coords_first='--coords-first' in sys.argv), flush=True)
