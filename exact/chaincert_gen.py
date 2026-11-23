"""Two-stage ideal-membership certificate for the consistent degree-11 system (1,2,2,1), written with Singular
over Q. The direct cofactor matrix G = T F (nullcert_gen.py) needs more than 8 GB here; splitting the computation
removes the blow-up. Stage 1: J = the six moment equations in which the axis nodes do not occur; GJ = reduced
Groebner basis of J, with GJ_k = sum_i T1_ik J_i. Stage 2: I2 = GJ together with the six remaining moment
equations; G = reduced Groebner basis of I2, with G_k = sum_i T2_ik I2_i. Since GJ lies in J, which lies in I_c,
and G lies in <I2>, which lies in I_c, the two identities prove <G> in I_c. Output: nullcert/chain_k5_1221.txt"""
import os, sys, subprocess, time, sympy as sp
from mksys import build
k, cfg = 5, (1, 2, 2, 1)
V, eqs = build(k, cfg); names = [str(v) for v in V]
ps = [str(sp.expand(sp.fraction(sp.together(e))[0])).replace('**', '^') for e in eqs]
axis = {'W10', 'A10', 'W11', 'A11', 'W0'}
Jidx = [i for i, e in enumerate(eqs) if not ({str(s) for s in e.free_symbols} & axis)]
Ridx = [i for i in range(len(eqs)) if i not in Jidx]
out = sys.argv[1] if len(sys.argv) > 1 else "nullcert/chain_k5_1221.txt"
w = lambda tag, M: f'''for(j=1;j<=ncols({M});j++){{ for(i=1;i<=nrows({M});i++){{ write(l,"{tag} "+string(i)+" "+string(j)); q={M}[i,j]; write(l,"TERMS "+string(size(q))); for(t=1;t<=size(q);t++){{ write(l,string(q[t])); }} }} }}'''
s = f'''option(redSB); option(redTail);
ring r=0,({','.join(names)}),dp;
ideal J={','.join(ps[i] for i in Jidx)};
ideal R={','.join(ps[i] for i in Ridx)};
ideal GJ=std(J); matrix T1=lift(J,GJ);
ideal I2=GJ; int i; int j; int t; poly q;
for(i=1;i<=ncols(R);i++){{ I2[ncols(GJ)+i]=R[i]; }}
ideal G=std(I2); matrix T2=lift(I2,G);
link l=":w {out}";
write(l,"VARS"); write(l,"{','.join(names)}");
write(l,"JIDX {' '.join(str(i + 1) for i in Jidx)}"); write(l,"RIDX {' '.join(str(i + 1) for i in Ridx)}");
for(j=1;j<=ncols(GJ);j++){{ write(l,"GJ"); write(l,string(GJ[j])); }}
for(j=1;j<=ncols(G);j++){{ write(l,"G"); write(l,string(G[j])); }}
{w("T1", "T1")}
{w("T2", "T2")}
close(l);
quit;
'''
open(out + ".sing", "w").write(s)
t0 = time.time()
r = subprocess.run(["Singular", "-q", out + ".sing"], capture_output=True, text=True, timeout=3000)
if r.returncode != 0 or not os.path.exists(out) or 'error' in (r.stdout + r.stderr).lower():
    raise SystemExit(f"Singular failed (exit {r.returncode}): {(r.stdout + r.stderr)[-500:]}")
print(out, round(time.time() - t0, 1), 's', os.path.getsize(out) // 1024, 'kB')
