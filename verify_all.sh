#!/usr/bin/env bash
# One-command verification of every rigorous statement of the paper.
#   ./verify_all.sh          checks that need only Python (mpmath, SymPy, python-flint); about 15 minutes
#   ./verify_all.sh --full   adds the deterministic Singular Groebner bases of the systems marked D in Table 11
# Every step prints PASS or FAIL; the script exits with status 1 if any step fails.
set -u
cd "$(dirname "$0")"; ROOT="$(pwd)"
FULL=0; [ "${1:-}" = "--full" ] && FULL=1
FAILS=0
step () {   # step <name> <pattern that must appear in the output> <command...>
  local name="$1" pat="$2"; shift 2
  local out; out="$("$@" 2>&1)"; echo "$out" > "$ROOT/results/verify_$(echo "$name" | tr ' /' '__').log"
  if echo "$out" | grep -q -- "$pat"; then echo "PASS  $name"; else echo "FAIL  $name"; FAILS=$((FAILS+1)); fi
}
echo "Section 8.2: interval certificates"
step "independent Krawczyk verification of the 12 certificates" "ALL CERTIFICATES VERIFIED: True" python3 verification/verify_certificates.py certificates
step "negative control (shifted centre must fail)" "inclusion: False" python3 verification/negative_control.py
step "checker rejects five kinds of corrupted certificates" "TAMPER TEST PASSED: True" python3 verification/tamper_test.py
echo "Section 10: error constants"
step "rigorous enclosures of the constants of Table 13, compared with the published table" "ROWS IDENTICAL" sh -c 'python3 verification/error_constants_certified.py >/dev/null && cmp -s results/tab_optimal_rows.tex results/tab_optimal_rows_published.tex && echo ROWS IDENTICAL'
echo "Proposition 3.4"
step "exact 10x10 Jacobian minor" "det = -16384\*sqrt(3)/2187" python3 verification/minor_degree3.py
echo "Section 9: exact solution of the moment systems (run inside exact/results)"
cd exact/results
for f in sys_k*.ms.par run_k*.ms.par; do
  if head -c 4 "$f" | grep -q '^\[-1\]'; then continue; fi      # inconsistent system: no parametrization
  k=$(echo "$f" | sed -E 's/^[a-z]+_k([0-9])_.*/\1/'); c=$(echo "$f" | sed -E 's/^[a-z]+_k[0-9]_([0-9]{4}).*/\1/' | sed 's/./&,/g; s/,$//')
  step "parametrization check (f squarefree, gcd(f,g)=1, sound) k=$k cfg=$c" '"squarefree": true, "g_coprime_to_f": true, "sound": true, "degenerate_solutions_any_criterion": 0' python3 ../param_check_hom.py "$k" "$c" "$f"
  step "certified classification of the real solutions k=$k cfg=$c" "real solutions" python3 ../classify_certified.py "$k" "$c" "$f"
  step "nondegeneracy by ball arithmetic k=$k cfg=$c" "undecided 0" python3 ../degen_balls.py "$k" "$c" "$f"
done
for f in nullcert/cert_k*.txt; do
  case "$f" in *k4_0121*|*k4_0211*|*k5_1221*|*k5_0032*|*k5_0302*) continue;; esac   # consistent systems: --full
  k=$(echo "$f" | sed -E 's#nullcert/cert_k([0-9])_.*#\1#'); c=$(echo "$f" | sed -E 's#nullcert/cert_k[0-9]_([0-9]{4}).*#\1#' | sed 's/./&,/g; s/,$//')
  step "Nullstellensatz certificate 1 = sum t_i f_i, k=$k cfg=$c (independent check, FLINT)" "'inconsistent': True" python3 ../nullcert_verify.py "$k" "$c" "$f"
done
step "Groebner basis of (1,2,2,1): Buchberger criterion, inputs reduce to 0, vdim 8 (independent check, FLINT)" "'groebner_basis': True, 'vdim': 8}" python3 ../gb_check.py 5 1,2,2,1 m2cmp/sg_k5_1221.txt
step "two-stage cofactor certificate of (1,2,2,1): <G> contained in I_c (independent check, FLINT)" "'G_in_I': True" python3 ../chaincert_verify.py nullcert/chain_k5_1221.txt m2cmp/sg_k5_1221.txt
step "Table 11 counts from the certified classifications" "TABLE 10 COUNTS CONFIRMED: True" python3 ../check_counts.py
step "certificates of the three PI formulas (0,1,2,2) and containment of the parametrized solutions" "'parametrized_solution_in_box': True" python3 ../certify_028.py
step "Theorem 9.5: septic irreducible, factor degrees mod 17" "mod 17 factor degrees: \[2, 5\]" python3 ../galois_degree11.py
step "Theorem 9.5: discriminant, factorization mod 17 and certified root matching (Appendix B)" "THREE MATCHES" sh -c 'python3 ../galois_data.py | grep -c "in certified box: True" | grep -q "^3$" && echo THREE MATCHES' 
step "Proposition 9.3: explicit degree-9 formula" "all moment equations exact: True" python3 ../exact_degree09.py
step "Proposition 9.4: explicit 25-node formulas of degree 11" "exact: True" python3 ../exact11_25.py
if [ $FULL -eq 1 ]; then
  # expected (dim, vdim): inconsistent systems give the basis {1}, printed by Singular as dim -1, vdim 0
  # Groebner-basis certificates of four consistent deterministic systems: regenerated with Singular (lift),
  # then checked independently (cofactor identities, reduction of the inputs, Buchberger criterion, vdim).
  # (1,2,2,1): the direct lift needs more than 8 GB; its two-stage certificate is regenerated here and checked.
  python3 ../chaincert_gen.py /tmp/chain_regen_k5_1221.txt >/dev/null 2>&1
  step "regenerated two-stage certificate of (1,2,2,1) (independent check, FLINT)" "'G_in_I': True" python3 ../chaincert_verify.py /tmp/chain_regen_k5_1221.txt m2cmp/sg_k5_1221.txt
  for kc in "4 0,1,2,1 4" "4 0,2,1,1 8" "5 0,0,3,2 12" "5 0,3,0,2 12"; do
    set -- $kc; t=$(echo $2 | tr -d ,)
    python3 ../nullcert_gen.py "$1" "$2" >/dev/null 2>&1
    step "Groebner-basis certificate k=$1 cfg=$2, expect vdim $3 (independent check, FLINT)" "'groebner_basis': True, 'zero_dimensional': True, 'vdim': $3}" python3 ../nullcert_verify.py "$1" "$2" "nullcert/cert_k$1_$t.txt"
  done
  # second, independent deterministic engine: Macaulay2 must return the same reduced Groebner basis as Singular
  for kc in "4 1,1,1,1" "4 0,1,2,1" "4 0,2,1,1" "5 0,0,2,2" "5 0,1,1,2" "5 0,2,0,2" "5 0,1,3,1" "5 0,2,2,1" "5 0,3,1,1" "5 1,0,0,3" "5 1,0,2,2" "5 1,1,1,2" "5 1,2,0,2" "5 1,1,3,1" "5 1,2,2,1" "5 1,3,1,1" "5 0,0,3,2" "5 0,3,0,2"; do set -- $kc
    step "Macaulay2 and Singular return the same reduced Groebner basis, k=$1 cfg=$2" "identical reduced bases: True" python3 ../m2_crosscheck.py "$1" "$2"
  done
  while read k c exp; do
    step "Singular std over Q (deterministic), k=$k cfg=$c, expect $exp" "$exp" python3 ../singcheck.py "$k" 0 "$c"
  done <<'LIST'
4 1,1,1,1 dim -1 vdim 0
4 0,1,2,1 dim 0 vdim 4
4 0,2,1,1 dim 0 vdim 8
5 0,0,2,2 dim -1 vdim 0
5 0,1,1,2 dim -1 vdim 0
5 0,2,0,2 dim -1 vdim 0
5 0,1,3,1 dim -1 vdim 0
5 0,2,2,1 dim -1 vdim 0
5 0,3,1,1 dim -1 vdim 0
5 1,0,0,3 dim -1 vdim 0
5 1,0,2,2 dim -1 vdim 0
5 1,1,1,2 dim -1 vdim 0
5 1,2,0,2 dim -1 vdim 0
5 1,1,3,1 dim -1 vdim 0
5 1,2,2,1 dim 0 vdim 8
5 1,3,1,1 dim -1 vdim 0
5 0,0,3,2 dim 0 vdim 12
5 0,3,0,2 dim 0 vdim 12
LIST
fi
cd ../..
echo
if [ $FAILS -eq 0 ]; then echo "ALL CHECKS PASSED"; else echo "$FAILS CHECK(S) FAILED; see results/verify_*.log"; exit 1; fi
