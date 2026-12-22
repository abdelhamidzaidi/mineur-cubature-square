#!/usr/bin/env bash
# One-command verification of every rigorous statement of the paper.
#   ./verify_all.sh            checks that need only Python (mpmath, SymPy, python-flint); about 6 minutes
#   ./verify_all.sh --full     adds the Groebner-basis certificates of the four consistent systems (0,1,2,1), (0,2,1,1),
#                              (0,0,3,2), (0,3,0,2), regenerated with Singular and checked independently, and the
#                              comparisons with Singular std and Macaulay2; REQUIRED for the complete certification of
#                              the consistent systems behind Theorem 9.1 (about 20 minutes)
#   ./verify_all.sh --selftest tests the runner itself on synthetic outputs (also run as the first step of every run)
# Every step prints PASS or FAIL; the script exits with status 1 if any step fails.
# Each checker lists every condition it requires, with its value, and ends with VERDICT: PASS or FAIL;
# a step passes only if the exit status is 0, the verdict is PASS and the extra strings given below occur.
set -u
cd "$(dirname "$0")"; ROOT="$(pwd)"
FULL=0; [ "${1:-}" = "--full" ] && FULL=1
SELFTEST=0; [ "${1:-}" = "--selftest" ] && SELFTEST=1
FAILS=0; NSTEP=0
LOGDIR="$ROOT/results/logs"; [ $SELFTEST -eq 1 ] && LOGDIR="$(mktemp -d)"
step () {   # step <name> <extra fixed strings, separated by ';;', or ''> <command...>
  # A check passes only if (1) the command exits with status 0, (2) its output contains the line
  # "VERDICT: PASS", which each checker prints after listing every required condition with its value,
  # (3) the output contains no "VERDICT: FAIL" and no "= False" among the required conditions, and
  # (4) every extra fixed string given in the second argument occurs in the output.
  local name="$1" pats="$2"; shift 2
  local out status ok=1
  local t0=$SECONDS
  out="$("$@" 2>&1)"; status=$?
  local dt=$((SECONDS-t0))
  NSTEP=$((NSTEP+1)); mkdir -p "$LOGDIR"
  { echo "# step $NSTEP: $name"; echo "# command: $*"; echo "$out"; echo "# exit status: $status"; echo "# wall time: ${dt} s"; } > "$LOGDIR/step_$(printf '%03d' $NSTEP).log"
  [ $status -eq 0 ] || ok=0
  echo "$out" | grep -qxF "VERDICT: PASS" || ok=0
  echo "$out" | grep -qF "VERDICT: FAIL" && ok=0
  echo "$out" | sed -n '/^REQUIRED CONDITIONS:/,/^VERDICT:/p' | grep -qF "= False" && ok=0
  if [ -n "$pats" ]; then
    while IFS= read -r p; do
      [ -z "$p" ] && continue
      echo "$out" | grep -qF -- "$p" || ok=0
    done <<< "$(printf '%s' "$pats" | sed 's/;;/\n/g')"
  fi
  if [ $ok -eq 1 ]; then echo "PASS  $name  [${dt} s]"; else echo "FAIL  $name (exit status $status)  [${dt} s]"; FAILS=$((FAILS+1)); fi
}
finish () {   # overall verdict of a run: exit status 1 if any step failed
  echo
  if [ $FAILS -eq 0 ]; then echo "ALL CHECKS PASSED"; else echo "$FAILS CHECK(S) FAILED; see results/logs/step_*.log"; exit 1; fi
}
if [ $SELFTEST -eq 1 ]; then
  # Synthetic checker outputs. The first must be accepted; each of the others violates one rule of step()
  # and must be rejected. Finally, a run containing a rejected step must end with exit status 1.
  ok_out='print("REQUIRED CONDITIONS:"); print("  c1 = True"); print("  c2 = True"); print("VERDICT: PASS"); print("expected result")'
  expect () {   # expect <PASS|FAIL> <description> <python code> [extra strings]
    local want="$1" desc="$2" code="$3" pats="${4:-expected result}" before=$FAILS
    step "$desc" "$pats" python3 -c "$code" > /dev/null      # not in a subshell: FAILS must be updated
    local got=PASS; [ $FAILS -gt $before ] && got=FAIL
    FAILS=$before
    if [ "$got" = "$want" ]; then echo "  ok      $desc: rejected=$([ $got = FAIL ] && echo yes || echo no)"; else echo "  WRONG   $desc: expected $want, got $got"; ST_BAD=$((ST_BAD+1)); fi
  }
  ST_BAD=0
  echo "REQUIRED BEHAVIOUR OF step():"
  expect PASS "valid output, all conditions True, exit 0" "$ok_out"
  expect FAIL "no verdict line" 'print("REQUIRED CONDITIONS:"); print("  c1 = True"); print("expected result")'
  expect FAIL "verdict PASS but one condition False" 'print("REQUIRED CONDITIONS:"); print("  c1 = True"); print("  c2 = False"); print("VERDICT: PASS"); print("expected result")'
  expect FAIL "verdict PASS but exit status 1" "$ok_out; import sys; sys.exit(1)"
  expect FAIL "verdict PASS but an expected string is missing" "$ok_out" "expected result;;same_system: True"
  expect FAIL "contradictory verdicts PASS and FAIL" "$ok_out; print(\"VERDICT: FAIL\")"
  expect FAIL "verdict line not exact (VERDICT: PASSED)" 'print("REQUIRED CONDITIONS:"); print("  c1 = True"); print("VERDICT: PASSED"); print("expected result")'
  expect FAIL "checker crashes before its verdict" 'print("REQUIRED CONDITIONS:"); raise RuntimeError("crash")'
  FAILS=0; step "a mandatory check that fails" "" python3 -c 'print("VERDICT: FAIL")' >/dev/null
  ( finish ) >/dev/null; overall=$?
  echo "  ok      a run with one failed step ends with exit status $overall" | sed "s/^  ok /$([ $overall -eq 1 ] && echo '  ok ' || echo '  WRONG')/"
  [ $overall -eq 1 ] || ST_BAD=$((ST_BAD+1))
  rm -rf "$LOGDIR"
  echo "REQUIRED CONDITIONS:"
  echo "  every case handled as required = $([ $ST_BAD -eq 0 ] && echo True || echo False)"
  if [ $ST_BAD -eq 0 ]; then echo "VERDICT: PASS"; exit 0; else echo "VERDICT: FAIL"; exit 1; fi
fi
echo "Runner"
step "self-test of the runner: invalid checker outputs are rejected and a failed step fails the run" "every case handled as required = True" bash "$ROOT/verify_all.sh" --selftest
echo "Section 8.2: interval certificates"
step "independent Krawczyk verification of the 12 certificates" "ALL CERTIFICATES VERIFIED: True" python3 verification/verify_certificates.py certificates
step "negative control (shifted centre must fail)" "inclusion: False" python3 verification/negative_control.py
step "checker rejects five kinds of corrupted certificates" "TAMPER TEST PASSED: True" python3 verification/tamper_test.py
echo "Section 10: error constants"
step "rigorous enclosures of the constants of Table 13, compared with the published table" "ROWS IDENTICAL" sh -c 'python3 verification/error_constants_certified.py >/dev/null && cmp -s results/tab_optimal_rows.tex results/tab_optimal_rows_published.tex && echo ROWS IDENTICAL && echo "VERDICT: PASS"'
echo "Proposition 3.4"
step "exact 10x10 Jacobian minor" "det = -16384*sqrt(3)/2187" python3 verification/minor_degree3.py
echo "Section 9: exact solution of the moment systems (run inside exact/results)"
cd exact/results
for f in sys_k*.ms.par run_k*.ms.par; do
  if head -c 4 "$f" | grep -q '^\[-1\]'; then continue; fi      # inconsistent system: no parametrization
  k=$(echo "$f" | sed -E 's/^[a-z]+_k([0-9])_.*/\1/'); c=$(echo "$f" | sed -E 's/^[a-z]+_k[0-9]_([0-9]{4}).*/\1/' | sed 's/./&,/g; s/,$//')
  step "parametrization check (f squarefree, gcd(f,g)=1, sound, separating form recovered) k=$k cfg=$c" '"squarefree": true;;"g_coprime_to_f": true;;"sound": true;;"separating_form_recovered": true;;"degenerate_solutions_any_criterion": 0' python3 ../param_check_hom.py "$k" "$c" "$f"
  step "certified classification of the real solutions k=$k cfg=$c" "real solutions" python3 ../classify_certified.py "$k" "$c" "$f"
  step "nondegeneracy by ball arithmetic k=$k cfg=$c" "undecided 0" python3 ../degen_balls.py "$k" "$c" "$f"
done
for f in nullcert/cert_k*.txt; do
  case "$f" in *k4_0121*|*k4_0211*|*k5_1221*|*k5_0032*|*k5_0302*) continue;; esac   # consistent systems: --full
  k=$(echo "$f" | sed -E 's#nullcert/cert_k([0-9])_.*#\1#'); c=$(echo "$f" | sed -E 's#nullcert/cert_k[0-9]_([0-9]{4}).*#\1#' | sed 's/./&,/g; s/,$//')
  step "Nullstellensatz certificate 1 = sum t_i f_i, k=$k cfg=$c (independent check, FLINT)" "'same_system': True;;'cofactors_ok': True;;'inconsistent': True" python3 ../nullcert_verify.py "$k" "$c" "$f" inconsistent
done
step "negative control: altered cofactor, altered system and wrong configuration must be rejected" "" python3 ../tamper_nullcert.py
step "Groebner basis of (1,2,2,1): Buchberger criterion, inputs reduce to 0, vdim 8 (independent check, FLINT)" "'F_in_ideal_of_G': True;;'groebner_basis': True;;'vdim': 8}" python3 ../gb_check.py 5 1,2,2,1 m2cmp/sg_k5_1221.txt 8
step "two-stage cofactor certificate of (1,2,2,1): <G> contained in I_c (independent check, FLINT)" "'GJ_in_J': True;;'G_in_ideal_of_GJ_and_R': True;;'G_equals_reference_basis': True;;'G_in_I': True" python3 ../chaincert_verify.py nullcert/chain_k5_1221.txt m2cmp/sg_k5_1221.txt
step "Table 11 counts from the certified classifications" "TABLE 10 COUNTS CONFIRMED: True" python3 ../check_counts.py
step "certificates of the three PI formulas (0,1,2,2) and containment of the parametrized solutions" "'parametrized_solution_in_box': True" python3 ../certify_028.py
step "Theorem 9.5: septic irreducible, factor degrees mod 17" "mod 17 factor degrees: [2, 5]" python3 ../galois_degree11.py
step "Theorem 9.5: discriminant, factorization mod 17 and certified root matching (Appendix B)" "" python3 ../galois_data.py
step "Proposition 9.3: explicit degree-9 formula" "all moment equations exact: True" python3 ../exact_degree09.py
step "Proposition 9.4: explicit 25-node formulas of degree 11" "exact: True" python3 ../exact11_25.py
if [ $FULL -eq 1 ]; then
  # expected (dim, vdim): inconsistent systems give the basis {1}, printed by Singular as dim -1, vdim 0
  # Groebner-basis certificates of four consistent deterministic systems: regenerated with Singular (lift),
  # then checked independently (cofactor identities, reduction of the inputs, Buchberger criterion, vdim).
  # (1,2,2,1): the direct lift needs more than 8 GB; its two-stage certificate is regenerated here and checked.
  rm -f /tmp/chain_regen_k5_1221.txt
  python3 ../chaincert_gen.py /tmp/chain_regen_k5_1221.txt >/dev/null 2>&1
  step "regenerated two-stage certificate of (1,2,2,1) (independent check, FLINT)" "'GJ_in_J': True;;'G_in_ideal_of_GJ_and_R': True;;'G_equals_reference_basis': True;;'G_in_I': True" python3 ../chaincert_verify.py /tmp/chain_regen_k5_1221.txt m2cmp/sg_k5_1221.txt
  for kc in "4 0,1,2,1 4" "4 0,2,1,1 8" "5 0,0,3,2 12" "5 0,3,0,2 12"; do
    set -- $kc; t=$(echo $2 | tr -d ,)
    rm -f "nullcert/cert_k$1_$t.txt"                       # never check a certificate left by an earlier run
    python3 ../nullcert_gen.py "$1" "$2" >/dev/null 2>&1
    step "Groebner-basis certificate k=$1 cfg=$2, expect vdim $3 (independent check, FLINT)" "'same_system': True;;'cofactors_ok': True;;'inconsistent': False;;'F_in_ideal_of_G': True;;'groebner_basis': True;;'zero_dimensional': True;;'vdim': $3}" python3 ../nullcert_verify.py "$1" "$2" "nullcert/cert_k$1_$t.txt" "$3"
  done
  # second, independent deterministic engine: Macaulay2 must return the same reduced Groebner basis as Singular
  for kc in "4 1,1,1,1" "4 0,1,2,1" "4 0,2,1,1" "5 0,0,2,2" "5 0,1,1,2" "5 0,2,0,2" "5 0,1,3,1" "5 0,2,2,1" "5 0,3,1,1" "5 1,0,0,3" "5 1,0,2,2" "5 1,1,1,2" "5 1,2,0,2" "5 1,1,3,1" "5 1,2,2,1" "5 1,3,1,1" "5 0,0,3,2" "5 0,3,0,2"; do set -- $kc
    step "Macaulay2 and Singular return the same reduced Groebner basis, k=$1 cfg=$2" "identical reduced bases: True" python3 ../m2_crosscheck.py "$1" "$2"
  done
  while read k c exp; do
    set -- $exp
    step "Singular std over Q (deterministic), k=$k cfg=$c, expect dim $2 vdim $4" "dim $2 vdim $4" python3 ../singcheck.py "$k" 0 "$c" "$2" "$4"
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
finish
