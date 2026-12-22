# Supplementary material

Abdelhamid Taieb Zaidi, *Mineur's method revisited: exact cubature formulas on the square and certified formulas through degree 23*.

Version 1.2.0 (December 2026), prepared for the revised manuscript. Compared with v1.1.0:

* every checking program now ends with the list of the conditions it requires, each with its value, then a single line `VERDICT: PASS` or `VERDICT: FAIL`, and exits with status 0 or 1 (common module `exact/verdict.py`, copied to `verification/verdict.py`);
* `exact/nullcert_verify.py` requires `same_system` (the stored equations are the moment equations rebuilt from the configuration) and `cofactors_ok` (every cofactor identity holds) for every certificate, and in addition either `inconsistent`, or the reduction of the inputs to 0, Buchberger's criterion, zero-dimensionality and the expected `vdim`, given on the command line;
* `verify_all.sh` accepts a check only if the program exits with status 0, prints `VERDICT: PASS`, prints no required condition with the value `False`, and prints the expected strings listed for that check (for every algebraic certificate these include `'same_system': True` and `'cofactors_ok': True`); in v1.1.0 it looked only for one expected string in the output;
* new negative control `exact/tamper_nullcert.py`: the algebraic checker must reject an altered cofactor, an altered system and a certificate presented for another configuration;
* `exact/param_check_hom.py` also checks that the separating linear form is recovered, l(x(t)) = t in Q[t]/(f), so that distinct roots of f give distinct solutions; `classify_certified.py` and `degen_balls.py` require that all deg f roots be isolated as simple roots;
* `./verify_all.sh --selftest` tests the runner itself: eight synthetic checker outputs (one valid, seven invalid: no verdict, a condition False, nonzero exit status, a missing expected string, contradictory verdicts, an inexact verdict line, a crash) and a run with one failed step, which must end with exit status 1; the self-test is the first step of every run, and removing any one rule of the runner makes it fail;
* the full mode deletes every regenerated certificate before regenerating it, so that a file left by an earlier run is never checked;
* new `exact/certificate_stats.py` (sizes, degrees, digits and checking times of the Nullstellensatz certificates, Table A2 in Appendix F of the paper) and `computations/accuracy80.py` (complete repeat of the accuracy study in 80-digit arithmetic, all six integrands, Gauss-Legendre rules recomputed with 90 digits, FS rules from the 110-digit certified centres; outputs `results/accuracy_data_80.csv` and `results/accuracy_compare_40_80.csv`);
* Figure 3 (`computations/plot_accuracy.py`) now has a separate error scale in each panel;
* complete runs of `./verify_all.sh` and `./verify_all.sh --full`, with one log file per check in `results/logs/`.

The certificate files and all data files are unchanged from v1.1.0. The SHA-256 checksum of every file is listed in `MANIFEST.sha256`; check it with `sha256sum -c MANIFEST.sha256`.

## One-command verification

    ./verify_all.sh            # Python only, about 6 minutes on two cores
    ./verify_all.sh --full     # about 20 minutes; adds the Groebner-basis certificates of four consistent systems marked D
                               # (regenerated with Singular, up to about 1.3 GB of text, then checked independently),
                               # the Macaulay2/Singular comparison of reduced bases for every system marked D,
                               # and Singular's deterministic std for every system marked D
    ./verify_all.sh --selftest # tests the runner itself (also the first step of every run)

Scope of the two modes. The default mode checks every stored certificate: the 13 Nullstellensatz certificates, the two-stage certificate of (1,2,2,1), the 12 Krawczyk certificates, and all parametrizations, classifications and explicit formulas. The Groebner-basis certificates (cofactor matrices) of the four consistent systems (0,1,2,1), (0,2,1,1) (degree 9) and (0,0,3,2), (0,3,0,2) (degree 11) are 29 MB to 646 MB and are not stored. **The full mode is required for the complete certification of these four systems**, two of which, (0,1,2,1) and (0,2,1,1), enter Theorem 9.1.

The script runs every check that supports a rigorous statement of the paper, prints `PASS` or `FAIL` for each with its running time, writes the command, the complete output, the exit status and the time of each check to `results/logs/step_NNN.log`, and ends with `ALL CHECKS PASSED` or the number of failures.

A check passes only if all of the following hold: the program exits with status 0; its output contains the line `VERDICT: PASS`, which the program prints after listing every required condition with its value; no required condition is printed with the value `False`; and every expected string given for the check in `verify_all.sh` occurs in the output. For example, the check of a Nullstellensatz certificate prints

    REQUIRED CONDITIONS:
      same_system (F rebuilt from the configuration) = True
      cofactors_ok (G_j = sum_i T_ij F_i for every j) = True
      inconsistent (G = {1}) = True
    VERDICT: PASS

and `verify_all.sh` also requires the strings `'same_system': True`, `'cofactors_ok': True` and `'inconsistent': True` in the dictionary printed above these lines.

## Environment

Python 3.13, mpmath 1.3.0, NumPy 2.5, SciPy 1.18, SymPy 1.14, Matplotlib 3.11, python-flint 0.9.0 (FLINT with Arb ball arithmetic), Singular 4.3.2, Macaulay2 1.22, msolve 0.11.0. Set the environment variable `MSOLVE` to the msolve executable if it is not on the path; msolve is needed only to recompute the parametrizations, which are included.

Resources: all computations and checks were run on a Linux machine with two cores and 8 GB of memory. `./verify_all.sh` needs only Python with the packages above; `--full` also needs Singular and Macaulay2 on the path.

Expected output: one line `PASS  <check>` per check, grouped by section of the paper, and the final line `ALL CHECKS PASSED`. The outputs of the runs of version 1.2.0 (22 December 2026) are stored in `results/verify_all_output.txt` (default mode, run in a fresh copy of the repository) and `results/verify_all_full_output.txt` (`--full`), with their running times; the logs of the full run are in `results/logs/`.

## What is rigorous and what is not

| Folder | Status | Content |
|---|---|---|
| `verification/` | rigorous (outward-rounded interval arithmetic or exact arithmetic) | Krawczyk certification, independent verifier, exact Jacobian minor, exact integer checks of the counts |
| `exact/` | rigorous where Table 11 says D or P (every D entry has an algebraic certificate checked by an independent program); multimodular, not certified, where it says M | exact solution of the moment systems, Section 9 |
| `computations/` | ordinary 40-digit computations, not certified | accuracy tests, error constants, comparison with published formulas |
| `exploration/` | exploratory; no conclusion drawn from it is a proof | numerical searches, unbalanced configurations, linear-programming estimates, all search logs |

`certificates/` and `data/` hold the certified formulas; `results/` holds the tables, the logs of the rigorous checks and the outputs of `computations/`.

## Conventions

* Degree m = 2k+1. Orbits under the dihedral group of order eight: type 0 = origin (1 node); type 1 = (±a,0),(0,±a) (4 nodes); type 2 = (±a,±a) (4 nodes); type 3 = (±a,±b),(±b,±a), a > b > 0 (8 nodes).
* Configuration (n0,n1,n2,n3) = numbers of orbits of each type; N = n0 + 4n1 + 4n2 + 8n3.
* Unknowns of a certificate: the total orbit weights W_1..W_n in the order of `orbit_types`, then the coordinates (a for types 1 and 2; a, b for type 3). The weight of each node is w = W/|o| with |o| = 1, 4, 4, 8.
* Certification equations: psi_ij(x,y) = P_2i(x)P_2j(y) + P_2j(x)P_2i(y), 0 <= j <= i, i+j <= k, right-hand side 8 for (i,j) = (0,0) and 0 otherwise. The independent verifier uses instead the monomial equations sum_o W_o mu_o(x^{2r}y^{2s}) = 4/((2r+1)(2s+1)).
* Exact systems (Section 9): unknowns W (total weight of each orbit), A = a² (types 1 and 2), S = a²+b² and P = a²b² (type 3), named e.g. W10, A10, W20, A20, S30, P30, where the first digit is the orbit type and the second numbers the orbits of that type. The variable order of each system is the order in the first line of its `.ms` file.

## verification/ (Section 8.2, Proposition 3.4, Tables 6, 7, 8, 9, 14, 22)

Run from this directory.

| Script | Purpose |
|---|---|
| `certify.py`, `fs_system.py` | `python3 verification/certify.py verification/source_formulas.json` refines each formula by Newton's method (110 digits) and applies the Krawczyk test in 120-digit `mpmath.iv` interval arithmetic with box radius 1e-60; writes `certificates/certificate_degreeXX.json`. Interval endpoints are converted exactly and stored as outward-rounded 130-digit decimals |
| `verify_certificates.py` | independent verifier: reads only the certificates, writes the equations in monomial form with exact rational right-hand sides, codes the Jacobian separately, tests the outward rounding of `mpmath.iv` against exact rational arithmetic, and repeats the Krawczyk test; writes `results/worked_example_degree05.txt` (Appendix C) |
| `negative_control.py` | shifting the centre of the degree-23 formula by 1e-20 must make the test fail |
| `cert_table.py`, `export_data.py`, `gen_tables.py` | margins and condition numbers (`results/cert_table.json`); the files in `data/`; Tables 8, 9, 14 and 22 |
| `check_tables.py`, `classical_ip.py` | exact integer checks of N, u, E(k), B(k), N*(k) by brute force; the classical consistency conditions (Section 7) |
| `minor_degree3.py` | exact 10 x 10 Jacobian minor of Proposition 3.4 (Appendix D) |
| `tamper_test.py` | five corruptions of a certificate (centre, enclosure, margin, configuration, weight sign); the checker must reject each and accept the original |
| `error_constants_certified.py` | rigorous enclosures of L(Q) and of the two constants of the explicit bound (Table 13), in 60-digit outward-rounded interval arithmetic over the certified enclosures; writes `results/tab_optimal_rows.tex` |

Data files: `data/orbits_degreeXX.csv` (type, a, b, node weight, total orbit weight; 50 digits), `data/nodes_degreeXX.csv` (all nodes and weights; 50 digits), `data/enclosures_degreeXX.csv` (the certified outward-rounded enclosures, 130 digits, copied from the certificates).

## exact/ (Section 9, Tables 11 and 12, Theorem 9.1, Propositions 9.2 to 9.4, Theorem 9.5)

The scripts are in `exact/`; all inputs and outputs are in `exact/results/`. Run the scripts from inside `exact/results`, e.g. `cd exact/results; python3 ../param_check_hom.py 5 0,1,2,2 sys_k5_0122.ms.par`.

| Script | Purpose | Level |
|---|---|---|
| `mksys.py`, `enumcfg.py` | exact moment system of a configuration; feasible configurations (orbit conditions of Theorem 6.4) | exact |
| `runall.py`, `analyze.py`, `parsereal.py` | msolve runs: inconsistency (`[-1]`), rational parametrization (`.ms.par`), real solutions (`.ms.out`, `.ms.real`) | M |
| `singcheck.py` | Singular `std` over Q: dimension and vdim, or the basis {1} | D |
| `detstd.py`, `modstd.py` | Singular `slimgb` over Q and `modStd`; see `results/attempts_not_completed.txt` | D, M2 |
| `param_check_hom.py` | exact checks of a parametrization x_i = -p_i(t)/(c_i f'(t)) with FLINT: f squarefree; the separating linear form is recovered, s*l(x(t)) - t = 0 in Q[t]/(f) with s = 1 or -1 (msolve's sign convention), checked after multiplication by f'(t), so that distinct roots give distinct solutions; for every equation e of degree d, f'(t)^d e(x(t)) = 0 in Q[t]/(f); number of degenerate solutions = deg gcd(f, f'^d e(x(t))) for each degeneracy expression e; writes `*.check_hom.json` | P |
| `classify_certified.py` | isolates all roots of f with Arb, encloses every unknown, decides real nodes, signs of the weights, position of the nodes; writes `*.certified_real.json` | P |
| `degen_balls.py` | second, independent proof of nondegeneracy: every degeneracy expression excludes 0 on the ball of every complex root; writes `*.degen_balls.json` | P |
| `check_counts.py` | recomputes the formula counts of Table 11 from the certified classifications, dividing by n1!n2!n3! | P |
| `nullcert_gen.py` | Singular over Q: reduced Groebner basis G of I (degrevlex) and cofactor matrix T with G = I T (`lift`); for an inconsistent system, G = {1} and T is a Nullstellensatz certificate; writes `nullcert/cert_kK_CCCC.txt` | D |
| `nullcert_verify.py` | independent checker (FLINT, no Singular): rebuilds the input polynomials from the configuration and compares them with the stored ones (`same_system`), checks G = I T by expansion (`cofactors_ok`), and, for G different from {1}, that every input reduces to 0 modulo G and that every S-polynomial of G reduces to 0 (Buchberger's criterion); computes vdim. Usage: `python3 ../nullcert_verify.py k n0,n1,n2,n3 certificate [expected vdim, or inconsistent]`; ends with the required conditions and the verdict | D |
| `tamper_nullcert.py` | negative control: the checker must reject an altered cofactor coefficient, an altered stored equation and a certificate presented for another configuration, and accept the original | D |
| `certificate_stats.py` | sizes, degrees, coefficient digits and checking times of the Nullstellensatz certificates (`certificate_stats.csv`; Table A2 of the paper) | |
| `verdict.py` | common ending of every checker: prints the required conditions and the verdict, sets the exit status | |
| `gb_check.py` | independent check of a stored reduced Groebner basis: inputs reduce to 0, Buchberger's criterion, vdim; used for (1,2,2,1) | D |
| `chaincert_gen.py` | two-stage cofactor certificate of (1,2,2,1) with Singular over Q (about 13 s): the reduced basis GJ of the six equations without axis unknowns as combinations of these equations, then the reduced basis G of I_c as combinations of GJ and the six other equations; writes `nullcert/chain_k5_1221.txt` (62 MB). The direct cofactor matrix needs more than 8 GB of memory | D |
| `chaincert_verify.py` | independent checker (FLINT, no Singular) of the two-stage certificate: both sets of identities by expansion, and equality of G with `m2cmp/sg_k5_1221.txt`; with `gb_check.py` this proves I_c = <G> and vdim 8. Required conditions, as printed: `GJ_in_J` (stage 1: every generator of the intermediate basis G_J is a combination, with the stored cofactors, of the subset J of the moment equations rebuilt from the configuration), `G_in_ideal_of_GJ_and_R` (stage 2: every element of G is a combination of G_J and the remaining equations R), `G_equals_reference_basis`, and `G_in_I` | D |
| `m2_crosscheck.py`, `m2_only.py` | second deterministic engine: Macaulay2 computes the reduced Groebner basis over QQ, which is compared exactly (FLINT, monic normalization) with Singular's; the reduced basis is unique, so the two must coincide | D |
| `galois_data.py` | data of Theorem 9.5 and Appendix B: characteristic polynomial = chi^4, irreducibility, discriminant and its factorization, chi mod 17, Arb roots of chi, and matching of each certified box with a root and a parametrized solution | exact |
| `summary.py`, `gen_tab_exact.py`, `gen_tab_nonpi.py` | Tables 11 and 12 (verification levels in `results/verification.json`) | |
| `minpolys.py` | minimal polynomials of all unknowns (characteristic polynomials of multiplication maps in Q[t]/(f)) | exact |
| `certify_028.py`, `certify.py`, `fs_system.py` | Krawczyk certificates of the three PI formulas (0,1,2,2) of degree 11 and the check that each certified box contains a parametrized solution (Theorem 9.5) | rigorous |
| `galois_degree11.py` | irreducibility of the septic, factorization of its discriminant, factorization modulo 17 | exact |
| `exact_degree09.py`, `exactgen.py`, `exact11_25.py` | radical expressions of Propositions 9.3 and 9.4 and their exact substitution into the moment equations | exact |

File names in `exact/results/`: `sys_kK_CCCC.*` and `run_kK_CCCC.*` refer to degree 2K+1 and configuration CCCC = n0n1n2n3; `nullcert/cert_kK_CCCC.txt` Nullstellensatz certificates of the 13 inconsistent systems marked D (the cofactor certificates of four consistent systems, 28 MB to about 650 MB each, are regenerated by `./verify_all.sh --full`); `nullcert/chain_k5_1221.txt` the two-stage certificate of the consistent system (1,2,2,1); `m2cmp/` reduced bases from Singular (`sg_*`) and Macaulay2 (`m2_*`); `.ms` msolve input; `.ms.out` msolve output (`[-1]` = inconsistent); `.ms.par` rational parametrization; `gb_kK_CCCC.txt` Gröbner bases; `ms_*.sing`, `det_*.sing` Singular inputs; `*.log` logs.

## Row-by-row map of Table 11

Paths relative to `exact/results/`. Checkers are run from that directory as `python3 ../<script> k cfg <file>`; `verify_all.sh` runs every check marked with an asterisk, and `--full` adds those marked with two.

| m | N | configuration | status | input | output | certificate | checks | rigorous or conditional |
|---|---|---|---|---|---|---|---|---|
| 9 | 17 | (1,1,1,1) | D | `run_k4_1111.ms` | `run_k4_1111.ms.out` | `nullcert/cert_k4_1111.txt` | `nullcert_verify.py`*, `m2_crosscheck.py`** | rigorous |
| 9 | 20 | (0,1,2,1) | D+P | `sys_k4_0121.ms` | `sys_k4_0121.ms.par` | regenerated by `nullcert_gen.py`** | `nullcert_verify.py`**, `m2_crosscheck.py`**, `param_check_hom.py`*, `classify_certified.py`*, `degen_balls.py`* | rigorous |
| 9 | 20 | (0,2,1,1) | D+P | `sys_k4_0211.ms` | `sys_k4_0211.ms.par` | regenerated by `nullcert_gen.py`** | `nullcert_verify.py`**, `m2_crosscheck.py`**, `param_check_hom.py`*, `classify_certified.py`*, `degen_balls.py`* | rigorous |
| 11 | 24 | (0,0,2,2) | D | `run_k5_0022.ms` | `run_k5_0022.ms.out` | `nullcert/cert_k5_0022.txt` | `nullcert_verify.py`*, `m2_crosscheck.py`** | rigorous |
| 11 | 24 | (0,1,1,2) | D | `run_k5_0112.ms` | `run_k5_0112.ms.out` | `nullcert/cert_k5_0112.txt` | `nullcert_verify.py`*, `m2_crosscheck.py`** | rigorous |
| 11 | 24 | (0,2,0,2) | D | `run_k5_0202.ms` | `run_k5_0202.ms.out` | `nullcert/cert_k5_0202.txt` | `nullcert_verify.py`*, `m2_crosscheck.py`** | rigorous |
| 11 | 24 | (0,1,3,1) | D | `run_k5_0131.ms` | `run_k5_0131.ms.out` | `nullcert/cert_k5_0131.txt` | `nullcert_verify.py`*, `m2_crosscheck.py`** | rigorous |
| 11 | 24 | (0,2,2,1) | D | `run_k5_0221.ms` | `run_k5_0221.ms.out` | `nullcert/cert_k5_0221.txt` | `nullcert_verify.py`*, `m2_crosscheck.py`** | rigorous |
| 11 | 24 | (0,3,1,1) | D | `run_k5_0311.ms` | `run_k5_0311.ms.out` | `nullcert/cert_k5_0311.txt` | `nullcert_verify.py`*, `m2_crosscheck.py`** | rigorous |
| 11 | 25 | (1,0,0,3) | D | `run_k5_1003.ms` | `run_k5_1003.ms.out` | `nullcert/cert_k5_1003.txt` | `nullcert_verify.py`*, `m2_crosscheck.py`** | rigorous |
| 11 | 25 | (1,0,2,2) | D | `run_k5_1022.ms` | `run_k5_1022.ms.out` | `nullcert/cert_k5_1022.txt` | `nullcert_verify.py`*, `m2_crosscheck.py`** | rigorous |
| 11 | 25 | (1,1,1,2) | D | `run_k5_1112.ms` | `run_k5_1112.ms.out` | `nullcert/cert_k5_1112.txt` | `nullcert_verify.py`*, `m2_crosscheck.py`** | rigorous |
| 11 | 25 | (1,2,0,2) | D | `run_k5_1202.ms` | `run_k5_1202.ms.out` | `nullcert/cert_k5_1202.txt` | `nullcert_verify.py`*, `m2_crosscheck.py`** | rigorous |
| 11 | 25 | (1,1,3,1) | D | `run_k5_1131.ms` | `run_k5_1131.ms.out` | `nullcert/cert_k5_1131.txt` | `nullcert_verify.py`*, `m2_crosscheck.py`** | rigorous |
| 11 | 25 | (1,2,2,1) | D+P | `sys_k5_1221.ms` | `sys_k5_1221.ms.par` | `nullcert/chain_k5_1221.txt` | `chaincert_verify.py`*, `gb_check.py`*, `m2_crosscheck.py`**, `param_check_hom.py`*, `classify_certified.py`*, `degen_balls.py`* | rigorous |
| 11 | 25 | (1,3,1,1) | D | `run_k5_1311.ms` | `run_k5_1311.ms.out` | `nullcert/cert_k5_1311.txt` | `nullcert_verify.py`*, `m2_crosscheck.py`** | rigorous |
| 11 | 28 | (0,0,1,3) | M | `sys_k5_0013.ms` | `sys_k5_0013.ms.par` | — | — | conditional (msolve only) |
| 11 | 28 | (0,1,0,3) | M | `sys_k5_0103.ms` | `sys_k5_0103.ms.par` | — | — | conditional (msolve only) |
| 11 | 28 | (0,0,3,2) | D+P | `sys_k5_0032.ms` | `sys_k5_0032.ms.par` | regenerated by `nullcert_gen.py`** | `nullcert_verify.py`**, `m2_crosscheck.py`**, `param_check_hom.py`*, `classify_certified.py`*, `degen_balls.py`* | rigorous |
| 11 | 28 | (0,1,2,2) | M+P | `sys_k5_0122.ms` | `sys_k5_0122.ms.par` | — | `param_check_hom.py`*, `classify_certified.py`*, `degen_balls.py`* | existence of the listed solutions rigorous; completeness conditional |
| 11 | 28 | (0,2,1,2) | M2+P | `sys_k5_0212.ms` | `sys_k5_0212.ms.par` | — | `param_check_hom.py`*, `classify_certified.py`*, `degen_balls.py`*, `modstd.py` (log) | existence of the listed solutions rigorous; completeness conditional |
| 11 | 28 | (0,3,0,2) | D+P | `sys_k5_0302.ms` | `sys_k5_0302.ms.par` | regenerated by `nullcert_gen.py`** | `nullcert_verify.py`**, `m2_crosscheck.py`**, `param_check_hom.py`*, `classify_certified.py`*, `degen_balls.py`* | rigorous |
| 13 | 32 | (0,2,2,2) | M | `run_k6_0222.ms` | `run_k6_0222.ms.out` | — | — | conditional (msolve only) |
| 13 | 33 | (1,1,1,3) | M | `run_k6_1113.ms` | `run_k6_1113.ms.out` | — | — | conditional (msolve only) |
| 13 | 33 | (1,2,2,2) | M | `run_k6_1222.ms` | `run_k6_1222.ms.out` | — | — | conditional (msolve only) |
| 13 | 36 | (0,1,2,3) | M | `run_k6_0123.ms` | `run_k6_0123.ms.out` | — | — | conditional (msolve only) |
| 13 | 36 | (0,2,1,3) | M | `run_k6_0213.ms` | `run_k6_0213.ms.out` | — | — | conditional (msolve only) |
| 13 | 36 | (0,2,3,2) | M+P | `run_k6_0232.ms` | `run_k6_0232.ms.out`, `run_k6_0232.ms.par` | — | `param_check_hom.py`*, `classify_certified.py`*, `degen_balls.py`* | existence of the listed solutions rigorous; completeness conditional |
| 13 | 36 | (0,3,2,2) | M+P | `run_k6_0322.ms` | `run_k6_0322.ms.out`, `run_k6_0322.ms.par` | — | `param_check_hom.py`*, `classify_certified.py`*, `degen_balls.py`* | existence of the listed solutions rigorous; completeness conditional |

## computations/ (Section 10, Section 11.1, Section 11.3)

`accuracy.py`, `ratio_summary.py`, `plot_accuracy.py`, `gen_accuracy_table.py` (accuracy tests, 40 digits); `error_constants.py` (L(Q) and the constants of the explicit bound, 40 digits); `compare_published.py`, `gen_compare_table.py` (comparison with the formulas of Witherden–Vincent and Diallo–Worku; their data are not redistributed, see the script header for the repositories). Run from this directory.

`compare_methods.py`, `gen_compare_methods_tables.py` (Section 11.4: comparison of constructions on selected integrands in 80-digit arithmetic: this work, Witherden-Vincent, Diallo-Worku, the 25-node formulas of degree 11, tensor Gauss-Legendre, a Tchakaloff-compressed rule, Radon's and Mineur's formulas; writes `results/compare_methods.json` and Tables 18, 19 and 21). Usage: `python3 computations/compare_methods.py <Diallo-Worku published-results/sqr dir> <PyFR quadrules/quad dir>`.

`accuracy80.py` (Sections 8.3 and 11.3: complete repeat of the accuracy study in 80-digit arithmetic, all six integrands and all 26 formulas; Gauss-Legendre nodes and weights recomputed with 90 digits; FS formulas from the 110-digit certified centres; reference values with 90 digits, closed forms for f1, f2, f4, f6 and two independent quadratures for f3 and f5; outputs `results/accuracy_data_80.csv` and `results/accuracy_compare_40_80.csv`. Result: the smallest error, 1.79e-37 (14x14 Gauss-Legendre, f1), changes by 0.07%; every other error by less than 7e-7 relatively, the rounding of the 7-digit values of `accuracy_data.csv`).

`compare_degree13.py` (Section 11.4, Table 20: the axis-symmetric 34-node formula of degree 13 of Cools and Haegemans, Numerical Integration III (1988), Table 5, also Report TW 97, K.U.Leuven (1987), against the certified 37-node formula of this work, in 80-digit arithmetic; output in `results/compare_degree13_output.txt`). Usage: `python3 computations/compare_degree13.py`.

## exploration/ (Section 8.1, Section 11.2)

`search_common.py`, `search.py` (first pass, seed k), `search_targeted.py` (second pass, seeds 1001, 1002, ...), `unbalanced.py`, `gen_unbalanced_table.py`, `lp_estimates.py`.

`exploration/logs/` contains every search log, successful and unsuccessful. One line per configuration visited: degree index k, N, configuration, `ok` (a PI solution was found), the smallest residual reached, and the number of starts with the set of reasons for which converged solutions (residual below 1e-12) were rejected: `negw` (a nonpositive weight), `ext` (a coordinate outside (0,1)), `degen` (a coordinate below 1e-10), `other` (near collapse: two coordinates of a type-3 orbit closer than 1e-7, or two generators of the same type equal to seven decimals). `fast_*.json` store the solutions found. Unsuccessful searches are not proofs of non-existence.

## License

Code: MIT License (`LICENSE`). Data, certificates and results: Creative Commons Attribution 4.0 International (`LICENSE-data`).

## How to cite

If you use these data or scripts, please cite the article and this archive. Citation metadata are in `CITATION.cff`.
