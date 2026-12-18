# s1-box-smt receipt: Section 2--4 box recursion and bound audit

Status: **Verified** for the concrete executable probes below; **Supported, not verified**
for the asymptotic reading of `formal.tex` (the draft's `O_a(1)` is unspecified and no
independent referee has replayed this receipt yet).

## Deliverables

- `src/box_residue.py`: exact univariate-DP residue-class solver for both cutoffs
  (`standard`: `floor(d(4b^2)^2/24) <= d b^4`; `tight`: `floor(d b^3/4) <= d b^4`)
  over `F_p`; l-step sign-shrinking `expand_box_sum`; exact half-lattice point
  enumerator and `|2 z_i| <= sqrt(5 m d) M_i` support checker; diagonal weights.
- `tests/test_box_residue.py`: direct production-interface probes and negative mutations.
- `scripts/audit_sec2_4.py`: reproducible receipt generator writing
  `reports/s1-box-smt-receipt.json` and `artifacts/s1-box-smt-z3.smt2`.
- `reports/s1-box-smt-receipt.json`: machine-readable versions, seed, hashes, counts,
  peak RSS and wall time.

## Checks executed

Command (single-thread, 2 GiB address-space cap):

```
source /home/majorplayer/Projects/owf-curve-setup/env.sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  prlimit --as=2147483648 -- /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  scripts/audit_sec2_4.py
```

- Residue weights: 80 cases (2 modes x d in {2,4} x b in {2,3,4,5} x five primes
  `{7,11,13,17,19}` with `p` not dividing `2b`), all exact identities pass.
- Box expansion vs brute force: 25 boxes, 2D and 4D, including `A_i=0`, `B_i=B`, and
  width-1 cases; all sums agree exactly modulo p. Full pytest suite `5 passed` in `7.41 s`.
- Half-lattice support: 309 enumerated points for 2D diagonal weights `(4,1)` with
  `M=(2,4)`, `H=256`; `|2z_i| <= sqrt(5md) M_i` holds on all points, and the tightened
  negative mutation detects the omitted bound.
- Standalone SMT-LIB files for each claim (`artifacts/s1-box-smt-w_bound.smt2`,
  `H_bound`, `Wprime_bound`, `p_threshold`, plus `p_threshold_control`) are each
  checked separately with Z3 CLI 5.5.0: counterexample queries UNSAT, control SAT.
  The non-vacuous `p_threshold.smt2` directly encodes `p <= 2+c` with
  `c=ceil(max(2B,216)^(1/3))` over the valid domain `p>=11` at B=2 (UNSAT);
  `p_threshold_control.smt2` allows the out-of-hypothesis point `p=7,B=2` and is SAT.
  Python-Z3 performs all weakened SAT controls; a real negative half-lattice
  `bound_factor_sq=10` failure is asserted (not output-only).
- Valid-p Section 4 box case added: `B=2,p=11` (hypothesis requires p>8) matches
  brute force exactly. The `p=7,B=2` cases remain finite out-of-hypothesis evidence
  only (equality holds, but p=7 does not meet the stated Section 4 domain).
- SymPy 1.14.0: verifies `d b^4 - floor standard = b^4 d/3` (up to floor) and tight
  gap positivity for b>=2, and computes `deg_D binom(2D+80,80)^2 = 160`.
- Upstream preservation: `check_formal.py` output diff against all 6 lines of
  `formal-results.txt` is empty; no pinned upstream file modified.

## Explicit a=81 baseline (concrete, not asymptotic)

From `reports/s1-box-smt-receipt.json` (all values exact integers):

- `D=1`: `b_D=81`, `b_2D=3321`, dense 2D-square unknown count `= 11,029,041`
  (24 bits), greedy top-Laurent multiply count `= 81 * 3321^2`.
- `D=2`: `b_D=3321`, `b_2D=1,929,501`, dense unknown count `= 3,722,974,109,001`
  (42 bits).
- `D=4`: `b_D=1,929,501`, `b_2D=64,276,915,527`, dense unknown count
  `= 4,131,521,869,665,093,687,729` (72 bits).
- General symbolic dense tensor exponent in D: `binom(2D+80,80)^2 ~ D^160`.
  `formal.tex` leaves the exponent `O_a(1)` unspecified; this is the honest concrete
  baseline for the dense path, not a claimed asymptotic constant.

## Operation model and limits

All claims are exact integer/finite-field Python arithmetic (`int`, no `numpy.int64`).
The receipt has `seed=20261218`, input hashes `formal.tex=ef3a31eb...`,
`formal-results.txt=0eb51e23...`, peak RSS `127,208 KiB`, wall time `9.82 s` on the stated
host. No cryptographic 256-bit or practical-cost claim is made. SageMath, Mathlib4 and
Lean are not used and are not claimed. Remaining risk: the Python `expand_indicator` is
exponential for large dimensions; the 25-box probe is a finite exact check, not a proof
of the asymptotic `2^{O(d(l+1))}` term count or the modular-form theorem in Section 3.
