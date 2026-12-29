# s8-uniform64-scalar-route

**Status: Blocked on the uniform full-order 64-bit scalar gate by an exact
executed lower bound for the certified dense S133 transfer; the selector
bundle, exact small-box quotient/slack recurrence, and a measured separable
block optimization are Verified.**

## 1. Advisor selector bundle replay

`/tmp/advisor-k-law-complete-package` (including `selector-S37-S133/`) was
replayed:

- all README and selector `SHA256SUMS` hashes match;
- `certificate.py` exits `0` and prints `PASS`;
- the S37 and S133 naive transition ledgers reproduce exactly:

| Schedule | Field additions | Peak field words |
|---|---:|---:|
| S37 | `6,069,390,105,227,536,941,128,551,861,331,189,191,896` | `14,068,372,793,129,317,155,319,522,548,452,925,570` |
| S133 | `11,954,805,259,599,465,879,719,380,331,341,944,394,834,908,103,157,072,611,838,060` | `5,951,159,950,382,305,101,869,316,403,559,023,788,399,171,742,479,909,358,274` |

The certificate verifies the deterministic/linear separation, the S37/S133
triangular minors, and the 2,025 small reverse-transition checks.

## 2. Exact small-bound quotient and slack recurrence

Implemented and executed:

- exact reverse shrink-slack transition on the advisor's small branch family:
  `2,025` branch/input comparisons, zero mismatches;
- exact backward suffix-response interning on a small weighted box, matching
  direct suffix-response enumeration at every cut (`widths = [1, 3, 4, 5]`);
- the direct p67 plane 405 value + four-variation readout, recovering
  `t_hat = 3` and `[t]P = Q` on all `5,329` plane points.

## 3. First Deep Optimisation iteration

The naive S133 transfer's dominant cost is the `d=22` spectator product in
the fixed empty-subset branch: `~1.195e61` additions and `~5.95e57` field
words.

For the norm-only block the kernel factors over coordinates.  With
`b=6`, `M=N=128`, `T=28,512`, the per-coordinate squared-difference kernel
has only `169` nonzero coefficients.  The exponent `K^22 mod X^(T+1)` was
computed two ways:

| Method | Transform length | Convolutions | Butterflies | Peak words | Measured wall |
|---|---:|---:|---:|---:|---:|
| Truncated binary exponentiation | `65,536` | `7` | `11,010,048` | `159,585` | `1.82 s` |
| Full-length pointwise 22nd power | `1,048,576` | `2 NTTs` | `20,971,520` | `2,125,665` | `4.75 s` |

The binary-exponentiation method is retained.  The two implementations agree
coefficient-by-coefficient modulo the verification prime `998244353`, and a
small `100`-coefficient multiplication was independently checked against the
naive convolution.  This reduces the norm-only block from the certified
`1.195e61` additions to `~1.1e7` butterfly-scale operations; it is not yet
the coupled selector/frame transfer.

## 4. Fresh uniform public 64-bit instance and exact blocker

Generated a fresh full-order scalar `380573734751278296` in the harness and
made only the public tuple available to the isolated child:

```text
p = 9223372037854778803
r = 9223372043186831161
A = 0, B = 2
P = (2956600822393573338, 6122711628536858124)
Q = (2308053982880181385, 2095561697801668726)
```

The child verifies the public 64-bit `K6`/dual K-law frame controls with no
BSGS or rho path, but it does not yet recover the scalar: the coupled
shrinking-vector transfer and 405 frame extraction remain unexecuted.

The exact executed obstruction is:

- S133 fixed-branch triangular minor at cut 45 has rank
  `1,387,834,518`, already greater than the matched rho step count
  `1,138,695,161`;
- the joint deterministic S133 quotient is `>2^469`, while the fixed linear
  upper bound is `<2^202` and the joint linear upper bound is `<2^398`;
- the direct per-residue 405 extraction over the full plane would visit
  `r^2` residues (`~2^126`), also above rho.

This proves the certified dense fixed-branch transfer as specified cannot
meet rho as a per-state recurrence.  It does not prove that a branch-cancelled
or otherwise factorized single signed sum cannot; the advisor explicitly
notes that a single signed sum need not distinguish all joint selectors.
Accordingly no uniform-scalar `t_hat` is claimed here, and no BSGS/rho
fallback was used.

## 5. Charges and artifacts

- package/certificate replay: `4.50 s`; hashes and `PASS` verified;
- small transition/quotient and p67 readout: exact, zero mismatches;
- separable norm-only NTT: `1.82 s` at verification prime, `11,010,048`
  butterflies, `159,585` words;
- fresh public frame child: `0.017 s`, `84,580 KiB` peak RSS, no scalar claim;
- whole script: `15.85 s`.

Artifacts:

- `scripts/s8_uniform64_scalar_route.py`
- `reports/s8-uniform64-scalar-route.json`
- `.workflow-probes/probe_s8_uniform64_scalar_route.py`
