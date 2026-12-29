# s8-uniform64-scalar-route

**Status: Blocked on the uniform full-order 64-bit scalar gate by the
certified dense S133 transfer. The selector bundle, exact small-box
quotient/slack recurrence, separable norm block, quaternion-plane structure
and the universal 74-coordinate actual-frame support are Verified.**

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

## 6. Deep Optimisation pass 2: actual-frame support and 64-bit box structure

The first pass optimized only the norm/slack polynomial and missed the actual
elliptic-frame structure. The second pass found and verified two reductions
that apply to the real p67/p313/p64 frames.

### 6.1 Quaternion-plane structure

For `r = 1 mod 4`, let `u^2 = -1 mod r` from the quaternion basis. The four
public frame-index maps `(X,Y) -> (A_i,B_i)` are, up to the common factor
`1/2`, the four matrices `{1, i, j, k}` of the quaternion group `Q_8`:

```text
M0 = [[1,0],[0,1]],   M1 = [[0,1],[-1,0]],
M2 = [[-u,0],[0,u]],  M3 = [[0,u],[u,0]].
```

They are isotropic (`sum_i av_i^2 = sum_i av_i bv_i = sum_i bv_i^2 = 0`,
and similarly for `aw,bw`) and closed under left multiplication up to a
nonzero scalar (`M_j M_i = c_{ji} M_k`). On the actual 64-bit prime this was
executed and passed (`isotropic_identities = true`, `q8_orbit_closed = true`).

### 6.2 Universal 74-coordinate support of the 405 output

Because the sum is over the full plane, the `Q_8` symmetry plus reflection
forces many coordinates of the fourfold tensor to cancel.  On `p67/r73` we
checked all 72 nonzero target scalars and on `p313/r349` four target scalars:

```text
universal value support:          10 coordinates
universal derivative supports:    16 coordinates in each of the four channels
total universal support:          74 coordinates  (instead of 405)
```

At the p67 fixture target (`t=3`) four of the ten value coordinates vanish,
leaving the already observed 6 value + 64 derivative = 70 nonzero entries.
The universal 10-value support is:

```text
(0,0,0,0), the four permutations of (0,1,1,1),
(0,2,0,2), (0,2,2,0), (2,0,0,2), (2,0,2,0), (2,2,2,2).
```

Zeroing all other 331 coordinates and running the exact p67
`contract_405_to_DdD` + `recover_from_DdD` path still returns `t_hat = 3`
with `[t_hat]P = Q`.  This is a `405/74 = 5.47x` exact readout reduction
(`5.79x` at the fixture target) and is a real structural gain, though it is
not by itself a sub-rho evaluation of the 74 sums.

### 6.3 Special 64-bit fixture box structure

The 64-bit fixture is specially constructed:

```text
p = 2^63 + 999,999,995
r = 2^63 + 6,332,052,353
r(base 64) = [57,60,55,26,57,5,0,0,0,0,8]
```

Thus the base-64 digits 6 through 9 of `r` are all zero.  Writing
`[0,r) = [0,2^63) union [2^63,r)` and `delta = r - 2^63 < 64^6`, the plane
box `[0,r)^2` splits into four top-level pieces:

```text
[0,2^63)^2, [0,2^63)x[2^63,r), [2^63,r)x[0,2^63), [2^63,r)^2.
```

The partial interval `[0,delta)` has six nonzero base-64 digits, so the
exact radix-box count is `1 + 6 + 6 + 36 = 49` boxes, versus the generic
`11 * 11 = 121` two-coordinate count. The main box `[0,2^63)^2` has 20
full `[0,64)` digits and two top `[0,8)` digits; its shrinking-sign
expansion therefore has a single surviving lower endpoint, replacing the
generic `2^22 = 4,194,304` endpoint branches for a full 22-digit box.

This reduces the box/endpoint bookkeeping by `2.47x` in box count and by
`4,194,304x` in endpoint branches on the dominant top-level box.  It also
motivates the exact `B=128` 18-digit full-box schedule for `[0,2^63)^2`
(`B=128, d=18, l=6, m=127, W_seq=[256,202,173,156,145,139,135],
M0'=256, H=599,261,184, R=149,815,296` from the same schedule
rules), which we record as a candidate schedule to compare against S133 in
the next transfer pass.

The combined second-pass reductions are therefore:

| Reduction | Before | After | Factor |
|---|---:|---:|---:|
| Output coordinates | 405 | 74 (70 at fixture) | `5.47x` |
| Exact radix boxes | 121 | 49 | `2.47x` |
| Main-box endpoint branches | `2^22` | 1 | `4,194,304x` |

The main unresolved term remains the coupled shaping transfer; the scalar
`t_hat` for the fresh uniform 64-bit target is still not recovered.  No BSGS
or rho fallback is used.
