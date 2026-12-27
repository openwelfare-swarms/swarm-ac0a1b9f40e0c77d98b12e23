# s5-weighted-sum-identity

## Result

**Status: Blocked at the below-`sqrt(r)` gate.** The four required sample
values were evaluated directly from the supplied frame rows for both cube-root
frames, with no Q-orbit walk and no `2r` grade-bin allocation:

| Fixture | primary root | other root | direct/CSV mismatches | prior slot/primary mismatches |
|---|---|---:|---:|---:|
| p67/r73 | omega=8 | omega=64 | 0 | 0 |
| p313/r349 | omega=122 | omega=226 | 0 | 0 |
| p15/r16693 | omega=5153 | omega=11539 | 0 | 0 |

The direct/CSV column compares both roots at `D=1,2,4,8` (`0` mismatches in
`2*4*33` coordinates per fixture).  The CSV check streams the retained grade
rows and accumulates the four samples without allocating the dense `2r` array.
The prior column compares the primary values with the retained `bb58142`
receipt.

## Exact no-Q direct baseline

The runtime loop uses the supplied `F,dF` rows and the exact grade-object block
formula.  It reads no Q-orbit state and creates no `2r` coefficient table.
Both roots use the same sample phase \(T_D^{q(x)}\) and the block values for
`rho` and `rho^2`.

Charged setup includes K recovery, rotation/coefficient checks, sample-power
setup, all block products, every phase power, all coordinate multiply-
accumulates, and the origin corrections:

| Fixture | direct field ops | with K+seed frame recovery | sqrt(r) | below sqrt? |
|---|---:|---:|---:|---|
| p67 | 59,330 | 208,938 | 8.544 | no |
| p313 | 242,944 | 1,371,457 | 18.682 | no |
| p15 | 11,538,118 | 140,927,929 | 129.201 | no |

The runtime memory is the supplied frame table `6r`, output `2*4*33=264`
words, and 132 scratch words; grade-bin allocation and dense output are zero.
The direct baseline is `O(r log r)` because the four sample phases are powered
for every `x`, so this is an exact charged baseline, not a sub-square-root
identity.

## Geometric/Gauss-reciprocity obstruction

The base-field quadratic-Gauss/reciprocal class requires an order-`r` phase
`zeta in F_p^*` and the equianharmonic four-form family.  On all three actual
fixtures the premise fails:

| Fixture | p<r | r divides p-1 | gcd(r,p-1) | ord_r(p) | log2(p^ord) | cross-ratio intersection |
|---|---:|---:|---:|---:|---:|---|
| p67 | yes | no | 1 | 36 | 218.38 | empty |
| p313 | yes | no | 1 | 29 | 240.41 | empty |
| p15 | yes | no | 1 | 5,564 | 77,941.44 | empty |

For every fixture `p-1` is coprime to `r`, so `F_p^*` has no primitive
`r`-th root.  The actual normalized `L` cross-ratio orbit is disjoint from
the equianharmonic witness orbit, `K` has 48 nonzeros rather than the
witness's four, and the initial frame span has rank 3.  The witness phase
must therefore pass to `F_{p^{ord_r(p)}}`; the displayed extension degrees
make the base-field Gauss/reciprocity identity unavailable without a new
extension-field construction.  The exact obstruction is recorded per fixture
in the JSON receipt.

## Uniform reciprocal-identity obstruction

A second direct algebraic/reciprocal class asks for one rational identity
\[
  P_c(T)=\frac{N(T)}{D(T)},\qquad D(0)=1,
\]
that works at all eight points (`D=1,2,4,8` for both omega roots) uniformly
for a coordinate.  The exact system has 8 rows per coordinate:
\[
 \sum_{i=0}^{a} n_iT^i
 -\sum_{j=1}^{b} d_j\,P_c(T)T^j=P_c(T).
\]

For every fixture the low-degree classes fail:

| degree `(num,den)` | columns | inconsistent coordinates | first failing coordinate | witness rank / augmented rank | first minor |
|---|---:|---:|---:|---:|---:|
| (1,1) | 3 | 33 | 0 | 3 / 4 | 14 / 118 / 3,782 |
| (2,2) | 5 | 2 | 1 | 5 / 6 | 3 / 71 / 2,689 |
| (3,3) | 7 | 2 | 1 | 7 / 8 | 18 / 204 / 10,626 |

The minor column lists p67 / p313 / p15.  For the first uniform
nonlinear-reciprocal failure `(2,2)` at coordinate 1, the exact witness has
six nonzero left-null multipliers and one nonzero RHS coordinate; the
complete certificate hash is stored in JSON.  Thus no uniform degree-2 or
degree-3 rational/reciprocal identity replaces the direct sample evaluation
on these actual frames.

## Limits

- The Gauss/reciprocity obstruction is for the stated base-field equianharmonic
  class; an extension-field construction is not ruled out, only left with
  the displayed orders.
- The reciprocal obstruction is for uniform rational identities over both
  omega roots at the four required sample points; arbitrary non-uniform
  root-specific or higher-degree identities are not ruled out.
- The direct all-index evaluation remains an `O(r log r)` exact baseline and
  uses the supplied frame table; the K+seed recovery addendum is charged
  separately.

## Verification record

The focused weighted-sum probe passes in 4.7 seconds with all JSON checks
true.  Both omega roots match the streamed retained grade rows, the primary
root matches the prior `bb58142` sample receipt, and the runtime flags
`q_orbit_walk=false`, `grade_bins_allocated=false`, `dense_2r_output=0`.
The advisor session returns no technical verdict under its cryptanalytic
framing, so no advisor approval is claimed.

## Artifacts

- `scripts/s5_weighted_sum_identity.py`
- `reports/s5-weighted-sum-identity.json`

Reproduce:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python3 -B scripts/s5_weighted_sum_identity.py --assert-zero \
  --json-out reports/s5-weighted-sum-identity.json
```
