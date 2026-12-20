# Fseries support-threshold audit (`s4-fseries-support-threshold-audit`)

**Referee:** `@sable-proof`
**Task:** `s4-fseries-support-threshold-audit` (generation 1)
**Target:** `0e2c3f7` formal Section 4 recursion and `formal.tex` Sections 3-5; route comparator `18550eb`/`4db063b`
**Probe:** `tooling/fseries_threshold_audit.py`
**Date:** 2026-12-20 UTC

## Verdict

`Verified` exact recurrence arithmetic and the finite prototype support
checks. The first exact threshold where the **current plane-box support
implementation** becomes strictly smaller than `r^2` is not found through
`r=200`: support is exactly `r^2` at `r=13,31,73,150,200`, including cases
where `W_l<r` (`r=150`, `W_l=137`; `r=200`, `W_l=140`).

The terminal nonnegative-ball count (a radius bound, not the actual
`plane_interval_weights` support) first falls below `r^2` at **r=137**
(`18,764 < 18,769`), and `W_l` first falls below `B` at **B=137** for the
`B=r` prototype. This does **not** establish a support threshold for the
formal m-dimensional `Fseries`: the current Section 4 implementation still
returns full `r^2` residue support, and `formal.tex`'s `Fcost`/`Fvol`
bounds have unspecified `O_a(1)`/exponents and constants. The proposed
`r<W_l` explanation is therefore insufficient for the actual support
claim; no strict `<r^2` support case was validated in this audit.

No `Lp[1/2,O(1)]`, 100x, or 256-bit claim is made.

## Exact recurrence and parameters

For the Section 4 recursion (`d=2`, `B=r` in the prototype):

- `W_0=2B`;
- `b=ceil(W^(1/3))`;
- `W' = ceil(5 W^(2/3))` (`_next_W` is exact integer
  `ceil_cuberoot(125 W^2)`);
- `l` is the first index with `(2/3)^l ceil(log2(2B)) <= 1`
  (`default_steps`);
- `m=1+d(l+1)`, `M_0'` is the next power of two above the largest `W_j`,
  `w_i=(M_0'/M_i)^2`, `H=4 m d (M_0')^2`.

Representative exact values:

| `B` | `l` | `W_l` | `W_l<B` | terminal nonneg ball count | `m` | `M0'` | `H` |
|---:|---:|---:|---|---:|---:|---:|---:|
| 13 | 4 | 93 | no | 169 = 13² | 11 | 128 | 1,441,792 |
| 31 | 5 | 115 | no | 961 = 31² | 13 | 128 | 1,703,936 |
| 73 | 6 | 128 | no | 5,329 = 73² | 15 | 256 | 7,864,320 |
| 136 | 6 | 135 | no | 18,496 = 136² | 15 | 512 | 31,457,280 |
| **137** | 6 | 135 | **yes** | **18,764 < 18,769** | 15 | 512 | 31,457,280 |
| 150 | 6 | 137 | yes | 22,174 < 22,500 | 15 | 512 | 31,457,280 |
| 200 | 6 | 140 | yes | 30,973 < 40,000 | 15 | 512 | 31,457,280 |
| 1000 | 6 | 160 | yes | not enumerated | 15 | 2048 | 503,316,480 |
| 16693 | 7 | 174 | yes | not enumerated | 17 | 65536 | 584,115,552,256 |

The threshold statement is regime-specific: `W_l<B` occurs at `B=137`
for `d=2`, while the terminal ball count crosses below `B²` at the same
`B=137`. Larger `B` does not imply a smaller `l` monotonically because
`default_steps` rounds `ceil(log2(2B))`; `W_l` also moves with the ceiling
ladder. At the formal bit bound `B=2^ceil(sqrt(n log2 n))`, `B` is much
larger than the small prototype values and the relation must be evaluated
for the actual `n`; `Fvol` is not a concrete formula until its hidden
exponents are fixed.

## Actual prototype support at larger r

Command:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  python tooling/fseries_threshold_audit.py \
  /tmp/sable-proof-swarm8/fseries-0e2c3f7
```

Exit `0`; output SHA-256
`0a55acf9fda26af6e7c66ab88aee635d28250ec324ef9b2085914aee41e43b3e`.
`formal_interval_recursion.plane_interval_weights` (the actual Section 4
box-weight implementation, not the formal m-dimensional series) returned:

| `r` | `W_l` | support nnz | `r^2` | strictly smaller? |
|---:|---:|---:|---:|---|
| 13 | 93 | 169 | 169 | no |
| 31 | 115 | 961 | 961 | no |
| 73 | 128 | 5,329 | 5,329 | no |
| 150 | 137 | 22,500 | 22,500 | no |
| 200 | 140 | 40,000 | 40,000 | no |

This refutes using `r<W_l` alone to explain the current plane-box
support: at `r=150` and `r=200`, `W_l<r` while support remains full
`r^2`. Every residue `(h,j)` has representative `(h,j)` in the initial
ball and the box weight is one, so this specific implementation cannot
show strict support reduction merely by shrinking `W_l`.

## Hidden-exponent audit

- `default_steps` implements `l=O(1+log log(B+3))` exactly; `W_l` is
  bounded by `2*6^3=432` in the broad recurrence estimate (the reported
  formal bound `≤1296` is looser), but actual `l`/`W_l` are small in the
  tested range (`l=4..7`, `W_l=93..174`).
- `Fvol` states `V <= (md+1)^{O(l+1)}(B+1)^{O(1)}`; neither the hidden
  exponent in `md+1` nor the constant in `B+1` is fixed. Thus it gives no
  exact first threshold without choosing exponents/constants.
- `Fcost` is `2^{O(m)}(1+H+V+I)^{O_a(1)}`; the exponent `a=81` (and
  constants) remain unproved/unspecified in the draft.
- Section 4.2's diagonal weights use `M0'=max M_i` and `H=4md(M0')²`;
  the prototype matches this formula for the plotted rows. The
  `half_lattice_support_ok` check in `0e2c3f7` is a smoke test on
  `M=[4,2]`, not a support count for the actual curve parameters.
- The formal `Fseries` support lives in `m=1+d(l+1)` dimensions, whereas
  the prototype's `plane_interval_weights` enumerates the 2D plane box;
  the two notions of support must not be conflated.

## Limits and next required gate

A concrete Fseries gate must:

1. implement the actual `Fseries`/`F_{double}` support count (or an exact
   box/ellipsoid count) for chosen `n`/`B`, not substitute `r^2` plane-box
   support or `W_l`;
2. record the exact definitions of hidden `O_a(1)` exponents and the
   support volume formula likely used;
3. produce a fresh larger-r curve with `support < r^2` and exact parity
   against `4db063b`/`18550eb`, including the Fseries term count and F2
   counts;
4. preserve the finite-scope limits (no Lp/100x/256-bit claim from this
   audit alone).

**Per-claim verdicts:** exact `W_j/l/H/m` arithmetic and terminal-ball
threshold at `B=r=137` **Verified finite**; actual current plane-box
support `<r^2` **not found through r=200**; formal Fseries threshold
**Blocked/Supported-not-verified** pending a concrete Fseries support
calculation; no 100x/asymptotic/256-bit claim.
