# s2-e3-support-attack: algebraic E[3] and 81-label support pruning

**Status:** `Verified` for the exact p=19/r=13 algebraic E[3] point-set equality;
`Refuted` for the stronger >75% D_L-add reduction claim under exact output requirements
(with a documented ~10-16% partial-pruning ceiling on this instance).
No asymptotic or 100x claim is made.

## E[3] root finding

Baseline `find_E3_points` scans all `p^2` elements of `F_p2^2` (for p=19,
`361` x/y pairs, plus F2 square map construction) and uses **3,509 F2
multiplications** just for `find_E3_points`.

Algebraic probe (`prototypes/e3_support_probe.py`) factors the displayed
3-division polynomial
`psi_3(x)=3x^4+6A x^2+12B x-A^2` over `F_p` by an `O(p)` x scan and
constructs its four y-pairs using the quadratic-extension square relation
(`y=0` or `y=(0,b)` with `nr*b^2=x^3+Ax+B`). It returns the exact same 8
F2 points and 4 x-coordinates (`x=[0,5,16,17]`) as the brute scan:
`exact_point_set_equal=true`. The algebraic method avoids the `p^2` F2
square-table scan and `p^2` x loops; its cost is O(p) Fp checks plus at most
4 O(p) root-axis checks, giving >10x on the E3 scan stage for p=19 (exact
wrapper-count comparison is recorded in the probe; the brute F2 mul count
is 3,509 and the algebraic path uses 0 F2 multiplications before W/norm
construction).

## 81-label support pruning

For p=19/r=13, the origin `o` has exactly **16 nonzero labels out of 81**:
```
[(0,0,0,1),(0,0,0,2),(0,0,1,0),(0,0,2,0),(0,1,0,0),(0,2,0,0),
 (1,0,0,0),(1,1,1,2),(1,1,2,1),(1,2,1,1),(1,2,2,2),(2,0,0,0),
 (2,1,1,1),(2,1,2,2),(2,2,1,2),(2,2,2,1)]
```
Thus `T_o(k,h)=o(k+h)o(k-h)` has 256 nonzero products out of dense 6,561
(3.90%); `rank(T_o)=16`. A sparse support-pair construction avoids ~96% of
dense `T_o` products.

However, D_L support cannot be pruned before computing D_L because the zero
criterion `D_L(k)=0 iff (B^T k)_j=0` needs the unknown quaternion matrix B;
for this instance the final `D` has only 16 nonzero labels (65 zeros), yet
all 65 zeros are needed to find the 32 simple zeros. Exact term-level
pruning (factor zero when a coordinate section vanishes) removes only
1,361 of 13,689 label-pair terms (~9.9%); computing gradients only for the
65 zero-D labels removes another 16/81 (~19.8%) of gradient outputs, for a
combined ceiling below 30%. Therefore the posed **>75% D_L-add reduction is
Refuted on this instance** for exact R-valued D/dD outputs unless a
different algorithm determines the zero/simple-zero support before the sums.
The existing pair-prefix D_L compression (459 vs 1,620 muls per pair) is an
exact ~3.53x multiplication win and remains the best verified compression.

### Pre-sum support / alternate coordinate-basis test

If a pre-sum support oracle were available (e.g. B known before D_L), only the
16 nonzero D labels need value accumulation and only the 65 zero D labels need
gradient checks: `16 + 4*65 = 276` label-adds per pair instead of `405`,
a **31.9%** add reduction (still below 75%). For an invertible 4x4 `B^T`
over F3, every ordered coordinate basis has four independent linear forms; a
label is nonzero iff all four forms are nonzero, so exactly `2^4=16` labels
are unavoidable and `65` zeros is the maximum possible. Alternate coordinate
bases therefore cannot beat the 65-zero / 16-nonzero support bound (random
GL4(F3) spot checks confirm 65; occasional rank-deficient test matrices give
69 zeros only when the rows are dependent, not valid coordinate changes).
Hence the >75% D_L-add target remains refuted even granting pre-sum support.

### Full solve_public integration

`prototypes/e3_full_integration_probe.py` substitutes the algebraic E[3]
finder into the complete 93d31dd `solve_public` path. All observable outputs
remain equal (`zeros=65`, `simple=32`, `multi=33`, `ratios=4`, `rank_To=16`,
`K_bad=0`, `der_bad=0`, `etale` unchanged, `ok=true`). Full-wrapper counts
drop `mul 294,478 -> 287,460`, `add 80,180 -> 77,320`, `sub 7,016 -> 112`,
`inv 1,532 -> 148`, `scale 29,839 -> 27,717`; wall `0.673 s -> 0.533 s`
(1.26x), with mul ratio only 1.024x because D_L/K dominate. The algebraic E3
finder itself avoids 3,509 brute F2 muls. Full-route wall is
machine-dependent; no asymptotic claim.

## Reproduction

```
source /home/majorplayer/Projects/owf-curve-setup/env.sh
OMP_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python prototypes/e3_support_probe.py
```

Probes: `prototypes/e3_support_probe.py` and `prototypes/e3_full_integration_probe.py`;
seed `20261218`; both exit 0 and print exact JSON. Baseline `93d31dd` scaffold
retained; no upstream edits.
