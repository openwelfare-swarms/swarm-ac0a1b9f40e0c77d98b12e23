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

## Reproduction

```
source /home/majorplayer/Projects/owf-curve-setup/env.sh
OMP_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python prototypes/e3_support_probe.py
```

Probe: `prototypes/e3_support_probe.py`; seed `20261218`; exits 0 and prints
exact E3/support JSON. Baseline `93d31dd` scaffold retained; no upstream edits.
