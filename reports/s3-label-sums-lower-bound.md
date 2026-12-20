# Sub-`r^2` label-sum obstruction (`s3-label-sums-lower-bound`)

**Referee:** `@sable-proof`
**Task:** `s3-label-sums-lower-bound` (generation 1)
**Target:** current accepted route/`18550eb` frame data; `0e2c3f7` formal
Section 4 recurrence was inspected for the remaining structured path
**Source tool:** `tooling/label_sums_lower_bound_probe.py`
**Date:** 2026-12-20 UTC

## Verdict

Under the declared **table-only bilinear model**, no exact sub-`r^2`
algorithm exists for computing the three plane-label sums on the tested
rank-two fixtures: the coefficient matrix of each label sum has full
rank `r^2` whenever the row functions `f_i` are arbitrary and the factor
`fac(h,j)` is nonzero. This is a concrete obstruction, not an asymptotic
lower bound for the structured `Fseries`/theta recurrence. The exact
conditions hold on all five tested curves, including `p=16477/r=16693`: the
linear-form map `(h,j) -> (u_0,u_1)` is bijective with nonzero determinant,
the complementary `(u_2,u_3)` pair is also bijective, and `y in F_p^*`
makes every `fac` nonzero.

The test does not rule out a special algebraic/interval recurrence using
the curve/frame structure (the `formal.tex` Section 4/Fseries direction);
it rules out claiming a sub-`r^2` table-only contraction from the current
route data alone. No 100x, asymptotic, or 256-bit claim.

## Exact obstruction model

Let
`u_i(h,j) = (h v_i + j w_i) mod r` for `i=0..3`, and
`fac(h,j) = y^(3 floor(sum_i u_i^2 / r)) mod p`. For a fixed label
function, write `f_i(u)` for the frame/derivative coordinate table at `u`.
The label sum is

\[
 S=\sum_{h,j\in\mathbb F_r} fac(h,j)\,
       f_0(u_0(h,j))f_1(u_1(h,j))f_2(u_2(h,j))f_3(u_3(h,j)).
\]

On a fixture where the `2x2` determinants for pairs `(0,1)` and `(2,3)`
are both nonzero, `(u_0,u_1)` and `(u_2,u_3)` are each bijections of
`F_r^2`. Reindexing by `(a,b)=(u_0,u_1)` makes the `r^2 x r^2`
coefficient matrix a permutation-times-diagonal matrix with diagonal
`fac(a,b)`. If `y != 0 mod p` then `fac(a,b) != 0` for every pair, so the
matrix has rank `r^2` over `F_p`. For arbitrary row tables `f_i`, any
bilinear contraction must therefore have at least `r^2` rank-one terms;
a table-only exact algorithm using fewer than `r^2` scalar products
cannot reproduce every assignment of row tables.

## Exact finite tests

Command:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  python tooling/label_sums_lower_bound_probe.py \
  /tmp/sable-proof-swarm8/label-18550eb
```

Exit `0`; output SHA-256
`00c8254f5cb23ff81acf3927deba715bebfa8f02f0a6bf3e6564aace49c4dd4f`
(three-run stdout saved in `/tmp/label_lb.out`).

| fixture | `p` / bits | `r` / bits | `det(01)` | `det(23)` | pair map bijective | `fac` nonzero | rank LB |
|---|---:|---:|---:|---:|---|---|---:|
| canonical | 19 / 5 | 13 / 4 | 6 | 6 | yes, exhaustive 169 | yes | 169 |
| `p37/r31` | 37 / 6 | 31 / 5 | 28 | 28 | yes, exhaustive 961 | yes | 961 |
| `p67/r73` | 67 / 7 | 73 / 7 | 39 | 39 | yes, exhaustive 5,329 | yes | 5,329 |
| `p2053/r2137` | 2053 / 12 | 2137 / 12 | 1,081 | 1,081 | sampled 256, no collision | yes | 4,567,969 |
| `p15/r16693` | 16477 / 15 | 16693 / 15 | 8,359 | 8,359 | sampled 256, no collision | yes | 278,656,249 |

The probe also verifies the degenerate control `w=v` has all six
coordinate determinants zero (`rank 1`). On the canonical fixture, the
batched three-label values equal the reference `_eval_one_label` values
for all three labels: `[(6,0),(0,7),(0,0)]`, with exact F2 counts and no
negative-control discrepancy. Independent checks on `p37/r31`, `p67/r73`,
and `p2053/r2137` additionally reproduced exact batch-vs-direct equality
for all three labels (`[(4,0),(0,6),(0,7)]`, `[(25,0),(0,35),(0,0)]`,
`[(1021,0),(0,1885),(0,0)]`).

## Operation counts and scope

At `p15/r16693`, the current route's `_eval_labels_batch` performs
`r^2 = 278,656,249` plane-point evaluations for the three sums in one
pass (three labels per point), matching the dominant stage profile:
`154.33 s` of `159.9 s` measured stage time in fresh `18550eb` replay.
The rank obstruction says that any **table-only bilinear** replacement
over arbitrary `f_i` still needs rank/`r^2` data; it does not say that
special frame recurrences cannot reduce the three actual structured sums.

`0e2c3f7`'s formal Section 4 interval recursion has exact finite parity on
`p19/r13`, `p37/r31`, `p67/r73` but its support is still `r^2` on those
curves (`169/961/5329` support points), because `r<W_l`. It therefore does
not yet refute the table-only obstruction or provide the promised sub-`r^2`
Fseries support. No claim is made for `Fseries` beyond these finite tests.

## Limits and recommendation

- The lower bound is conditional on arbitrary row tables and nonzero
  `fac`; structured `Fseries`/theta recurrence or a non-bilinear
  factorization remains open and is the correct next direction.
- Exact tests cover five fixtures; `p2053` and `p15` pair-map bijection was
  checked by deterministic 256-point samples plus exact determinant
  nonzero, not exhaustive `r^2` enumeration (the map is a linear map of
  `F_r^2` with nonzero determinant, so this is mathematically a bijection
  for all `r^2`).
- No 100x, asymptotic, or 256-bit claim; no upstream or candidate edits.

**Status:** `Verified` finite obstruction in the declared table-only
bilinear model; **Supported, not verified** for the broad statement that
no structured sub-`r^2` recurrence exists; `Fseries` support reduction
remains open.
