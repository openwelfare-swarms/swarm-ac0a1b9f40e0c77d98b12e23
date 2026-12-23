# s5-small-decomp-attack

Status: **coverage Verified; exact target-row decomposition Verified; collision
and relation ranks Verified; sub-`sqrt(r)` total-work route Refuted.**

## Definition and fixture gate

The centered interval of length `B` is

```text
I_B = { -floor(B/2), ..., ceil(B/2)-1 }  (mod r).
```

The half-centered modular convention `{j-(B-1)/2}` has the same coverage and
operation counts up to translation.  The `K_{:,2}` slice is reconstructed
from the supplied `F` rows via the cubic parameter `eta`; no curve point,
secret scalar, target table lookup, or BSGS is used by the decomposition
route.

The vendored fixture `SHA256SUMS` check passed for all 12 files.  The
fixture-independent row coordinate `J(t)=(F0(t),F1(t))` is injective on all
three tables: `0/73`, `0/349`, and `0/16693` collisions.  The exact
`J`/`W` ranks are `2/6` on each fixture.

## K-law verification

The value and two-separate-variation identities

```text
K2(V(F(a)),V(F(b)))             = C_{a-b} F(a+b)
K2(dV_a,V_b)+K2(V_a,dV_b)       = 2 C_{a-b} dF(a+b)
```

were checked with zero mismatches:

| fixture | pairs checked | value mismatches | variation mismatches |
|---|---:|---:|---:|
| p67/r73 | 5,329 | 0 | 0 |
| p313/r349 | 121,801 | 0 | 0 |
| p15/r16693 | 20,789 (all `b=0` plus 4,096 deterministic pairs) | 0 | 0 |

All 73/349/16,693 target rows were then recovered exactly from the interval
rows by the balanced K-law decomposition for each `m=2,3,4`; the recovered
33-coordinate state equals the stored fixture state on all nine runs.

## Minimal centered intervals and collision ranks

For a contiguous interval of length `B`, the integer `m`-fold sumset has
`m(B-1)+1` values.  The minimal `B` for complete residue coverage is
`1 + ceil((r-1)/m)`.  All three fixtures have `r=1 mod 12`, so the minimal
sumset length is exactly `r` (no wrap multiplicity) and `B-1` strictly
fails coverage.

| fixture | r | sqrt(r) | m | minimal B | coverage at B | coverage at B-1 | ordered tuples | unordered tuples | incidence rank | ordered nullity | max multiplicity |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| p67 | 73 | 8.544 | 2 | 37 | 73 | 71 | 1,369 | 703 | 73 | 1,296 | 37 |
| p67 | 73 | 8.544 | 3 | 25 | 73 | 70 | 15,625 | 2,925 | 73 | 15,552 | 469 |
| p67 | 73 | 8.544 | 4 | 19 | 73 | 69 | 130,321 | 7,315 | 73 | 130,248 | 4,579 |
| p313 | 349 | 18.682 | 2 | 175 | 349 | 347 | 30,625 | 15,400 | 349 | 30,276 | 175 |
| p313 | 349 | 18.682 | 3 | 117 | 349 | 346 | 1,601,613 | 273,819 | 349 | 1,601,264 | 10,267 |
| p313 | 349 | 18.682 | 4 | 88 | 349 | 345 | 59,969,536 | 2,672,670 | 349 | 59,969,187 | 454,344 |
| p15 | 16,693 | 129.201 | 2 | 8,347 | 16,693 | 16,691 | 69,672,409 | 34,840,378 | 16,693 | 69,655,716 | 8,347 |
| p15 | 16,693 | 129.201 | 3 | 5,565 | 16,693 | 16,690 | 172,343,737,125 | 28,739,442,655 | 16,693 | 172,343,720,432 | 23,226,919 |
| p15 | 16,693 | 129.201 | 4 | 4,174 | 16,693 | 16,689 | 303,535,701,020,176 | 12,665,509,007,100 | 16,693 | 303,535,701,003,483 | 48,480,388,074 |

The collision matrix is the `r x B^m` ordered-tuple incidence matrix:
each column is the standard basis vector for the tuple sum modulo `r`.
Its rank is exactly the covered residue count `r`; the ordered relation
nullity is `B^m-r`.  The `p67/m=2` rank was independently checked with
FLINT (`73`).  Since `J` is injective, no collision can merge two distinct
target rows; eliminating duplicate representations cannot remove a target
row from the exact row-recovery set.

Negative controls: single-coordinate controls `F0`/`F1` have respectively
58/30, 280/144, and 13,128/6,000 collisions (p67/p313/p15), while
`J=(F0,F1)` has zero.  Mutating one `K2` coefficient is detected in both the
value and variation identities, and mutating one interval leaf is detected
when a blind target is reconstructed.

## Relation elimination and charged work

The balanced route selects `r` representatives without enumerating the
`B^m` ordered tuples.  Independent evaluation and cross-target cached
intermediate elimination were both charged.  The cache removes duplicate
intermediate rows; it cannot remove the `B` interval rows or the
`r`-dimensional incidence rank.

| fixture | m | independent K-law adds | cached K-law adds | saved adds | interval setup M+A | independent total M+A | cached total M+A |
|---|---:|---:|---:|---:|---:|---:|---:|
| p67 | 2 | 36 | 36 | 0 | 931 | 6,351 | 6,351 |
| p67 | 3 | 83 | 48 | 35 | 631 | 13,101 | 7,851 |
| p67 | 4 | 124 | 54 | 70 | 481 | 19,101 | 8,601 |
| p313 | 2 | 174 | 174 | 0 | 4,387 | 30,513 | 30,513 |
| p313 | 3 | 405 | 232 | 173 | 2,937 | 63,713 | 37,763 |
| p313 | 4 | 607 | 261 | 346 | 2,212 | 93,288 | 41,388 |
| p15 | 2 | 8,346 | 8,346 | 0 | 208,693 | 1,460,625 | 1,460,625 |
| p15 | 3 | 19,473 | 11,128 | 8,345 | 139,143 | 3,060,125 | 1,808,375 |
| p15 | 4 | 29,209 | 12,519 | 16,690 | 104,368 | 4,485,750 | 1,982,250 |

Interval setup includes the feature formation and batch inversion of `C`
pivots; the public K2 setup is charged separately and included in each
total.  `B` interval rows are read and stored
(`18 B` field words).  Cached peak storage is `317,167` field words at p15.
The decomposition is explicit in the K-law/interval rows and has no hidden
`r^2` scan or BSGS.

## Blind targets, 33-state, and 405 labels

Eight blind targets per fixture were chosen from public index fractions
`1/3, 2/5, 1/2, 3/5, 2/3, 3/4, 4/5, 7/8`; all lie outside `I_B` for every
`m=2,3,4`.  Every target had an explicit balanced m-tuple in `I_B` with
exact sum and exact recovered `F,dF` row.  Each individual blind target
costs 150/300/450 charged M+A for `m=2,3,4`, respectively.

The recovered-row 33-state matched the stored state in all nine runs.  The
exact 405 output hashes matched the accepted hashes:

```text
p67   d81f771e93d1688731fd96c154f89d3bb1450ea2dc12a988f10922d9fabb9869
p313  10babe2c52e02837736cfa33e6fa78d2e6685c981e50f2e6df3b1196eebf281f
p15   9d621802f4214ef6216e09340435888a65b69a40ef408b4d33f0faa9204d5a47
```

Direct 405 label rows from `label_rows_on_405` gave `(c,gcomp,g1)`:
`(25,57u,0)` on p67, `(166,6u,0)` on p313, and `(7487,11486u,0)` on p15.
The stored candidate labels are `(25,9u,0)`, `(305,6u,0)`, and
`(10527,6347u,0)` respectively; this is the already documented difference
between the direct 405 surface and the candidate 33-state decoder, not a
recovered-row mismatch.

## Verdict

1. **Coverage:** Verified.  Minimal intervals and all `B-1` failures are
   exact.
2. **Exact decomposition:** Verified.  All target rows, blind target
   decompositions, 33 state, and direct 405 labels are exact.
3. **Relation rank:** Verified.  `J` is injective, the incidence matrix has
   full rank `r`, and every ordered-tuple nullity is reported.
4. **Sub-`sqrt(r)` total work:** Refuted for the charged centered-interval
   route.  `B > sqrt(r)` for every fixture and every `m=2,3,4`; even one
   outside-interval blind target costs 150/300/450 M+A, already above
   `sqrt(r)` (`129.201` at p15) for all tested `m`.  This is a finite
   obstruction for this centered-interval route, not a lower bound for
   arbitrary nonlinear or coordinate-selected factor bases.
