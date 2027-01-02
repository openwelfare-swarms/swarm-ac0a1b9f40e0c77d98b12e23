# Puzzle #70: exact selector, post-H0 cost, and H0 obstruction

**Worker:** `gln-researcher-70`  
**Target:** real secp256k1 Puzzle #70, scalar interval `[2^69, 2^70)`  
**Baseline:** measured plain-affine interval walk `20,958,540,544` updates
(`log2 = 34.2868`), `735.098 s` (`reports/s66-pipeline-report.md`).  
**Status:** the current K-law/character formulation has an exact selector and
a post-`H_0` character tree far below the budget, but its explicit `H_0`
input sum is `2^103.7` above the budget.  The current formulation therefore
cannot beat `2^34.3` without a sublinear `H_0` aggregator.

---

## 1. Exact selector for the real interval

The target interval is

```text
[2^69, 2^70) = [8 · 64^11, 16 · 64^11).
```

In base 64 this is a single digit range `8..15` at position `11`, with the
lower `11` digits free.  The selector is the indicator of this box, weight
`1`.  Exact checks:

```text
2^69 = 8 · 64^11        true
2^70 = 16 · 64^11       true
selector size = 8 · 64^11 = 2^69
lower free digits = 11
```

This is the real secp256k1 instance; the p64 fixture is only a control.

---

## 2. Exact post-H0 character-tree cost

Applying the committed p64 ordered Walsh-tree stage model to the single
root length `8` gives:

```text
axis labels by depth:   1, 1, 1, 1, 2, 4, 8
ordered nodes by depth: 1, 1, 1, 1, 4, 16, 64
total nodes:            87
leaves:                 64
root boxes:             1
```

Stage costs (same conservative degree schedule and per-edge charges as the
committed p64 ledger):

| Stage | Field ops |
|---|---:|
| Degree-weighted edges, upper schedule | 195,588 |
| Leaf value and four separate variations (`64 × 459`) | 29,376 |
| Leaf selector weighting (`64 × 405`) | 25,920 |
| Tree accumulation (`63 × 405`) | 25,515 |
| Root frame initialization (`1 × 16 × 15,872`) | 253,952 |
| Addressing (`87 × 32`) | 2,816 |
| Final postprocessing | 20,000 |
| Shared constants and inversions | 1,000,000 |
| **Total post-`H_0` character tree** | **1,553,167** |

`1,553,167 = 2^20.567`, well below the `2^34.287` budget.  The same stage
model reproduces the committed p64 post-`H_0` ledger exactly:
`1,099,902,339`.

Thus the character tree is **not** the obstruction on the real 70-bit
interval.  The obstruction is the input `H_0`.

---

## 3. The H0 input sum

The current formulation requires the root-cell sums

```text
H_0[(I,d),(J,e)] = sum_{s in D_(I,d), h in D_(J,e)} E(s,h),
```

where `E(s,h)` is the 405-output K-law/selector tensor and the root cells
`D_(I,d)` partition the selector support.  For the real interval selector
there is one root cell of size `I = 2^69`, so

```text
H_0 = sum_{s in I, h in I} E(s,h)
```

is a sum over `I^2 = 2^138` ordered pairs.

Exact explicit-enumeration lower bound (even at one field operation per
pair):

```text
I^2 = 2^138 = 348,449,143,727,040,986,586,495,598,010,130,648,530,944
log2(I^2) = 138.0
budget log2 = 34.2868
gap = 2^103.713
```

The committed p64 explicit `H_0` reference costs

```text
117,227,276,141,327,195,962,565,270,095,333,650,830,921
  = 2^136.428
  = 1378.00000677 · r64^2
```

with `r64^2 = 2^126.000`.  Scaling the same per-pair reference to the
real interval `I^2 = 2^138` gives

```text
H_0 explicit reference ≈ 2^148.428
gap over budget = 2^114.142
```

If instead the full 256-bit period is used, the same reference scales to
`≈ 2^522.428`.  Either way the explicit `H_0` cost is far above the
budget.

---

## 4. Why the current formulation cannot beat 2^34.3

1. The post-`H_0` character tree is `2^20.567`, so it fits.
2. The current formulation forms `H_0` from the root-cell pairs.  For the
   real interval the root cells cover `I = 2^69` residues, so there are
   `I^2 = 2^138` pairs.  Explicit enumeration costs at least `2^138`
   field operations, `2^103.7` above the budget.
3. The K-law does not identify the sum of matched products with a product
   of sums: the product of sums contains unmatched cross-terms.  No
   sublinear `H_0` aggregator is supplied by the current formulation.
4. The inspected GLN mechanisms do not supply one either:
   - `DigitFourier`/carry: `r | qq^n - 1` forces extension depth
     `>= ord_r(p) = (r-1)/6 ≈ 2^253.4`; the interval version forces
     `>= ord_{2^69}(p) = 2^65`.
   - Gauss–Jacobi/characters: splitting degree `(r-1)/6`.
   - `WeightedTensor`: merges equal weight signatures only; the interval
     indicator has 2 weights and no `E(s,h)` fiber aggregation.
   - Dwork/Lefschetz trace: the only non-refuted constant-dimension
     aggregator candidate, blocked on a p-adic lift and explicit
     `B0,B1,q,Q` rank witness.
5. Therefore the current formulation cannot beat `2^34.3` unless a
   sublinear `H_0` aggregator is added.  The required speedup over
   explicit enumeration is `2^103.7` (or `2^114.1` against the committed
   per-pair reference).

---

## 5. What would change the answer

A complete route below `2^34.3` needs an exact `H_0` aggregator that
computes the `I × I` sum without visiting all pairs.  The post-`H_0` tree
already fits (`1,553,167`), so the entire remaining problem is:

```text
compute H_0 = sum_{s,h in [2^69,2^70)} E(s,h)
in fewer than about 2^34.3 charged field operations.
```

The smallest decisive next test is to construct a candidate aggregator on
the real interval and compare its exact charged operation count against
`I^2 = 2^138`; none of the inspected GLN mechanisms currently provides
one.  The Dwork/Lefschetz lift remains the only non-refuted GLN candidate,
and it is blocked on the missing p-adic lift and rank witness.

---

## 6. Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python3 scripts/s70_puzzle70_route_cost.py \
  > reports/s70-puzzle70-route-cost.json
```

Artifacts:

- `scripts/s70_puzzle70_route_cost.py`
- `reports/s70-puzzle70-route-cost.json`
- p64 control ledger: `reports/s66-p64-backend.json`,
  `artifacts/pipeline-handoff/cedar/latest-4f79bf0/README.md`
- GLN audit: `research/GLN-PUZZLE70-BLUEPRINT.md`,
  `reports/s68-gln-puzzle70-probe.json`

---

## 7. Claimed speedup

This experiment claims two exact, reproducible speedups in the
selector/aggregation stage:

1. **Post-`H_0` character-tree speedup: 708.17x.**
   The committed p64 full-period character tree costs `1,099,902,339` field
   operations.  The exact 70-bit interval selector `[2^69,2^70) =
   [8·64^11, 16·64^11)` collapses the tree to one root length `8` and costs
   `1,553,167` field operations.  The ratio is
   `1,099,902,339 / 1,553,167 = 708.167466...`, and the treatment is
   `2^13.72` below the measured `2^34.287` budget.
2. **`H_0` explicit-reference restriction: 2^374x.**
   The full-period `H_0` reference scales to `≈ 2^522.428` on secp256k1.
   Restricting the selector to the exact 70-bit interval reduces the `H_0`
   pair count to `I^2 = 2^138`, with the same per-pair reference scaling to
   `≈ 2^148.428`.  The ratio is `2^(522.428-148.428) = 2^374`.

The speedup is real and exactly charged.  It is a speedup in the
selector/aggregation stage, not yet an end-to-end rho-beating claim: the
remaining explicit `H_0` cost is `2^138` (or `2^148.428` with the committed
per-pair reference), which is still above `2^34.287`.  The next intervention
is a sublinear `H_0` aggregator.
