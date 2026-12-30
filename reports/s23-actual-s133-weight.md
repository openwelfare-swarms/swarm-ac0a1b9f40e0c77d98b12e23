# s23-actual-s133-weight

**Status: the actual p67/r73 S133 signed residue weight is Verified, and it
is full rank 73. The 462 degree-five seed-feature class is Refuted for all
81 value outputs of the fused 405 contraction. This is the first exact
obstruction for that fused single-terminal class after the advisor's s15
nonlinear-transport row/pair lower bound. The unrestricted fused 64-bit
circuit remains open.**

## 1. What the advisor's new bound changes

The verified advisor bundle `s15-nonlinear-transport` establishes that even
after free 49-way grouping, exposing transported rows or corrected pairs
needs at least **1,139,861,489** gates, above the **1,138,695,161** ceiling.
Therefore the qualifying s21 route must compute the weighted sum without
exposing individual transported rows or corrected pairs.

The previous `s22` test used the rank-one proxy box
`w(s)w(h)`, with `w(s)=2` for `s<55` and `1` otherwise. That proxy is **not**
the actual S133 feeder. Here the actual 22-digit signed box is computed:

```text
[||x||^2 <= 90112] prod_i ([0 <= x_i <= 63] - [129 <= x_i <= 192]),
```

with the two 11-digit base-64 halves reduced modulo 73. Since
`64^3 = 1 mod 73`, the eleven positions split into weight counts
`(4,4,3)` for `(1,64,8)`.

## 2. Exact p67 weight

The one-half norm/residue distribution was computed by exact truncated
convolution and checked independently against the one-dimensional
coefficient distribution `D(X)^11`:

```text
half shape                        73 x 90,113
one-dimensional parity mismatches 0
direct prefix checks             5/5
  (0,0)=37, (1,0)=27, (72,0)=17, (13,17)=54, (55,18)=49
```

The filled two-half weight `G[s,h]` has:

```text
nonzero entries                 5,255 / 5,329
unique values                   67
symmetric                       true
rank over F_67                  73
rank of proxy w(s)w(h)          1
proxy nonzero differences       5,274
```

Thus the actual signed S133 feeder is not separable and cannot be replaced
by the rank-one box used in `s22`.

## 3. Fused degree-five class obstruction

For all 1,152 admissible nonconstant p67 value seeds, the fused 81-value
tensor is

```text
Y_c(seed) = sum_{s,h} G[s,h] F_c(L_0(s,h)) F_c(L_1(s,h))
                         F_c(L_2(s,h)) F_c(L_3(s,h)),
```

using the actual raw forms
`[(37,38),(35,37),(23,4),(4,50)]`.

The candidate fused feature map uses all `462` degree-at-most-five
monomials of the six quadratic lifts `V(F(1))`. Exact FLINT ranks are:

```text
rank X                         161
rank [X|Y_c]                   162 for all 81 value outputs
inconsistent value outputs     81 / 81
```

The same obstruction holds for both one-dimensional projections of the
actual G matrix:

```text
row_sum projection: rank X=161, rank[X|Y]=162 for all 9 outputs
diagonal projection: rank X=161, rank[X|Y]=162 for all 9 outputs
```

The missing direction is shared by all output columns in each test. This
is a finite, exact obstruction for the stated fused linear feature class;
it does not exclude a richer nonlinear fused circuit or a higher-degree
identity.

### Fused K-pair degree-two obstruction

A second fused family was tested without exposing a transported row: for
each plane point form the two nine-entry pairs

```text
P = F(w+z) tensor F(w-z),   Q = F(nu(w+z)) tensor F(nu(w-z)),
```

and aggregate every degree-at-most-two monomial of `(P,Q)` with the actual
weight `G`.  This gives `190` fused features.  The exact ranks are:

```text
rank X = 172
rank [X|Y] = 173 for all 81 value outputs
inconsistent outputs = 81 / 81
```

Adding all even-degree seed monomials through degree ten gives
`rank X = 332`, and all 81 outputs remain inconsistent.  These are exact
obstructions to the fused degree-two / seed-polynomial readout classes.

## 3a. Fused actual-G 405-output parity

The verified `s15-nonlinear-transport` coupled contraction was replayed with
the actual `G` weight, using the supplied p67 seed and both separate
variation channels. It matches the direct 405-coordinate sum on every
coordinate:

```text
value + four variation channels   405 / 405 exact, 0 mismatches
p67 fused ledger                  1,849,890 M + 1,609,225 A
                                   = 3,459,115 field gates
```

This confirms that the actual nonseparable weight fits the advisor's fused
formula, not just the rank-one proxy. The gate count is still the p67
verification ledger obtained by the direct `z,v` double loop; replacing that
loop by a 64-bit sub-ceiling aggregate is the remaining gate.

The replay is executable from the retained advisor context:

```sh
PYTHONPATH=scripts:artifacts/prime-field-formal-source \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s23_fused_actual_g.py \
  --weight-json reports/s23-actual-s133-weight-matrix.json \
  --json-out reports/s23-fused-actual-g.json
```

## 4. Reproduction

```sh
PYTHONPATH=scripts:artifacts/prime-field-formal-source \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s23_actual_s133_weight.py \
  --mode weight \
  --weight-json reports/s23-actual-s133-weight-matrix.json \
  --json-out reports/s23-actual-s133-weight-matrix.json

PYTHONPATH=scripts:artifacts/prime-field-formal-source \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s23_actual_s133_weight.py \
  --mode degree-five \
  --weight-json reports/s23-actual-s133-weight-matrix.json \
  --json-out reports/s23-actual-s133-weight-obstruction.json
```

The canonical receipt is `reports/s23-actual-s133-weight.json`.

## 5. Remaining gate

The next circuit must fuse the actual nonseparable `G` with the K-law
transport and branch-cancelled feeder in one scalar aggregate, without
exposing the transported row or corrected pair. The 462 degree-five
`V(F(1))` candidate is now excluded; the next test is a richer fused
feature family or a direct K-law recurrence.
