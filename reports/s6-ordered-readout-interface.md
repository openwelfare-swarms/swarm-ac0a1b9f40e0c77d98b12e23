# Ordered degree readout interface

**Status: the ordered-degree and one-column identities are Verified; the
explicit \(F^3\to F^{81}\) interface is obstructed at the documented
rank/minor boundary, and no full 405-coordinate claim is made.**

The advisor result in chair report
`reports/2026-12-29-ordered-degree-readout.md` was replayed directly in
`scripts/s6_sparse_degree_reduction.py`.

## 1. Ordered degree propagation

On the actual p67 context state, the following identities were checked at
`D=2,4,8` and along the full chain `D=8 -> 4 -> 2 -> 1`:

```text
K_{D/2}(A_D G A_D^T) = A_{D/2}(pi_* G) A_{D/2}^T
```

and both separate-variation channels were checked independently:

```text
K_{D/2}(L_D) = L_{D/2} + R_{D/2}
K_{D/2}(R_D) = L_{D/2} - R_{D/2}
```

All value and variation mismatch counts are zero:

| Starting `D` | Terminal `D` | Value mismatches | First-variation | Second-variation |
|---:|---:|---:|---:|---:|
| `2` | `1` | `0` | `0` | `0` |
| `4` | `2` | `0` | `0` | `0` |
| `8` | `4` | `0` | `0` | `0` |
| `8` | `1` | `0` | `0` | `0` |

The residue support remains `81` through every reduction.  The exact
terminal contraction cost formulas were checked against the sparse circuit:
`33s` multiplications and `27s-27` additions at `n=1`.

## 2. One-column square-zero extraction

The extraction was exercised on an 81-component ring-valued series over

```text
R = F_67[eps_1,eps_2,eps_3,eps_4]/(eps_i eps_j = 0)
```

with pivot coordinate `80` a unit.  Two successive coefficients were
recovered from one tensor column, including the nonzero convolution
correction at the second coefficient.

```text
checked R entries:             810
channels per entry:            5 (constant + four eps)
mismatches:                    0
one-column extraction exact:   true
```

The charge model is the advisor's exact ring model: one ring multiplication
is `9M+4A`, one ring addition is `5A`; coefficient recovery is
`1,449M+1,044A` per coefficient, with `405N+1,247` words sufficient.
The full N-dependent convolution term remains `729P` multiplications and
additions, and selector work is `405(k-1)` additions.

## 3. 64-bit context execution

For the 64-bit fixture

```text
p = 9223372037854778803
r = 9223372043186831161
m = 37, d = 4, top D = 2^51
```

the actual scalar-map context state has support `s=6,561` residue pairs
after the seed aggregation.  Applying the sparse degree reduction through
`51` steps uses 81 distinct frame evaluations and produces a rank-one
terminal matrix:

```text
B_1[2,2] = 3,017,246,548,654,582,142 mod p
all other entries = 0
rank(B_1) = 1
```

The terminal contraction costs

```text
multiplications: 33 * 6,561       = 216,513
additions:       27 * 6,561 - 27 = 177,120
total:                                  393,633 field ops
```

This replaces the previous `b_D^2 = 2^202` explicit readout for the
ordered contraction.  No rho call is used in this contraction and no
`b_D^2` intermediate is allocated.

The value `B_1[2,2]` is the square of the even `F_2` frame sum; the odd
`F_0,F_1` coordinates cancel on the symmetric minimum-seed state.  It
therefore does not recover the scalar by itself.  This run is a verification
witness and uses the fixture's known direction only to select the test
context; it is not yet a public-input scalar solver.

## 4. Exact interface obstruction

The first exact rank/minor boundary is reproduced independently:

```text
rank(K_1) = 9
rank(K_1 extended to R) = 5*9 = 45
K_1 minor columns (5,1,2,16,3,4,12,13,0) det = 23 mod 67
normalized last-column map diag(1,...,1,2): rank 81, det = 2
```

Thus one nine-output `K_1` contraction cannot produce an unrestricted
81-component column through a fixed linear readout.  The mixed-mask witness
from the advisor is also independently checked:

```text
squares equal, sums equal, XOR contractions 35 != 65,
minor determinant = 30 mod 67.
```

The remaining missing map is therefore the explicit \(F^3\to F^{81}\)
interface with its `M,N,Q,L` data, normalizations, and the recursive
mixed-child selection.  This is not a rho issue; rho was only used because
the current 64-bit pipeline had not yet wired this interface.

Artifacts:

- `scripts/s6_sparse_degree_reduction.py`
- `reports/s6-ordered-readout-interface.json`
- direct p67 replay: zero value and variation mismatches at `D=2,4,8`;
- one-column replay: zero mismatches across 810 entries;
- 64-bit terminal contraction: `393,633` field operations, rank one.
