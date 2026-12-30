# s24-fused-single-terminal-64

**Status: the actual p67/r73 S133 weight and the fused K-law contraction are
Verified; the full 64-bit fused gate is open. Four exact fused-feature
classes have been eliminated.**

## 1. Actual p67 weight

The p67 signed S133 residue weight `G` is not the rank-one proxy box:

```text
one-dimensional parity mismatches   0
direct prefix checks               5 / 5
nonzero entries                    5,255 / 5,329
symmetric                          true
rank over F_67                     73
proxy rank                         1
```

The advisor's coupled formula with this actual `G` reproduces the full
`405` value plus four variation channels with `0` mismatches:

```text
1,849,890 M + 1,609,225 A = 3,459,115 field gates  (p67 verification)
```

This is the p67 fused contraction, not yet a 64-bit sub-ceiling circuit.

## 2. Exact fused-class obstructions

All tests below use the actual `G` and the actual p67 405 value tensor.
They are exact FLINT rank calculations over all 1,152 admissible
nonconstant value seeds.

| Fused feature family | Features | `rank X` | `rank [X|Y]` | Failing outputs |
|---|---:|---:|---:|---:|
| 462 degree-5 monomials of `V(F(1))` | 462 | 161 | 162 | 81 / 81 |
| Aggregated `P,Q` degree at most two | 190 | 172 | 173 | 81 / 81 |
| Aggregated `P,Q` degree two plus seed even monomials through degree ten | 351 | 332 | — | 81 / 81 |
| `P,Q` degree two plus pure cubic monomials of `P` or `Q` | 520 | 370 | 371 | 81 / 81 |
| Degree-5 monomials of `(F(1),F(2))` | 462 | 388 | 389 | 81 / 81 |
| Degree-3 monomials of `(F(1),F(2),F(3))` | 220 | 213 | 214 | 81 / 81 |

The four failures are independent tests of the same single-terminal
value vector; none excludes an unrestricted nonlinear or higher-degree
circuit.

## 3. Next circuit interface

The advisor's fused block bound leaves `b >= 445,916` and direct whole-sum
circuits open. The next construction must remain a direct whole-sum
aggregate (no complete block-subtotal interface), compute all 405 value
and variation coordinates, and stay below `1,138,695,161` charged field
operations. The remaining missing function is not a low-degree polynomial
in the tested row/seed families; the next test should use a higher-degree
fused K-law recurrence or an explicit block-free aggregate identity.

## 4. Validation comparator

The public-input custom batch-Jacobian comparator remains a separate
wall-time validation result (`28.845 s` at 64 bits), not the K-law gate.
Puzzle #70 is being tested separately as a 70-bit interval validation on
secp256k1; its known scalar is used only for post-run verification.
