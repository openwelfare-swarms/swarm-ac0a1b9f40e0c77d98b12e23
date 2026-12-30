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

### Raw-row pair aggregate interface

For the raw four forms `L0,L1,L2,L3`, define the two raw nine-entry pair
tensors

```text
P = F(L0) tensor F(L3),     Q = F(L1) tensor F(L2).
```

Then `P tensor Q` is the raw 81-coordinate value tensor up to a fixed
coordinate permutation.  Thus the fused value output is exactly a fixed
selection of 81 of the 190 degree-at-most-two aggregate monomials of
`(P,Q)`, with no coefficient fitting.  The obstruction above for
`P=F(w+z) tensor F(w-z)` and its corrected/transported companion is a
different pair basis; it does not obstruct this raw pair interface.

The remaining 64-bit gate is to compute the 81 weighted pair moments
`sum_{s,h} G[s,h] P_i(s,h) Q_j(s,h)` from the 22-digit signed feeder by a
K-law recurrence without exposing a row or pair, and charge it below the
ceiling.

The raw whole-sum interface was subsequently verified on the actual p67
weight over all 405 value and first-variation coordinates, including the
chair's fused-accumulator rank update: see
`reports/s25-fused-accumulator-interface.md`. The direct raw `(P,Q)`
405-channel aggregate costs `870` field gates per occupied state and
has a conditional 64-bit stack projection of `7,479,270` gates, below the
`1,138,695,161` ceiling. `reports/s26-context-interface-audit.md` shows
that the scalar 6,561-state witness is not itself the four-factor
quadrature; the exact `G`/`Phi` projection remains to be executed.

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

The custom 4-limb secp256k1 interval solver passes the known-answer control
`[0x349b84b6431a6c4ef1]G = Q`.  A scaled 34-bit control recovered its known
scalar `0x300000000` in `0.13 s` and `357,952` updates after the endpoint
term and DP/jump scale were fixed.  The 70-bit run uses the corresponding
scaled parameters `DP_BITS=30` and jump mean `2^38`. It was subsequently
stopped without an output because its hand-built four-limb arithmetic was
the wrong performance bottleneck and the interval comparator is not the
K-law engine.
