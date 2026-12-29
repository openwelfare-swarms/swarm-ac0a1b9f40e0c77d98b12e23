# s9-signed-aggregate-normalization

**Status: `c_R` normalization and the weighted p67 signed contraction are
Verified (0/405 mismatch, 0 pointwise mismatches, both cap conventions).
The S133 weighted stage cost drops from `2^147.655` to `2^117.497` for the
stage dot term, but the literal radix endpoint remains `2^141.102` and the
literal frame readout remains `2^133.700`; the uniform 64-bit scalar gate is
still blocked on replacing that `r^2` radix/frame readout with the `K_D`
context contraction.**

## 1. Exact `c_R` normalization

The advisor's signed contraction used unit weight for every admissible
shrinking vector, which gives the wrong finite-field residue functional.
The required weights satisfy, for all folded residue vectors `z mod b`,

```text
sum_R c_R a_R(z) = 1,
a_R(z) = #{u in Z^d : u == z (mod b), ||u||^2 = R}.
```

We solved the exact integer system over `F_p` using FLINT modular RREF.
For `d=22,b=6` and the 64-bit prime `p=9223372037854778803`, a valid
normalization exists with support only through `R = 258`:

```text
rank = 252, rows = 2300 folded residue classes, mismatches = 0
support R = 0..258 (all c_R for R > 258 are zero)
```

The 2300 folded classes are the sign/permutation classes of `(Z/6)^22`;
checking all of them proves the identity for every exact residue vector
because `a_R(z)` depends only on the folded counts `(n_0,n_1,n_2,n_3)`.
This is the S133 array; it is one array for all five `b=6` shaping steps.
The `T=28,512` cutoff is therefore replaced by the effective support
`Rmax = 258`, which sets `sigma = b*gcd(b,2) = 12` and `H' = 22` instead
of `2377`.

For p67 (`d=2`), the two needed normalizations are:

```text
b=7: c_R = 1 on {0,1,2,4,5,8,9,10,13,18}, 0 otherwise;
b=6: c_R = 1 on {0,1,2,4,5,8},
     c_9=c_10=c_13=1/2, c_18=1/4 (mod 67), 0 otherwise.
```

Both were verified on every residue pair mod `b` (`0` mismatches).

## 2. Weighted p67 signed contraction

The weighted backward transition multiplies every `(w,t)` choice by
`c[(u-bw)^2 + (v-bt)^2]` before the subset-sign expansion.  Running it on
the p67 d=2 schedule (`U=[309,69,50,50,50,50,50]`, `b=[7,6,6,6,6,6]` for
cap 309; `U=[256,69,50,50,50,50,50]` for cap 256):

| Cap | Pointwise `G` vs ordinary box | `G == G0` | `G0` value80 | 405 readout mismatches |
|---:|---:|---:|---:|---:|
| 309 | 0 | true | 34 | 0 |
| 256 | 0 | true | 34 | 0 |

The ordinary box SHA-256 is reproduced exactly
(`3b801854dbb5431cc4cb2f31d7da6c3645b6458f8bb335badf0849455f806a5a`).
The weighted run takes `0.17 s` in Python (0.29 s total for both caps),
versus the advisor's 123M-pair literal unit-weight check.

## 3. S133 weighted ledger after `c_R`

Applying `c_R` support `Rmax=258` to the S133 schedule (`d=22,b=6`,
`U=[128,24,16,16,16,16]`) gives:

| Quantity | Original advisor | `c_R` weighted (this run) | log2 |
|---|---:|---:|---:|
| Shaping stage dot sum | ~`2^147.6` total | `2^117.497` | 117.497 |
| Endpoint/radix `A` | `2^141.5` | `2^141.102` | 141.102 |
| 74-support frame readout | — | `2^133.700` | 133.700 |
| Projected total (74 readout) | — | `2^141.110` | 141.110 |

The stage is no longer the bottleneck: the literal `r^2` radix endpoint is
now `2^141.102` and the literal frame readout is `2^133.700`.  The advisor's
latest pruning update reports ~`740x` for S37, ~`73x` for S133, and
~`191,350x` for S133 radix storage; these are recorded as advisor-reported
projections, not yet executed in this receipt.  Even applying the 73x factor
to the endpoint leaves `~2^134.9`, dominated by the `r^2` frame readout
(`2^133.7` after the verified 74-coordinate support reduction).

Consequently, the exact 64-bit scalar gate is still not recovered: the next
required intervention is replacing the `r^2` radix/frame readout with the
`K_D` / seed-aggregation context contraction (the existing `s7` `K_D`
interface), while using the `c_R`-weighted transfer as its scalar feeder.
No BSGS or rho fallback is used.

## 4. Artifacts

- `scripts/s9_signed_aggregate_normalization.py`
- `reports/s9-signed-aggregate-normalization.json`
