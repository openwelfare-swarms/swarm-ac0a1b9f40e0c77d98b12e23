# Algebraic `m=4` K-law/resultant query

**Status:** exact algebraic solve **Verified** on the three fixtures; the
optimized x-filter still does **not** beat \(\sqrt r\), including at
p15/\(r=16693\). This is a degree obstruction for the stated factor-base
representation, not an unrestricted lower bound.

## Factor-base optimization

The factor base is now selected by a small set of projective x-values
`x=A/C`, taking all three cubic y-branches for each x:

| fixture | x-values | rows | 4-sum residues | pair points | pair x-degree |
|---|---:|---:|---:|---:|---:|
| p67/r73 | 2 | 6 | 73/73 | 21 | 7 |
| p313/r349 | 4 | 12 | 349/349 | 75 | 25 |
| p16477/r16693 | 13 | 39 | 16693/16693 | 765 | 255 |

This is strictly smaller than the b8a4049 union-threshold bases
(`23/58/571` for `m=2`), and every selected base covers all residues by a
four-sum.  The x-values are:

- p67: `[12, 29]`
- p313: `[28, 104, 250, 293]`
- p15: `[1498, 2293, 3495, 5948, 7158, 8047, 8285, 10653, 10979, 11383,
  14376, 15548, 15794]`

Every factor-base point has all three y-branches.  Thus the exact
factor-base membership predicate is the univariate polynomial
\(Q(x)=\prod_{u\in X}(x-u)=0\), degree 2/4/13.

## True algebraic `m=4` query

No pair-to-index map is stored.  For each fixture the script:

1. Recovers the exact 48-entry K-law action and builds the pair-sum
   coordinate support by K-law summation.
2. Forms the pair-sum x-polynomial
   \(P_2(x)=\prod_{x_s\in X_{\mathrm{pair}}}(x-x_s)\).
3. For a blind target `T`, translates every pair-sum point through the exact
   cubic group law and forms
   \(R_T(x)=\prod_S(x-x(T-S))\).
4. Takes the exact polynomial gcd `gcd(P2,R_T)`; a nonconstant gcd is the
   resultant condition for a four-sum representation.  A common root gives
   intermediate pair sums; each pair is then reconstructed by algebraic
   factor-base membership (`Q(x)=0`) and certified by K-law summation.

The script uses the corrected vertical chord branch for `x1=x2, y1!=y2`
(the imported b8 helper treated it as a tangent; the b8a4049 stored target
sets did not depend on the failing branch).

## Exact query receipt

All 9 blind target queries (3 fixtures x 3 targets) recover exact four-tuples.
K-law values and both separate first variations have zero mismatches on the
checked pairs; the stored 33-coordinate state is 0/33 mismatch on every
fixture and the three 405 label projections match 9/9.  The p15 full 405
vector remains explicitly skipped as in b8a4049.

| fixture | sqrt(r) | setup M+A | worst query M+A | elimination M+A | recovery M+A | setup+query | + K recovery |
|---|---:|---:|---:|---:|---:|---:|---:|
| p67 | 8.544 | 2,868 | 2,698 | 2,036 | 662 | 5,566 | 63,688 |
| p313 | 18.682 | 12,063 | 19,870 | 18,587 | 1,283 | 31,933 | 90,271 |
| p15 | 129.201 | 243,426 | 1,615,391 | 1,609,626 | 5,765 | 1,858,817 | 1,917,371 |

The K recovery itself is `58,122 / 58,338 / 58,554` M+A and is included in
the final column.  The pair-support cardinalities are `21 / 75 / 765` and
the pair-x polynomial degrees are `7 / 25 / 255`.

## Exact obstruction and status split

- **Exact algebraic decomposition:** `Verified` on the 9 blind queries.
- **One-query+setup below sqrt(r):** `Refuted` for this optimized x-filter
  and polynomial representation.  At p15 the pair-x polynomial has degree
  `255 > sqrt(16693)=129.201393`; the translation polynomial has degree
  `765`, and the exact elimination alone costs `1,609,626` M+A.  Any query
  using this pair-support polynomial therefore cannot be below the target
  by the reported charged schedule.
- No unrestricted algebraic lower bound or 256-bit claim is made.

The machine receipt is `reports/s5-algebraic-m4-query.json`; the executable
is `scripts/s5_algebraic_m4_query.py`.
