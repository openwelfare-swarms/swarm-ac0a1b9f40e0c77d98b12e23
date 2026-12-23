# Exact m=5 and m=6 summation-polynomial solve

**Status:** exact recurrence and finite blind solves **Verified** on p67/r73,
p313/r349, and p16477/r16693 (18/18 targets). The sub-\(\sqrt r\) claim is
**Refuted for total degree and charged work** (generic scaling observes total
degrees 425/1519; upper bounds 486/1701); only the m=5 per-variable degree 81
is below \(\sqrt{16693}=129.201\).

## Curve, addition kernel, and summation recurrence

The normalized curve is

\[
  y^3 = \eta x^3 + x,\qquad O=(0,0),\qquad -(x,y)=(-x,-y),
\]

with the exact chord-tangent group law (including the vertical chord when
\(x_1=x_2,\ y_1\ne y_2\) and the \(y=0\) tangent boundary).  Writing
\(f(x)=\eta x^3+x\), eliminating \(y_1,y_2\) from the chord-intersection
formula and \(y_i^3=f(x_i)\) gives the 22-term addition kernel
\(F_2(Z\mid x_1,x_2)\) of degree 3 in each variable.  The kernel matches an
independent FLINT resultant factor up to one nonzero scalar for every fixture
(`kernel.formula_matches_flint_up_to_scalar=true`).

The fixed-arity summation polynomials are

\[
  F_1(Z\mid x_1)=Z-x_1,\qquad
  F_k(Z\mid x_1,\ldots,x_k)=
  \operatorname{Res}_U\!\left(F_{k-1}(U\mid x_1,\ldots,x_{k-1}),
  F_2(Z\mid U,x_k)\right).
\]

Thus \(F_k\) has per-variable degree \(3^{k-1}\), and
\(F_m(x_T\mid x_1,\ldots,x_m)=0\) iff some choice of the three y-branches
above each \(x_i\) sums to a point with x-coordinate \(x_T\).  Because every
coordinate x-fiber contains all three y-branches and simultaneous
multiplication of all chosen y-values by a cube root of unity is a curve
automorphism, all three y-branches at \(x_T\) are available; branch recovery
therefore recovers the requested target point, not merely its x-coordinate.

Exact F2/F3-root validation against direct branch sums passes on every
fixture, including the tangent tuple \((x_1,x_1)\) and the repeated triple
\((x_1,x_1,x_2)\).

## Coordinate-selected full-x-fiber bases

Every selected x-value contributes all three fixture rows at that x.  Coverage
is checked by the exact m-fold row-index sumset (integer bitset, no pair map).

| fixture | r | m | x-fibers | rows | x-values | selection status |
|---|---:|---:|---:|---:|---|---|
| p67 | 73 | 5 | 2 | 6 | 6, 25 | minimal (unordered-tuple bound) |
| p67 | 73 | 6 | 2 | 6 | 39, 60 | minimal (unordered-tuple bound) |
| p313 | 349 | 5 | 3 | 9 | 14, 28, 304 | minimal (unordered-tuple bound) |
| p313 | 349 | 6 | 3 | 9 | 31, 51, 201 | selected at first covering size; smaller not proved impossible |
| p15 | 16693 | 5 | 8 | 24 | 789, 1054, 2464, 3105, 10219, 13622, 15639, 16280 | selected at first covering size; smaller not proved impossible |
| p15 | 16693 | 6 | 6 | 18 | 3094, 3972, 5293, 8501, 8789, 10094 | selected at first covering size; smaller not proved impossible |

## Degree and charged work

Per-variable symbolic degree is \(3^{m-1}\): 81 for m=5 and 243 for m=6.
The generic common-scaling audit at p15 observes total degrees 425 (m=5) and
1519 (m=6), with nonzero top coefficients; the elementary upper bound from
per-variable degrees is \((m+1)3^{m-1}=486/1701\).  Thus total degree is at
least the observed values (and at most the upper bounds); either way both are
far above \(\sqrt{16693}=129.201\).  Only the m=5 per-variable degree 81 is
below it at p15.

| fixture | m | per-var degree | total degree | solver setup M+A | worst query M+A | setup+query M+A | total degree < sqrt | total work < sqrt |
|---|---:|---:|---:|---:|---:|---:|:---:|:---:|
| p67 | 5 | 81 | 425–486 | 37,662 | 16,237 | 53,899 | no | no |
| p67 | 6 | 243 | 1519–1701 | 188,565 | 7,867 | 196,432 | no | no |
| p313 | 5 | 81 | 425–486 | 113,432 | 31,338 | 144,770 | no | no |
| p313 | 6 | 243 | 1519–1701 | 1,016,951 | 147,744 | 1,164,695 | no | no |
| p15 | 5 | 81 | 425–486 | 2,450,384 | 354,393 | 2,804,777 | no | no |
| p15 | 6 | 243 | 1519–1701 | 11,968,948 | 524,834 | 12,493,782 | no | no |

The solver total includes the 22-term kernel, exact interpolation bases, every
stored \(F_{m-1}\) resultant, the complete x-multiset target scan, branch
recovery, and the per-step full-K value/first/second-variation checks.  It
does not include the separate one-time total-degree audit (6,097,453 and
111,922,429 M+A at p15) or the global fixture K audit.  K2 recovery adds only
20/26/32 M+A and is recorded as `with_k2_recovery`; the full K audit totals are
in the JSON.

## Blind solves, K-law verification, state, and controls

For each fixture and both m=5/m=6, three blind targets outside the factor-base
rows are solved using only target coordinates:

- 18/18 exact factor tuples recovered (5 or 6 rows per target);
- recovered row-index sums equal the target row modulo r;
- full K-law values, first variations, and second variations have zero
  mismatches on every recovered chain step;
- fixture-wide K audit has zero mismatches: p67 5,329 exhaustive pairs,
  p313 121,801 exhaustive pairs, p15 4,096 deterministic boundary/sample pairs;
- 33-coordinate state is 0/33 mismatch on all three fixtures, and all three
  stored candidate label projections match;
- direct 405 output was recomputed for p67 and p313 and matches the accepted
  hashes exactly (`d81f771e...` and `10babe2c...`); p15 full 405 is explicitly
  skipped and no p15 full-405 claim is made.

Negative controls pass on all six cases: wrong target rejected, kernel
coefficient mutation detected, tangent kernel equals
\((Z-X_{\text{double}})(Z+x)^2\) up to scalar, branch omission changes the
attainable x-sum set, row 0 (identity) is recoverable, and the non-identity
\(y=0\) tangent returns \(-P\) rather than the identity.

## Verdict and limits

1. **Exact summation recurrence and finite solve:** Verified (all 18 targets,
   F2/F3 root checks, K values/variations, state parity, controls).
2. **Total degree below sqrt(r):** Refuted for all fixtures and both m; generic
   scaling observes total degrees 425 and 1519 and the upper bounds are
   486/1701.  Only m=5 per-variable degree 81 < sqrt(r) at p15.
3. **Complete charged solver work below sqrt(r):** Refuted for all cases.
4. **No pair map and no pair-x support/translation scan:** the implementation
   stores recursive summation-polynomial coefficients and tests \(F_m(x_T)\);
   it stores no pair->index map, no pair-sum support polynomial, and no
   translation polynomial.  The finite solve still evaluates the target
   polynomial over the selected x-multisets, which is charged in query M+A.

These are finite-fixture results, not an unrestricted lower bound for arbitrary
algebraic bases, and no Lp/100x/256-bit claim is made.

Machine receipt: `reports/s5-m5-summation-poly.json`.  Executable:
`scripts/s5_m5_summation_poly.py`.
