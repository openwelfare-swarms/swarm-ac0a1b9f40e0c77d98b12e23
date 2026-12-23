# Coordinate-selected factor bases and exact K-law decomposition

**Scope:** supplied p67/r73, p313/r349, and p16477/r16693 fixtures under
`majorplayer-chair/artifacts/finite-ring-tables-67-313-16693`.
This is the coordinate-filter/K-law axis only; no centered-interval work.

## Result

- **Exact decomposition: Verified.** For every fixture and `m=2,3,4`,
  three blind target rows are recovered with zero mismatches (27/27 target
  recoveries). Each returned representation is certified by the exact
  K-law tensor and its rank-one resultant minors.
- **Charged work versus sqrt(r): Refuted for this prototype.** No mode beats
  sqrt(r) in combinatorial query units or in charged one-query field work.
  There is no claim that this is an unrestricted lower bound.
- **33-coordinate output: Verified** (33/33 on all three fixtures; 99/99
  total). The three stored 405 label projections also match 9/9.
  The full 405 vector at p15 was skipped: it is an O(r^2) direct vector and
  no stored full vector is supplied (the 33/33 state and three projections
  are retained instead).

## Injective row map and factor base

`(A,B)` and the projective chart `(A/C,B/C)` both separate every fixture
row: `73/73`, `349/349`, and `16693/16693`.  The factor base for `m` is
\[
\{i\ne0: A_i\le s_m\ \text{or}\ B_i\le s_m\ \text{or}\ C_i\le s_m\},
\]
with the smallest numeric `s_m` whose m-fold index sums cover all of
`Z_r`:

| fixture | r | sqrt(r) | m | s_m | base size | query units | one-query M+A | with K recovery |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| p67/r73 | 73 | 8.544 | 2 | 3 | 23 | 23 | 369+70=439 | 58,561 |
| | | | 3 | 2 | 13 | 91 | 8,379+3,858=12,237 | 70,359 |
| | | | 4 | 2 | 13 | 91 | 8,317+3,842=12,159 | 70,281 |
| p313/r349 | 349 | 18.682 | 2 | 23 | 58 | 58 | 1,584+190=1,774 | 60,112 |
| | | | 3 | 8 | 35 | 630 | 60,631+26,841=87,472 | 145,810 |
| | | | 4 | 7 | 12 | 78 | 7,933+3,387=11,320 | 69,658 |
| p16477/r16693 | 16693 | 129.201 | 2 | 177 | 571 | 571 | 13,893+358=14,251 | 72,805 |
| | | | 3 | 29 | 95 | 4,560 | 465,630+195,511=661,141 | 719,695 |
| | | | 4 | 13 | 47 | 1,128 | 118,380+48,588=166,968 | 225,522 |

The one-query count includes factor-base normalization, pair-map construction
where present, complement work and the charged K/affine operations.  It does
not include the 58,122/58,338/58,554-operation K recovery in the left column;
the right column adds it.  The pair maps contain 56/315/4,034 entries
respectively for m=3, and 56/75/1,090 for m=4.  The factor-base coverage
search is also reported in the JSON receipt (`coverage_integer_work`, with
`threshold_search_row_checks`); it is integer/index work, not a hidden field
operation.

## K-law and algebraic summation equations

On the quadratic feature vectors
\[
V(x)=(x_0^2,x_0x_1,x_0x_2,x_1^2,x_1x_2,x_2^2),
\]
we recovered the bilinear action
\[
K(V(F(a)),V(F(b)))=F(a+b)\otimes F(a-b)
\]
on the 36-dimensional span.  The recovered K action has 48 nonzero entries.
Value mismatch counts are zero on all pairs for p67 (5,329) and p313
(121,801), and on boundary plus 4,096 deterministic LCG pairs for p15.
Both separate first-variation identities (differentiate the first or second
table slot, with `dV` from `dF`) also have zero mismatches on the checked
pairs.

For each pair, K gives a 3x3 rank-one tensor.  Its four independent 2x2
resultant minors vanish; any nonzero column yields the projective sum point.
The m=2/3/4 solver composes this summation equation and checks the final
projective position against the blind target row, without consulting the
hidden target index.  A coefficient-perturbed K control is rejected.

## Status split

- **Exact decomposition:** `Verified` finite on the 27 blind targets.
- **Total exponent / o(sqrt(r)) claim:** `Refuted` for this coordinate-filter
  and pair-map prototype; no mode reaches sqrt(r).  No unrestricted
  lower-bound claim is made.
- **Skipped:** full 405-vector materialization at p15; exact 33-state and
  three stored label projections pass.

The machine receipt is `reports/s5-coordinate-factorbase.json`; the fresh
executable verifier is `scripts/s5_coordinate_factorbase.py`.

`label_rows.json` is not itself listed in the fixture `SHA256SUMS`; the hash
check field therefore records `null` for that derivative file, while all
three canonical table JSONs and `coordinates33.json` match their listed
hashes.
