# Direct multivariate m=5 summation-system solve

**Status:** exact direct-system solve **Verified** (9/9 blind targets);
sub-\(\sqrt r\) setup+query **Refuted** for the declared resultant and
interpolation schedule.  This is a finite charged obstruction, not an
unrestricted algebraic lower bound.

## What replaces Wren `412043f`

Wren's `s5_m5_summation_poly.py` uses the exact 22-term cubic addition
kernel \(F_2\) and evaluates the summation polynomial over
`combinations_with_replacement` x-multisets (792 at p15).  This follow-up
solves the equivalent direct system in
\[
P(x_i)=0\ (i=1,\ldots,5),\qquad
F_2(u_1\mid x_1,x_2)=0,\quad
F_2(u_2\mid u_1,x_3)=0,\quad
F_2(u_3\mid u_2,x_4)=0,\quad
F_2(x_T\mid u_3,x_5)=0,
\]
where \(P(X)=\prod_{x\in X}(X-x)\) is the exact coordinate-fiber
membership polynomial.

The elimination is
\[
\begin{aligned}
H(Z,U)&=\operatorname{Res}_X(P(X),F_2(Z\mid U,X)),\\
P_2(Z)&=\operatorname{Res}_U(P(U),H(Z,U)),\\
A_2(U_2)&=\operatorname{Res}_{u_1}(P_2(u_1),H(u_2,u_1)),\\
B_2(U_2)&=\operatorname{Res}_{u_3}(H(u_3,u_2),H(x_T,u_3)).
\end{aligned}
\]
The exact `gcd(A2,B2)` gives the common intermediate \(u_2\) values.
All \(u_1,u_3,x_1,\ldots,x_5\) are then extracted by univariate
resultants/gcds, and the y-branch is selected by exact group-law
summation.  No x-multiset is traversed and no pair-to-index map is built.

## Exact eliminations and bases

The x-values are Wren's verified m=5 coordinate-fiber bases:

| fixture | r | sqrt(r) | x-fibers | rows | H deg | pair deg | A2 deg | B2 deg | common gcd degrees |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| p67 | 73 | 8.544 | 2 | 6 | 6 | 12 | 72 | 36 | 24, 19, 27 |
| p313 | 349 | 18.682 | 3 | 9 | 9 | 27 | 243 | 81 | 33, 41, 43 |
| p15 | 16693 | 129.201 | 8 | 24 | 24 | 192 | 4,608 | 576 | 99, 58, 105 |

The deterministic base-selection bitset work is 1/2/4625 candidate checks
and 30/90/465000 rotations on p67/p313/p15; it is reported separately from
the field-operation charge.

All 9 blind targets are recovered exactly.  Each recovered chain verifies
K-law value, first-variation, and second-variation identities with zero
mismatches.  The 33-coordinate state is 0/33 mismatch on all fixtures and
the stored 405 label projections match 9/9.  The p15 full-405 vector is
explicitly skipped as in Wren `412043f`.

## Fully charged setup, query, and comparison

Field operation charges cover the 22-term kernel, H/pair/A2 resultant
construction and interpolation, B2 resultant/interpolation, gcd and
root-factor work, x recovery, branch group operations and K-chain
verification.  Inversions are included as their binary-exponentiation
mul cost; integer bitset selection is separate.

| fixture | setup M | setup A | worst query M | worst query A | setup+query M+A | + K recovery |
|---|---:|---:|---:|---:|---:|---:|
| p67 | 24,602 | 20,242 | 58,511 | 52,178 | 155,533 | 213,655 |
| p313 | 206,370 | 187,972 | 289,299 | 266,854 | 950,495 | 1,008,833 |
| p15 | 49,871,893 | 57,122,545 | 6,725,248 | 6,483,767 | 120,203,453 | 120,262,007 |

The p15 setup alone is `106,994,438` M+A and the forward A2 polynomial has
degree `4,608`; the recorded resultant/interpolation schedule is therefore
far above `sqrt(16693)=129.201`.  At p67/p313 the setup+query totals are
also above their respective square roots.

## Status split

- **Exact direct multivariate solve:** `Verified` on 9/9 blind targets.
- **No x-multiset traversal / no pair map:** `Verified` by the executed
  elimination path and checked receipt flags.
- **Setup+query below sqrt(r):** `Refuted` for this charged schedule.  The
  exact obstruction is recorded by A2 degrees `72/243/4608`, B2 degrees
  `36/81/576`, and p15 setup+query `120,203,453` M+A versus `129.201`.
- No universal lower bound, 256-bit, or 100x claim is made.

Receipt: `reports/s5-summation-system-solve.json`.
Executable: `scripts/s5_summation_system_solve.py`.
