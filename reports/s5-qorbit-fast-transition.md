# s5-qorbit-fast-transition

## Result

**Status: Blocked at the below-`sqrt(r)` gate.** The frozen `d9ff021` direct
route remains the exact `O(r)` oracle. On the actual frames, both requested
fast-transition classes have a replayable exact obstruction:

1. Every identifiable constant affine recurrence of orders `k=4..16` on the
   actual 33-vector `Gamma`-orbit contributions fails exactly on p15.
2. Every tested affine or polynomial-lift fast transition of the actual
   quadratic quotient `Z(mu*x)=Q(Z(x))` fails exactly on p15. The exact sparse
   one-step `Q` transition is `42M+27A`, but walking it over the `m` quotient
   states remains `O(r)`.

The p67 Q/`Gamma` -> Laurent bridge was executed literally. It reconstructs
the 33-coordinate `Psi` state with zero mismatches and feeds the accepted
formal one-mask chain with zero mismatches, but it still enumerates 47 Laurent
keys at p67 (187 at p313, 6,579 at p15). No charged `o(sqrt(r))` transition was
found.

## Exact oracle controls

The unchanged `d9ff021` oracle was replayed before every obstruction test:

| Fixture | `Q(Z)` mismatches over all `r` indices | exact sparse step | full sparse orbit |
|---|---:|---|---:|
| p67/r73 | `0 / 73` | `42M+27A` | `414` field ops |
| p313/r349 | `0 / 349` | `42M+27A` | `2,001` field ops |
| p15/r16693 | `0 / 16693` | `42M+27A` | `95,979` field ops |

The sparse step was compared against both `d9ff021` `Q` and the next actual
`F(x) tensor F(i*x)` state. The resulting `Q` has 48 output terms and 28
distinct quadratic monomials. A direct two/three-step sparse unroll grows to
216/9,008 output terms (192/4,958 distinct monomials), verified exact on 16
sampled p15 states.

## Affine block recurrences, orders 4..16

The fitted system is exact over `F_p`:

\[
  B_{j+k}=\sum_{\ell=0}^{k-1} A_\ell B_{j+\ell}+c.
\]

For p15, every `k=4..16` is inconsistent. The table records the full rank,
augmented rank, first inconsistent prefix, and the determinant of the nonzero
pivot minor in that prefix.

| `k` | rows | features | rank `A` | augmented rank | first conflict row | nonzero minor det |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 1,387 | 133 | 49 | 61 | 50 | 3,675 |
| 5 | 1,386 | 166 | 61 | 73 | 62 | 11,871 |
| 6 | 1,385 | 199 | 73 | 85 | 74 | 14,756 |
| 7 | 1,384 | 232 | 85 | 97 | 86 | 3,525 |
| 8 | 1,383 | 265 | 97 | 109 | 98 | 7,196 |
| 9 | 1,382 | 298 | 109 | 121 | 110 | 491 |
| 10 | 1,381 | 331 | 121 | 133 | 122 | 5,294 |
| 11 | 1,380 | 364 | 133 | 145 | 134 | 1,263 |
| 12 | 1,379 | 397 | 145 | 157 | 146 | 4,607 |
| 13 | 1,378 | 430 | 157 | 169 | 158 | 1,360 |
| 14 | 1,377 | 463 | 169 | 181 | 170 | 6,045 |
| 15 | 1,376 | 496 | 181 | 193 | 182 | 7,246 |
| 16 | 1,375 | 529 | 193 | 205 | 194 | 11,756 |

For `k=16` the JSON record contains the exact 194-row left-null certificate
`lambda` and nonzero RHS vector; `lambda^T A=0` and `lambda^T B != 0`. The
script also includes a planted order-4 recurrence control: the planted system
fits with full rank 133, and one corrupted state is detected at prefix row
134 with minor determinant `44 mod 67`.

p67 (`m=6`) and p313 (`m=29`) have fewer recurrence rows than the
`33k+1` features for every `k=4..16`, so their fits are underdetermined. Their
dense coefficient tables already contain 4,389 to 17,457 words, above
`sqrt(73)` and `sqrt(349)`; they therefore cannot meet the charged gate
without additional structure that is not present in these fits.

## Direct `Q(Z)` fast-transition tests

The actual 9-state orbit has:

| Lift | raw feature columns | exact orbit rank | obstruction |
|---|---:|---:|---|
| affine `Z` | 10 | 10 | orders `1..16` all inconsistent; first conflict rows 11..146 |
| degree <= 2 | 55 | 46 | steps `1,2,4,8,16,32` all inconsistent |
| degree <= 3 | 220 | 127 | steps `1,2,4,8,16,32` all inconsistent |

The cubic lift has rank 127, just below `sqrt(16693) = 129.201`, yet no
constant linear transition on that entire degree-three function span closes
the orbit for any tested jump. Each obstruction has a replayable left-null
certificate and nonzero minor in the JSON receipt. This is a restricted
obstruction, not a claim about arbitrary infinite-degree or non-polynomial
circuits.

## Formal one-index / Burkett integration boundary

The p67 Q/`Gamma` contribution was expanded literally into its Laurent
coefficients, including multiplicity and the origin term at `q(0)=0`:

\[
  L_{\text{coord}}[q]
  =\sum_{\substack{n=0}^{m-1}\\ g\in\Gamma:\ q(g\mu^n x_0)=q}
    B_{\text{coord}}(g\mu^n x_0)
   + 1_{q=0}B_{\text{coord}}(0).
\]

On p67 this bridge gives:

| Check | Result |
|---|---:|
| per-class unique key counts | `12,12,12,12,11,11` |
| total unique keys including origin | `47` |
| cross-class key aggregations required | `24` |
| literal nonzero writes | `2,379` |
| retained nonzero coefficient words | `1,510` |
| `Psi` reconstruction mismatches | `0` |
| formal one-mask direct/weighted mismatches | `0` |
| formal symmetric-`K1` mismatches | `0` |

The exact interface consumed by the formal route is:

```text
QGammaLaurentBridge(F, dF, K, p, r, lambda_q, lambda_state, omega,
                    delta, weights)
  -> (B_n, L_coeff[9 or 33][q], charge)
```

where the downstream consumer is the `one_mask_chain` Laurent polynomial
accumulation followed by `K1_sym` and square-root extraction. The missing
property is a fast generator/applicator of `L_coeff`: the `Q` transition
updates the unweighted `B_n` state in `42M+27A`, but it does not update the
`T` grading `q(g*x_n)` or aggregate the 47/187/6,579 distinct keys without
enumerating them. Thus the literal key stream is executed and integrated, but
the below-`sqrt(r)` Laurent-key elimination remains open.

The Laurent counts are already above the per-fixture square-root thresholds:
47 > 8.544, 187 > 18.682, and 6,579 > 129.201. At 256-bit scale the count
remains `Theta(r/sqrt(log r))`, so this pass does not restore a
`2^128` claim.

## Limits

- The block-recurrence obstruction applies to constant affine block
  recurrences only; higher-order nonlinear block recurrences were not claimed.
- The direct-Q lift obstruction applies to the stated degree <= 1/2/3 spans
  and jumps 1..32; it is not an unrestricted circuit lower bound.
- The p67 formal one-mask chain is executed; the literal four-factor
  15-variable 81-coordinate formal `Fseries` table remains unexecuted.
- All field counts use exact modular arithmetic with worker threads pinned to
  one; the complete receipt includes peak/workspace counts in the JSON fields
  for each tested class.

## Verification record

The frozen-oracle replay, exact rank/minor/witness checks, planted-corruption
control, sparse-Q replay, polynomial-lift obstruction, and p67 formal
Laurent-bridge checks all pass with zero mismatches. The focused workflow
probe passed; the workflow's final advisor review returned no technical
verdict because it declined the cryptanalytic framing. No advisor approval is
claimed. The status above rests on the executable checks and the retained
`d9ff021` oracle controls.

## Artifacts and reproduction

- `scripts/s5_qorbit_fast_transition.py`
- `reports/s5-qorbit-fast-transition.json`

Run:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python3 -B scripts/s5_qorbit_fast_transition.py --assert-zero \
  --json-out reports/s5-qorbit-fast-transition.json
```
