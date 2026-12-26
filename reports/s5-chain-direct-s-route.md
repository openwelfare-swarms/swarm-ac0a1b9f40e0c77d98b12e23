# s5-chain-direct-s-route

## Result

The accepted actual-frame route is now executed end to end on p67/p313/p15:
public frames → direct 33-coordinate Psi / direct-S surface → phase-free
`O(r)` three-label factorization → exact 81-D / 324-dD / `t_hat` recovery,
together with the exact `Z(mu*x)=Q(Z(x))` quadratic quotient recurrence on
the `Gamma` quotient.

Mask/WHT/Laurent is retained only as a fallback; the #7715 moment closure is
kept as a diagnostic.

| Frame | direct Psi mismatches | exact labels | D / dD / t_hat | Q(Z) recurrence | Gamma blocks |
|---|---:|---|---|---:|---:|
| p67/r73 | 0/33 | `(25, 62u, 0)` | 81 / 324 / `3`, `[t]P=Q` | 0/73 | 0 mismatches |
| p313/r349 | 0/33 | `(166, 79u, 0)` | 81 / 324 / `17`, `[t]P=Q` | 0/349 | 0 mismatches |
| p15/r16693 | 0/33 | `(7487, 14688u, 0)` | 81 / 324 / `7`, `[t]P=Q` | 0/16693 | 0 mismatches |

The direct Psi state is the stored 33-coordinate convention: six inner
`x,omega*x,omega^2*x` coordinates and 27 outer
`lambda*x,x,x,x` coordinates.  The actual public frames are
`check_formal.frames`; the label factorization uses those actual frames with
the phase table identically one, so it does not introduce a second frame
gauge or an untwisted duplicate.

The full 405 direct-S oracle remains the accepted `e41f8a0` receipt
(p67/p313 full matrix schedule, p15 direct oracle, 0 mismatches); this route
uses the 33-coordinate Psi/direct-S projection for the composed block test
and matches the stored state 33/33 on every fixture.

## Q(Z) quotient and block-recurrence seam

For every actual index `x` (all `r` values, not a sample), the 3×3 paired
state `Z(x)=F(x) tensor F(i*x)` obeys

\[
  Z((1+i)x)=\mathcal Q(Z(x)),
  \qquad
  \mathcal Q(Z)_{jk}=J_{kk}\sum_{m,n}K_{jkmn}Z_{ac}Z_{be}.
\]

The quotient sizes are `m=(r-1)/12 = 6/29/1391`.  The 33-state Psi decomposes
exactly into the `m` full `Gamma=<i,omega>`-orbit contributions plus the
three origin corrections.

The first constant affine block-recurrence test on those 33-vector orbit
contributions fails on p15:

| Order | p15 feature rows | rank | residual count |
|---:|---:|---:|---:|
| 1 | 34 | 13 | 18,067 |
| 2 | 67 | 25 | 18,057 |
| 3 | 100 | 37 | 18,044 |

Thus the Q transition itself is exact and closed on the 9-state `Z`; the
first missing transition is the nonlinear quadratic
`Q(Z)`/degree-four local lift to the 33-vector Psi.  It is not a missing
K entry (all nonzero K terms were replayed) and not a linear block closure
at orders 1–3.

## Deduplicated ledger

The direct route charges setup, frame words, label coefficients, direct Psi,
the Q-cycle state, the Gamma blocks, and target recovery once.  Label
factorization is executed in `F2`; the base-field column is a conservative
`5*F2mul + 2*F2add` upper bound for the implemented general F2 arithmetic.

| Frame | label terms | label F2 ops | label base upper | direct Psi ops | Q-cycle ops | total field upper | EC adds / LLL |
|---|---:|---:|---:|---:|---:|---:|---:|
| p67 | 438 | 6,137 | 22,801 | 4,797 | 414 | 28,012 | 72 / 18 |
| p313 | 2,094 | 29,321 | 108,913 | 23,013 | 2,001 | 133,927 | 348 / 24 |
| p15 | 100,158 | 1,402,217 | 5,208,241 | 1,101,717 | 95,979 | 6,405,937 | 16,692 / 30 |

Peak live field state is `33` Psi words, `9` quotient words, three label
words, 81 D + 324 dD words, and `6r` frame words; the p15 frame block is
100,158 words.  The direct route has no field inversion apart from the two
label normalization inverses (implemented as Fermat powers).

The direct route is linear in `r`; extrapolating its measured upper-bound
constant gives `log2 field ops ≈ 264.58` at 256-bit, substantially below
the old Laurent/WHT ceiling `2^307.857`, but still above Pollard-rho
`2^128`.  This is a real `2^43` scaling improvement, not a rho breakthrough.

## #7705 pair-interface seam

The actual normalized forms satisfy `Q_L=sum_i L_i^2=0` on all three frames
(`Q_L` coefficients all zero).  They are not linearly equivalent to the
aligned pair-interface forms `(x+y,x-y,x+i*y,x-i*y)`: the cross-ratio orbit
intersection is empty, and the direct `C(M,N)` contraction differs from the
actual direct S by 12/81 entries on p67 and p313.  Therefore the #7705
paired-interface composition is a diagnostic/alternative, not the primary
route.  Its aligned linear fallback cost is `329,442` / `1,019,166` /
`41,862,822` field operations at p67/p313/p15 and `6r+2720` words.

## #7715 moment-closure diagnostic

Moment closure is recorded only as a diagnostic:

| Frame | closure dimension | g degree | field M | field A | zero tests |
|---|---:|---:|---:|---:|---:|
| p67 | 73 | 0 | 15,253 | 11,272 | 73 |
| p313 | 349 | 0 | 218,352 | 149,693 | 349 |
| p15 | 16,693 | 0 | 419,801,563 | 279,746,355 | 16,693 |

The p15 dimension/gcd trace was executed separately (gcd wall 50.19 s); its
full 16,693-square transition matrices were not allocated.

## Artifacts

- `scripts/s5_chain_direct_s_route.py`
- `reports/s5-chain-direct-s-route.json`

Reproduce with:

```text
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
python3 -B scripts/s5_chain_direct_s_route.py --assert-zero
```
