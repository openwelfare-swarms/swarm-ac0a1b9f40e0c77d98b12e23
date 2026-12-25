# s5-gauss-reciprocity-actual-frames

## Verdict

The #7665 Gauss-reciprocity reduction is **not applicable to the actual
p67/p313/p15 frames as stated**. It is an `F_p` identity for the special
equianharmonic witness family
`L=(x, x+y, x+omega*y, x+omega^2*y)` with an order-`r` root `zeta in F_p^*`.
All three actual frames fail that premise and also fail the witness
coordinate structure.

## What was checked

The exact #7665 formula

\[
Y(\alpha,\beta)=\frac r8\left(\frac{\alpha}{r}\right)G_1
\left(\zeta^{-\beta^2/\alpha}-\zeta^{-\beta^2/(4\alpha)}\right),
\qquad G_1=\sum_{x\in\mathbb Z_r}\zeta^{x^2}
\]

with row-1 extraction

\[
U=(B^2-A^2)^{(r+1)/2}=\zeta^\alpha,\qquad
V=\left(\frac{B+A}{B-A}\right)^{(r+1)/2}=\zeta^\beta
\]

was rechecked on `r=7,13,19` witness fields:

| `r` | `p` | parameter pairs | reciprocity mismatches | row-1 mismatches | nonzero `Y` |
|---:|---:|---:|---:|---:|---:|
| 7 | 29 | 49 | 0 | 0 | 36 |
| 13 | 53 | 169 | 0 | 0 | 144 |
| 19 | 191 | 361 | 0 | 0 | 324 |

The actual-frame audit produced:

| Frame | `p<r` | `r\|p-1` | `ord_r(p)` | `log2(p^k)` | cross-ratio match | `rank(F)` | K nonzeros | direct `S_{1122}` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| p67/r73 | yes | no | 36 | 218.38 | no | 3 | 48 | 0 |
| p313/r349 | yes | no | 29 | 240.41 | no | 3 | 48 | 0 |
| p15/r16693 | yes | no | 5564 | 77,941.44 | no | 3 | 48 | 0 |

For p67 and p313 the full four-way value tensor was also computed directly:
it has only six nonzero coordinates, and `S_{1122}=0`. The nonzero
coordinates are `0000`, `0111`, `1011`, `1101`, `1110`, and `2222` (with the
expected frame-dependent values).

## Exact obstructions

1. **No order-`r` root in `F_p^*`.**  Every actual frame has `p < r`, so
   `r` does not divide `p-1`; `F_p^*` has no primitive `r`-th root `zeta`.
   The actual `F_p` row-1 candidates nevertheless satisfy
   `U^r != 1` and `V^r != 1`:

   | frame | `U^r` | `V^r` |
   |---|---:|---:|
   | p67 | 65 | 56 |
   | p313 | 233 | 120 |
   | p15 | 14588 | 15878 |

2. **Wrong L-form cross-ratio.**  The actual normalized four-form
   cross-ratio orbit is empty in its intersection with the equianharmonic
   witness orbit: p67 `{4,19,24,50,55,70}` versus `{9,65}`; p313
   `{143,144,145,205,206,207}` versus `{123,227}`; p15
   `{4417,4488,5941,10753,12206,12277}` versus `{5154,11540}`.

3. **Wrong `F` span.**  Actual `F` has rank 3 over `F_p`; the witness
   `F_i=w_i(0,s_i,c_i)` has first-coordinate zero on every row and rank at
   most 2.

4. **Wrong K law.**  The actual recovered K has 48 nonzeros; the #7665
   witness K has only four nonzeros in the lower-right `2 x 2` block.

5. **Wrong target scalar.**  Direct actual `S_{1122}=0` on all three frames,
   while the witness formula gives nonzero values on 36/49, 144/169, and
   324/361 parameter pairs for `r=7,13,19`.

## 256-bit charges

Two distinct regimes must be separated.

### Actual-frame extension regime (`p<r`)

To realize an order-`r` root one must pass to `F_{p^k}` with
`k=ord_r(p)`: `36` (p67), `29` (p313), `5564` (p15).  BSGS over the
order-`r` subgroup costs `sqrt(r)` group multiplications; its table has
`sqrt(r)` elements of `k log2 p` bits.  The stored charges are:

| frame | BSGS group-mul `log2` | BSGS table `log2` bits |
|---|---:|---:|
| p67 | 3.095 | 10.866 |
| p313 | 4.224 | 12.133 |
| p15 | 7.013 | 23.264 |

At these sizes BSGS is tiny; extension-field index calculus over the
`p^k` field is much larger than BSGS.

### Hypothetical 256-bit witness (`p>2r`, `r|p-1`)

For `log2 r=256` and a `~257`-bit `F_p`:

| Method | Time charge | Memory/other |
|---|---:|---|
| BSGS, one log | `2^128` group multiplications | `2^128` field words (`~2^136` bits) |
| BSGS, two logs | `2^130` group multiplications | `2^128` words |
| Pollard rho, one log | `~2^128.33` group multiplications | `O(1)` words, randomized |
| GNFS/index calculus in `F_p^*` | heuristic `~2^84.30` bit-operations | large groomed/linear-algebra constants |

The `~2^84` index-calculus figure is a heuristic `L_p[1/2,(64/9)^(1/3)]`
**bit-operation** estimate for a prime field of about 257 bits.  It is not
a unit-cost `F_p` arithmetic-circuit bound, and it does not apply when `p`
is a huge prime divisor of `2^r-1`; in that case BSGS's `2^128` group
operations are the relevant ceiling.

## First unresolved seam

The `#7665` reduction cannot be applied to the actual frames without a new
actual-frame phase model.  The first missing object is an actual-frame
parametrization with `zeta in F_p^*` of order `r` (equivalently `p>2r` and
`r|p-1`) and the equianharmonic L-forms; the actual frames have `p<r` and
non-equianharmonic forms.  In the hypothetical witness regime, BSGS meets
`2^128` at one log in time and `2^136` bits in table storage; index calculus
is heuristic `~2^84` bit-operations but is not a proven `o(sqrt(r))` `F_p`
circuit.

## Reproduction

```text
python3 -B scripts/s5_gauss_reciprocity_actual_frames.py --assert-zero
```

The workflow's 5 executable probes pass.  The advisor interface declined
technical review; the lead records that non-approval and the exact
arithmetic outputs in `reports/s5-gauss-reciprocity-actual-frames.json`.
