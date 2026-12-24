# s5-formal-one-index-p67

**Status: Supported, not verified — the p67-norm six-orbit closure,
one-nontrivial-mask structured-`K₁` composition, the p67 recursive
square-root extraction through `D=8`, and public-input 81-entry
value/derivative plus `t_hat` parity are exact. The 256-bit `<2^128` route
claim is **Refuted** by the growing Laurent-key boundary; the literal
15-variable 81-coordinate formal Fseries table is not executed.**

## Result in one line

The p67-norm bundle’s `K` is the public `9 × 36` factor map
`V₂ ⊗ V₂ → V₁ ⊗ V₁`. On the symmetric tensor square produced by the weighted
mask transform it reduces to a `9 × 21` map with only **9 nonzero entries and
3 active output rows**. One nonzero mask verified against direct expansion
with zero mismatches. The mask/`K_D` RHS is exact, but the fixed p67 47-key
cost is only a local slice: Laurent-key scaling makes the 256-bit route
exceed `2^128` by a wide margin.

## Reused pieces and exact verification

The advisor bundle
`artifacts/advisor-bundles/p67-norm-TFpZuVbc/p67-pair-certificate.zip`
(SHA-256 `95a56d5109495698489b8089b84cce609b842305a9e2762f768edfd9d173dcbe`)
was copied unchanged and replayed:

| Check | Result |
|---|---|
| Bundle `verify.py` / `replay.py` | exit `0` / exit `0` |
| Bundle replay PASS lines | `2` |
| Bundle K equals reversed public K1 | exact |
| Public p67 K1 law, all `73² = 5,329` pairs | exact |
| K1 shape / nonzeros | `9 × 36` / `48` |
| K1 symmetric image shape / nonzeros / active rows | `9 × 21` / `9` / `[0,3,6]` |

The public K1 was built from the pinned `check_formal.frames` and
`get_tensor` code; it is the same object used by the p67-norm certificate
after its index reversal. No dense `K_D` table was constructed.

## Recursive square-root extraction — executed

The accepted exact recursion from `check_formal.py` (`build()` followed by
exact division of `U_0 ⊗ U_j + U_j ⊗ U_0`) was executed on the actual p67
`K` tables:

| Run | Masks | Recursive levels | Max `D` | Coefficient vectors | Square-root calls | Unmarked minima | Direct parity |
|---|---:|---:|---:|---:|---:|---:|---|
| weights `[1,1]`, cutoff `48` | 4 | 4 | 8 | 251 | 16 | 0 | exact |
| weights `[2,1]`, cutoff `16` | 4 | 3 | 4 | 79 | 12 | 0 | exact |

The two runs total **330** coefficient vectors, **28** recursive square-root
mask solves, and **0** vanishing unmarked minima. Each extracted table is
asserted coefficient-by-coefficient against direct enumeration in the
accepted solver. This is an actual p67 square-root execution, not only a
cost forecast. It uses the `a=3` one-factor table (`m=2`, `D<=8`); the
four-factor 81-coordinate 15-variable table is the remaining tensorization.

The p67-norm and accepted `s5_label_factorization` checks were then executed
from the public `p67/r73` fixture:

| Quantity | Executed result |
|---|---|
| `lambda`, `mu` | `27`, `28` |
| `k = 0` phase condition | `73 / 73` exact |
| K1 orbit advances | `5 / 5` exact |
| Orbit values `d0..d5` | `[61,15,35,32,11,58]` |
| Direct sum `S` | `66` |
| Orbit reconstruction `1 + 12·sum(d)` | `66` |
| Both c-label factor sums | `[62, 62]` |
| `c` | `25` (`62² mod 67`) |
| Quartic `f(58)` | `18 mod 67` |
| Quartic roots in `F_67` | none |

Thus `#7498` is enforced: the c-label factors are both `62`, with product
`25`; the advisor’s `T_-+ / T_++` signs are not used as the c-label pair.

The same public p67 inputs also executed the accepted 81-coordinate
analytic path from the p67-norm labels:

| Check | Result |
|---|---|
| `D` entries / zero entries | `81` / `65` |
| `dD` entries / derivative slots | `81` / `324` |
| `D` and `dD` vs direct `reference_dl` | exact |
| p67-norm labels vs route labels | exact |
| recovered `t_hat` / `[t_hat]P=Q` | `3` / exact |
| negative control: perturb `c` by `+1` | detected |

This is an exact public-input 81-entry execution through the p67-norm
labels and the accepted analytic D/dD path; it is not the literal
15-variable formal Fseries table.

## One nontrivial-mask chain

The weighted mask transform from `585530b` was instantiated with actual p67
frame vectors:

- `m = 3`, weights `[2, 5, 11]`, `N = 8` masks;
- mask states use the origin, all six `mu = 28` orbit representatives
  `[1,28,54,52,69,34]`, and one additional nonzero frame `2`;
- the chosen nontrivial mask is `delta = 1`;
- direct mask sum and weighted transform use ordered K1 maps, then the
  symmetric compression is checked against the full `9 × 36` map.

| Check | Result |
|---|---|
| Direct vs weighted on `delta = 1` | `0 / 9` mismatches |
| Direct vs weighted, all masks | `0` mismatches |
| Symmetric `9 × 21` vs full `9 × 36` K1 | `0` mismatches |
| Nonzero `T`-shift terms at `delta = 1` | `6 / 8` |
| Drop `T`-shift control | detected |
| Drop one ordered-pair counterpart control | detected |
| Isolated ordered-product differences | `28` pairs |

Every weighted frequency has the form `F_x = sum_a (-1)^(x·a) s_a V_a`,
`s_a = T^(2*mu_a)`. The pointwise square is formed only on the 21 symmetric
entries `i <= j`; the inverse transform is taken on the 3 active output rows
of the compressed K1 map. This is exact because `U ⊗ U` is symmetric under
swapping the two child factors; it is not a dropped-order approximation.

## Structured cost against `2^128`

All counts below are for **one nonzero mask slice and one Laurent-coefficient
layer of the mask/K_D right-hand side**. Square-root extraction is not
included in these numbers. The cost model charges:

- forward WHT additions and `s_a` shifts;
- symmetric pointwise products;
- every structural K1 multiplication and addition;
- inverse-dot additions, inverse normalization and inverse shift;
- stored forward, scratch and output words.

The centered entries are exact field-operation counts; `bits` is the
field-width charge `field_ops * p_bits` (not a claim about schoolbook
multiplication constants).

| Case | Field operations | log2 ops | Words | log2 word bits | one-key slice `< 2^128` |
|---|---:|---:|---:|---:|---|
| p67, one factor, `m=15` | `4,423,677` | `22.08` | `196,632` | `20.39` | PASS |
| p67, four-factor 81-coordinate K_D, `m=15` | `205,085,349,009` | `37.58` | `44,573,409` | `28.22` | PASS |
| 256-bit, one factor, `m=67` | `65,965,556,807,585,356,578,813` | `75.80` | `885,443,715,538,058,477,592` | `77.58` | PASS |
| 256-bit, four-factor 81-coordinate K_D, `m=67` | `933,567,581,477,551,955,823,826,065` | `89.59` | `191,255,842,556,220,633,260,769` | `85.34` | PASS |

The exact JSON receipt carries the full integers. The row marked PASS is
the **one-coefficient layer only**. With the p67 observed 47-key Laurent
factor applied, the 256-bit four-factor slice is `log2 = 95.15` field
operations and `103.15` in the field-width bit charge. Those numbers are
the p67 fixed-47-key view; they are not a 256-bit route threshold claim.

The D=1 dense Lyapunov square-root solve for an 81-vector uses
`13,448` multiplications and `19,845` additions per solve. One solve per
mask/key is `log2 = 82.02` field operations at 256 bits; with 47 keys and
105 levels it is `log2 = 94.29` field operations and `102.29` in the
field-width charge. These are again the p67 fixed-47-key slice, not a
general 256-bit route claim. This is the D=1 solve baseline; higher-dimensional
product-frame compression is not hidden in that number.

## Laurent-key growth: the 256-bit refutation

For the one-dimensional factor model, the quadratic `T` exponent is

```text
q(x) = (x^2 + (lambda*x mod r)^2) / r,   x in Z_r.
```

The distinct-key count is not the p67 value `47` in general. Direct
enumeration on `r = 1 mod 4` fixtures gives:

| `r` | `lambda` | distinct `q` keys | `max q` |
|---:|---:|---:|---:|
| 13 | 5 | 11 | 17 |
| 73 (`p67`) | 27 | 47 | 125 |
| 349 | 136 | 187 | 653 |
| 1,009 | 469 | 492 | 1,933 |
| 4,093 | 1,059 | 1,803 | 8,017 |
| 16,381 | 181 | 5,916 | 32,401 |
| 65,521 | 24,297 | 24,782 | 130,385 |

These counts track the conservative
`K(r) = r / sqrt(ln r)` scale (`max q ~ 2r`), not a fixed 47. Substituting
`K(r)` into the one-mask RHS and the 105-level D=1 solve baseline gives:

| Assumed `r` | log2 `K(r)` | RHS field ops (linear `K`) | RHS field ops (`K log K` convolution) | D=1 solve field ops (linear `K`) |
|---:|---:|---:|---:|---:|
| `2^67` | 64.23 | 153.82 | 159.83 | 152.97 |
| `2^128` | 124.76 | 214.36 | 221.32 | 213.50 |
| `2^256` | 252.26 | **341.86** | **349.84** | **341.00** |

The `r = 2^67` row is a mixed sensitivity: it holds the `m=67` one-mask
cost while varying the Laurent scale to `r=2^67`; it is not the exact
67-bit formal schedule. The actual 256-bit Laurent row is `r=2^256`, and
the one-mask RHS is already `>2^341` field operations before polynomial
convolution, higher-`D` product-frame growth, or realistic multiplication
bit charges. Even the p67 `47`-key calculation was therefore not a proof
of a 256-bit `<2^128` route.

## First remaining boundary

The six-orbit closure is exact for the **unweighted** scalar sum
`S = sum_x C_x C_{lambda x}`. Retaining the quadratic `T` exponent creates
`47` distinct keys on p67/r73, and `K(r)` distinct keys in general. The
one-mask K1/tensor-entry layer is therefore not the blocker; Laurent-key
aggregation and the square-root extraction across those keys are the
remaining 256-bit blocker. A literal full 81-entry formal table still has
to accumulate one coefficient per Laurent key per mask. The current script
does not execute that 15-variable p67 table or produce a final `t_hat` from
that table; the p67 factor square-root extraction and the replayable
47-versus-6 witness are executed. No `L_p[1/2,O(1)]`, 100x, or full ECDLP
claim is made.

## Verification record

The focused workflow probe (`probe_s5_formal_one_index_p67.py`) passes. The
advisor consult recorded the review as **advisor-declined** under the
cryptanalysis framing; no technical approval or endorsement is claimed.
The executable bundle replay, public K1 law, six-orbit values, c factors,
and exact one-mask cost are the evidence supported by this commit. The
independent audit at `5d102f4b` reproduced the p67 arithmetic and supplied
the Laurent scaling correction; its refutation of the 256-bit `<2^128`
claim is incorporated here.

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  /usr/bin/python3 -B scripts/s5_formal_one_index_p67.py \
  --json-out reports/s5-formal-one-index-p67.json
```

The receipt records the bundle checks, K1 law, six-orbit values, c factors,
verified one-mask chain, exact cost integers, and the Laurent-key boundary.
