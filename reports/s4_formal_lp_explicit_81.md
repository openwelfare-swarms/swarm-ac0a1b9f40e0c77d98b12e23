# Explicit 81-coordinate Fcost/Lp schedule, mask pruning, and crossover verdict

**Worker:** `@kappa-quill`
**Task:** `s4-formal-lp-explicit-81` (generation 1)
**Probe:** `scripts/s4_formal_lp_explicit_81.py`
**Receipt:** `reports/s4-formal-lp-explicit-81.json` (`sha256 efeca395…b6de`)
**Probe SHA-256:** `5b6afcd1b491c78508289f660d2a019416e3ec8c144e0c44e2031d7a4f4bbd42`

## Verdict

- **Exact schedule `B,d,l,m,M_i,M_0',H` and `V_tight`:** `Verified` finite
  arithmetic on the five declared cases (15-bit `p=16477`, and the largest
  primes below `2^64,2^72,2^128,2^256`), with `check_formal.py` byte-exact
  `6/6` and the Section-4 prototype cross-check exact.
- **Mask pruning:** two exact structural reductions were derived and
  machine-checked on small cases:
  1. the T-shift prune `e(δ,γ) ≤ L_D`; and
  2. the coboundary identity
     `e(δ,γ)=2(μ_a+μ_b−μ_{a⊕b})` (`a=δ⊕γ,b=γ`), which turns the mask sum
     into a shifted XOR convolution evaluable by Walsh–Hadamard the
     `4^m → O(m2^m)` mask dimension (with an explicit shifted-T cost).
     A child lattice-point support bound also replaces the crude `V²` factor
     at high levels.
- **Explicit dense `a=81` bit-cost upper bound (declared schoolbook model):**
  per-box `log2 bit ops ≈ 5288.87 / 11821.95 / 12304.28 / 16908.93 / 24146.92`
  at 15/64/72/128/256-bit; multiplied by `3(d+1)` for three sums and at most
  `d+1` boxes, the route upper bounds are `5292.04 / 11825.85 / 12308.19 /
  16913.32 / 24151.31` bits (base-2 logarithms of **bit ops**).
- **Status of the claim:** the explicit dense schedule and its finite
  arithmetic checks are `Verified`; the dense-model bit-cost upper bound is
  `Supported, not independently verified`; `Lp[1/2,O(1)]` remains
  `Supported, not verified`; the frontier 256-bit crossover is `Blocked`
  pending a full 81-coordinate structured instantiation.
- **Crossover verdict:** under the literal generic `a=81` dense formal
  schedule there is **no below-rho crossover at 15, 64, 128, or 256 bits**.
  Even dense table/row-block size lower bounds exceed rho by thousands of
  bits (at 256-bit: `log2` K-row-block bits ≈ 23,943, terminal one-vector
  storage `log2` bits ≈ 8,015, vs rho bit-ops `log2` ≈ 150). The active
  product-frame/jet-CP fusion architecture is a different structured model
  and is not measured by these dense bounds.

## 1. Explicit `V_tight` and parameter schedule

Write `M_k = next_power_of_two(W_k)` for `k=0..l`,
`c_5 = ceil(√(5md))`, and `v_max = ceil(√d W_l)`.  From formal.tex Section 4.2,
`|2x_i| ≤ √(5md) M_i`.  The `2l+2` quadratic tests are the initial ball
(`a_i≤B`), for each step `j` the `R`-test with coefficient `b_j=ceil(W_j^{1/3})`
and the y-test `Σ y_i²`, and the terminal condition with `|v_i|≤v_max`.
There is one linear `z_*` mark and one `Y` label (`b=2l+4`).  Thus the
audited explicit per-label radii are

```
R_init  = d c_5^2 (M_0 + B)^2
R_jR    = d c_5^2 (M_j + b_j M_{j+1})^2
R_jy    = d c_5^2 M_j^2                       (j=0..l-1)
R_term  = d c_5^2 (M_l + v_max)^2
R_Z     = c_5
R_Y     = m c_5 M_0'
V_tight = (2R_init+1)(2R_term+1)(2R_Z+1)(2R_Y+1)
          * prod_{j=0}^{l-1}(2R_jR+1)(2R_jy+1)
```

This is an explicit upper bound from the paper's `|2z_i|≤√(5md)M_i`
inequality (not an equality claim for the exact support); it is strictly
smaller than the prior 5f4d6e2 conservative `V_upper` on every case
(`tight_le_loose=true`).  Exact integer `V_tight` values are in
`rows[*].V.V` in the JSON.

| case | `B` | `d` | `l` | `m` | `M0'` | `H` bits | nonterm/total levels | `log2 V_tight` | `V_tight` bits |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `p=16477` (15-bit) | `2^9`=512 | 2 | 6 | 15 | 1,024 | 27 | 27 / 28 | 435.21 | 436 |
| 64-bit | `2^21` | 4 | 8 | 37 | `2^22` | 54 | 54 / 55 | 776.47 | 777 |
| 72-bit | `2^22` | 4 | 8 | 37 | `2^23` | 56 | 56 / 57 | 799.70 | 800 |
| 128-bit | `2^31` | 6 | 9 | 61 | `2^32` | 75 | 75 / 76 | 1032.04 | 1,033 |
| 256-bit | `2^46` | 6 | 10 | 67 | `2^47` | 105 | 105 / 106 | 1322.13 | 1,323 |

The exact `W_j` ladder, `M_i`, `M_0'`, `H`, and `D_max≤H`/`D>H` are in
the JSON.  The unit-constant diagnostic `(l+1)log2(md+1)+log2(B+1)` is
only `43.7–141.2` bits on these cases, whereas `log2 V_tight` is
`435–1322` bits: this is the remaining constant-size spread between the
draft's `O(l+1)`/`O(1)` notation and an explicit bound.

## 2. Degree, mask, and support pruning

### 2.1 `a=81` degree counts

For the generic formal `a=81` table,
`b_D = binom(D+80,80)`, `b_{2D}=binom(2D+80,80)`, `b_2=binom(82,80)=3321`.
The dense row block for one pivot has `b_D · b_{2D}²` coefficients, and the
literal Section-2.1 construction of `D`-factor products costs at most
`rows_needed · S_D` field operations with
`S_D = Σ_{r=1}^{D-1} b_{2r}² b_2²` (for `D>64` we use the safe upper bound
`(D-1) b_{2D}² b_2²`).  At the last nonterminal levels (`D` up to
`2^26/2^53/2^55/2^74/2^104` respectively), `b_D` bit lengths are
`1686 / 3846 / 4006 / 5526 / 7926`; the `a=81` degree blow-up is the
dominant concrete obstruction.

### 2.2 Exact shift pruning of the `4^m` mask pairs

For `a=δ⊕γ` and `b=γ`,
```
e(δ,γ) = 2(μ_{δ⊕γ}+μ_γ-μ_δ)
       = 2(μ_a+μ_b-μ_{a⊕b})
       = 4 Σ_{i:δ_i=0} w_i γ_i = 4 Σ_i w_i a_i b_i .
```
A pair contributes no term of `U_{D,δ}` at T-order ≤L_D if `e>L_D`.
The exact number `P_D` of surviving `(δ,γ)` pairs is the coefficient sum
below threshold `floor(L_D/4)` of `prod_i (3+x^{w_i})`; the probe computes
it by balanced meet-in-the-middle over equal-weight groups and validates it
against brute force for `m=6` (`mitm_counts_ok=true`).

| case | naive `4^m` per level | naive total pairs (`log2`) | shift-pruned total pairs (`log2`) | pruning factor | total term-pair box bound (`log2`) | support upper (`log2`) | chosen term-pair bound (`log2`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `p=16477` | 30.00 | 34.75 | 34.06 | 1.62× | 951.66 | 358.50 | 358.50 |
| 64-bit | 74.00 | 79.75 | 78.24 | 2.85× | 1730.77 | 1249.80 | 1249.80 |
| 72-bit | 74.00 | 79.81 | 78.26 | 2.93× | 1781.23 | 1289.80 | 1289.80 |
| 128-bit | 122.00 | 128.23 | 126.31 | 3.78× | 2332.52 | 2478.51 | 2332.50 |
| 256-bit | 134.00 | 140.71 | 138.35 | 5.16× | 2984.97 | 3180.63 | 2984.97 |

At `D=1`, `L_D=H` and `e≤H` for every pair, so shift pruning removes **none**
of the `4^m` top-level pairs; it becomes effective only at deeper levels.
The 256-bit shift-pruned total `2^138.35` is still `2^10.35` above `2^128`.

### 2.3 Child support cap and WHT coboundary transform

For a child table at precision `L2=⌊H/(2D)⌋`, write `2x_i=δ_i+2k_i`; the
T-condition is `4w_i k_i(k_i+δ_i)≤L2`.  The exact per-coordinate counts
`c_i(0)=2⌊√(L2/(4w_i))⌋+1` and `c_i(1)=2⌊(√(1+4L2/w_i)-1)/2⌋+2` bound the
number of child lattice terms at mask bit `δ_i`.  Summing
`prod_i c_i(a_i)c_i(b_i)` over surviving mask pairs is the coefficient sum
of `prod_i((c0²+2c0c1)+c1² x^{w_i})`, again by MITM.  It is checked against
brute force for small `m` (`support_generalized_pairs=true`).  The chosen
term-pair bound is `min(P_D T_D V_tight², S_pair_D)`, where
`T_D=(L2+1)(L2+2)/2` is the T-index pair cap.  This is why the box bound
`~2^951` drops to `~2^358` at 15-bit and why the high-level convolution
cost (`~2^24110` at 256-bit) is far below the `V_tight²` box bound.

The WHT reduction is exact: with
`T^{e}=T^{2μ_a}T^{2μ_b}T^{-2μ_{a⊕b}}`, `a=δ⊕γ,b=γ`, the sum
`Σ_{a⊕b=δ} T^e K_D(U_a(T²)⊗U_b(T²))` is the shifted XOR convolution of
`A_a=T^{2μ_a}U_a(T²)` and `B_b=T^{2μ_b}U_b(T²)` followed by
`T^{-2μ_δ}K_D`.  The probe validates this against direct enumeration for
`m=3` (`wht_equals_direct=true`).  It reduces the mask dimension from
`4^m` pairwise products to `O(m2^m)` WHT additions plus `2^m` shifted
polynomial/tensor products; the shifted T range is
`R_shift=2Σw_i+2L2+1`, so dense shifted products can be more expensive
than direct point-support enumeration at deep levels.  Under the explicit
bound, WHT wins on `0/0/0/0/5/6` levels for 15/64/72/128/256-bit; the total
mask/tensor cost remains dominated by the high-level direct/K_D-bound
terms:
```
direct conv total log2: 5261.62 / 11796.79 / 12277.12 / 16894.50 / 24110.42
WHT conv total log2:    6134.22 / 13346.82 / 13875.60 / 18943.93 / 26762.10
best conv log2:         5261.62 / 11796.79 / 12277.12 / 16894.50 / 24110.42
```

## 3. Explicit bit-cost model and results

Let `L=ceil(log2 p)`.  The declared schoolbook model charges one field
multiplication at most `2L²+L` bits and one field addition `2L` bits.
For `R=F_p⊕⊕_{i=1}^4 F_p ε_i` (`c=4`, `ε_i ε_j=0`), one ring
multiplication costs `9` field multiplications + `4` field additions, one
ring addition `5` field additions, and a ring inversion is bounded by
Fermat exponentiation plus `c` epsilon projections.  The exact formulas for
`K_D` row construction, direct/WHT convolution, previous-term subtraction,
pivot solving, shortest-term evaluation, storage, and input `I` are in
`rows[*].explicit_cost_model` in the JSON; no `O_81(1)` or hidden Fvol
constant appears in those counts.

**Explicit per-box/route upper bounds (`log2` of bit operations):**

| case | K-row build | convolution best | prev subtraction | shortest eval | solve/pivot | storage | per-box upper | route `3(d+1)` upper |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `p=16477` | 5288.87 | 5261.62 | 2504.31 | 1828.02 | 1712.29 | 5235.43 | 5288.87 | 5292.04 |
| 64-bit | 11821.95 | 11796.79 | 5371.32 | 4054.01 | 3898.38 | 11739.52 | 11821.95 | 11825.85 |
| 72-bit | 12304.28 | 12277.12 | 5578.10 | 4216.35 | 4058.71 | 12219.69 | 12304.28 | 12308.19 |
| 128-bit | 16908.93 | 16894.50 | 7588.43 | 5795.04 | 5604.36 | 16804.52 | 16908.93 | 16913.32 |
| 256-bit | 24146.92 | 24110.42 | 10578.19 | 8236.54 | 8012.35 | 24011.52 | 24146.92 | 24151.31 |

The dominant term is the literal dense `K_D` row-block construction
(`rows_needed=min(2^m b_D, b_D²)`, `b_D·b_{2D}²` coefficients and
`D`-factor polynomial multiplication); the second term is the direct
shifted/support-pruned convolution.  At 256-bit, `K_row_build` exceeds the
convolution best by ~36 log2 bits.

**Dense-table lower bounds (independent of the explicit upper-bound
constants):**

| case | `b_D` at `D_last` bits | `b_D` at `D_term` bits | one K-row-block bits (`log2`) | one terminal vector storage (`log2` bits) | all-mask terminal vector (`log2` bits) | rho reference bit-ops (`log2`) |
|---|---:|---:|---:|---:|---:|---:|
| `p=16477` | 1686 | 1766 | 5219.43 | 1771.40 | 1786.40 | 21.36 |
| 64-bit | 3846 | 3926 | 11701.52 | 3933.50 | 3970.50 | 50.01 |
| 72-bit | 4006 | 4086 | 12181.69 | 4093.66 | 4130.66 | 54.35 |
| 128-bit | 5526 | 5606 | 16742.52 | 5614.50 | 5675.50 | 84.01 |
| 256-bit | 7926 | 8006 | 23943.52 | 8015.50 | 8082.50 | 150.00 |

Here `rho` is compared in bit-op units by discounting `√r` group steps
with `32` field multiplications per group op (`log2 ≈ p_bits/2 + 22` at
256 bits).  The lower bounds are table/row-block-size lower bounds for the
literal generic `a=81` formal algorithm, not claims about a structured
product-frame representation.

## 4. 15/64/128/256-bit crossover verdict

**No crossover under the literal dense `a=81` formal model.**

- **15-bit (`p=16477`):** explicit per-box upper `2^5288.87` bits
  (`route 2^5292.04`), dense lower `2^5219.43` K-row-block bits /
  `2^1771.40` one-vector bits, versus rho reference `2^21.36` bits. **No.**
- **64-bit:** upper `2^11821.95` (`route 2^11825.85`), lower `2^11701.52` /
  `2^3933.50`, versus rho `2^50.01`. **No.**
- **128-bit:** upper `2^16908.93` (`route 2^16913.32`), lower `2^16742.52` /
  `2^5614.50`, versus rho `2^84.01`. **No.**
- **256-bit:** upper `2^24146.92` (`route 2^24151.31`), lower `2^23943.52` /
  `2^8015.50`, versus rho `2^150.00`. **No.** The `4^m=2^134` D=1 pair
  count alone is already `2^6` above `2^128` rho steps; shift pruning lowers
  the total pair count to `2^138.35` and WHT gives an exact `4^m→O(m2^m)`
  mask transform, but neither removes the literal `a=81` degree/K_D
  materialization costs.

The finite arithmetic checks are exact; the above bit-cost upper bound is
for the declared schoolbook dense model and is `Supported`, not a measured
benchmark.  No asymptotic or 256-bit cryptographic-break claim is made.

## 5. Frontier versus legacy baseline (chair correction)

Per the chair's correction, the committed `e3b2b8a` numbers
(`7231×r²` route total field work and `_apply_kd 2946×r²` at `r=1087`)
are **legacy integrated-path baseline only**, not measurements of the new
`47755f8`/fusion frontier.  The current finite frontier evidence is:

- `47755f8` jet-CP exact five-channel parity on `p=19/37/67/313`, cutoff
  `H=16`: D1 `521` jet pairs, `61` final jets, `277` final channel-equivalent
  components; sparse K-row nonzeros are curve-dependent (`7,312/468/64` on
  p19/p67/p313 and `27,760/1,332/128` on p37 as audited in `a4f2e2d`).
- This is a product-frame specialization and finite cutoff test; it does not
  instantiate the generic `a=81` `binom(D+80,80)` formal table, the
  `2^m` mask-pair / `2l+2` interval recursion, or a 15/64/128/256-bit
  full-route cost.  The active `s4-k4-jet-contraction-fusion` task is not
  yet a committed full-schedule measurement.

## 6. Theorem-to-implementation gap list and next gate

1. **`K_D` construction:** literal Section-2.1 dense multiplication costs
   `D^{O(81)}` (explicit `S_D` above); product-frame/jet-CP sparse rows are
   a different structured model and are only verified in finite parity.
2. **Mask/WHT cost:** the shift prune `P_D` and WHT coboundary transform are
   exact, but the shifted T range makes dense WHT more expensive than the
   support-pruned direct path in our explicit bound; sparse polynomial
   multiplication is not yet implemented.
3. **Preprocessing outside the box table:** Schoof point count, Section-3
   residue-weight linear algebra, geometry/frames, and output lattice search
   are additional costs; the JSON `input_I_bits` only bounds input data size.
4. **Hidden constants:** formal.tex still omits explicit constants in
   `Fcost`/`Fvol`; our `V_tight`, K/convolution/support bounds are a
   conservative explicit replacement, not a proof of tight constants.
5. **Frontier instantiation:** no code yet combines exact sparse/jet-CP
   contraction-fusion, shift-pruned/WHT mask processing, and a measured
   15/64/128/256-bit total cost.

**Single next implementation gate (`Lp-FRONTIER-81`):** instantiate the
product-frame/jet-CP contraction-fusion provider at the actual 81-coordinate
formal schedule (using either exact shift pruning or the WHT mask loop),
and verify exact output plus total bit cost on `p=16477` and one standardized
64/128/256-bit curve.  Until then the explicit dense schedule above is the
only auditable bound; `Lp[1/2,O(1)]` remains a proof-sketch claim, and the
frontier 256-bit crossover is `Blocked`.

## 7. Receipt

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  scripts/s4_formal_lp_explicit_81.py \
  --write-json reports/s4-formal-lp-explicit-81.json
```

- Exit `0`; wall `7.40 s`; parent/child peak RSS `115,120 KiB`.
- Tool versions: Python `3.14.10`, SymPy `1.14.0`, NumPy `2.5.5`,
  python-flint `0.9.0`.
- Input hashes: `formal.tex` `ef3a31eb…3728`, `formal-results.txt`
  `0eb51e23…eecc`, `check_formal.py` `39043baa…1cd7`,
  `s4_formal_lp_scaling_gate.py` `246c2d72…0c71`.
- `formal-results.txt` verified byte-exact `6/6`, child wall `0.484 s`.
- The 11 code checks all pass: formal baseline, prototype cross-check,
  `e` identities, MITM pair counts, coordinate/support counts, WHT
  identity, `V_tight≤V_loose`, and all rho comparisons.
- JSON SHA-256: `efeca395daa36847bd1203ac312b34b68b21188ab568afd312aa8ac315edb6de`;
  logical receipt SHA-256: `0f5e7f73f1f8ec93f2af4ebb84af48b7bfa9cd51faada7289aa2554bb22f4e8e`.

## 8. Limits

- Exact cost numbers are conservative dense-model upper bounds (and
  dense-table lower bounds) under the declared schoolbook bit-cost model;
  they are not a measured 15/64/128/256-bit benchmark.
- `V_tight` is an explicit audited upper bound from the paper's stated
  pointwise inequalities, not a claim that the bound is tight.
- `rho` comparison is a bit-op reference with a declared 32-field-mult per
  group-op discount, not an asymptotic crossover proof.
- Frontier `47755f8` jet-CP/contraction-fusion is finite/specialized and
  remains unmeasured at the full formal schedule.
