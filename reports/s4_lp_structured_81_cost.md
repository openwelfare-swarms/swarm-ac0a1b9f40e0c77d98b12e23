# Structured 81-coordinate Lp cost and crossover audit

- **Task:** `s4-lp-structured-81-cost`
- **Status:** Supported (explicit structured model, finite counter validation): Tier A dense product-frame, Tier B CP-jet and exact O(r^2) fusion stream all remain above rho at 15/64/72/128/256 bits.
- **Answer:** Replacing the dense generic a=81 table by the verified product-frame K4/jet-CP structure lowers the 256-bit per-box log2 bound from 24146.92 to 3009.89, but no 15/64/128/256-bit rho crossover appears; the best exact fusion stream is O(r^2) and still >2^390 bits above rho at 256-bit.

## 1. What is explicit and unconditional

The exact schedule (`B,d,l,m,M0',H,W_j`) and `V_tight` are reused from
`5eda5e5`.  The product-frame specialization replaces the generic
`b_D=C(D+80,80)` by `q_D^4`, where `q_D=C(D+2,2)` is the degree-D
monomial dimension in one 3-coordinate factor.  The four factor K4 maps
have shape `q_D x q_{2D}^2`; their full tensor product has shape
`q_D^4 x q_{2D}^8`.  Tier A is an unconditional bound using the
factorized dense product-frame vectors.  Tier B additionally exploits
the CP-jet rank-one table representation and the cap
`J_D=min(prod_i(c0_i+c1_i), (L_D+1)V q_D^4)`.

The five-channel jet-CP cost per child jet pair is
`1 + 12 q_{2D}^2(1+q_D) + 8q_D` field multiplications (four factors,
three matvecs per factor, input outer products, and normalization),
plus at most four F_p inversions for normalization.

## 2. Crossover at 15/64/72/128/256 bits

All quantities below are `log2` bit-operation upper bounds.  `fusion` is
the conservative `r<4p` fusion stream; `rho` uses `r<4p` and 32 F_p
multiplications per group operation.

| case | B | d | m | H bits | dense 5eda5e5 route | Tier A route | Tier B route | fusion `390r^2` | rho ref |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| p16477_15bit | `2^9` | 2 | 15 | 27 | 5292.04 | 1098.34 | 408.28 | 52.65 | 21.87 |
| 64bit_prevprime | `2^21` | 4 | 37 | 54 | 11825.85 | 2022.09 | 1349.84 | 157.53 | 51.01 |
| 72bit_prevprime | `2^22` | 4 | 37 | 56 | 12308.19 | 2084.87 | 1390.33 | 173.86 | 55.35 |
| 128bit_prevprime | `2^31` | 6 | 61 | 75 | 16913.32 | 2727.71 | 2355.06 | 288.01 | 85.01 |
| 256bit_prevprime | `2^46` | 6 | 67 | 105 | 24151.31 | 3557.44 | 3014.28 | 546.00 | 151.00 |

Every rung remains far above rho under both structured table models
and under the exact streamed fusion formula.  The `fusion` column is
scaled by the same `3(d+1)` route multiplier; even without that
multiplier the shortfall is hundreds of bits at 256-bit.

### Dominant terms

- `p16477_15bit`: Tier A dominant `prev_sub` (1095.17 bits); Tier B dominant `prev_sub` (405.11 bits); best fusion `49.48` bits.
- `64bit_prevprime`: Tier A dominant `prev_sub` (2018.18 bits); Tier B dominant `prev_sub` (1345.93 bits); best fusion `153.62` bits.
- `72bit_prevprime`: Tier A dominant `prev_sub` (2080.97 bits); Tier B dominant `prev_sub` (1386.43 bits); best fusion `169.96` bits.
- `128bit_prevprime`: Tier A dominant `prev_sub` (2723.32 bits); Tier B dominant `prev_sub` (2350.66 bits); best fusion `283.61` bits.
- `256bit_prevprime`: Tier A dominant `prev_sub` (3553.05 bits); Tier B dominant `prev_sub` (3009.89 bits); best fusion `541.61` bits.

At 15-bit the known fixture `r=16693` gives the exact same order
(`390 r^2` F_p ops); the conservative `r<4p` upper bound is tabulated.
At 256-bit the best known structured/fusion route is still at least
`2^390` bit operations above the rho reference, so the 256-bit
crossover is **Blocked**, not proved.

## 3. Finite counter checks against audited structures

| D | q_D | q_2D | product-frame dim | four Factor blocks | four full blocks | sparse p19/67/313 | sparse p37 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 3 | 6 | 81 | 432 | 1296 | 64 | 128 |
| 2 | 6 | 15 | 1296 | 5400 | 32400 | 468 | 1332 |
| 4 | 15 | 45 | 50625 | 121500 | 1822500 | 7312 | 27760 |

The selected/full entries fix `q_D` and the factorized K4 shape against
`47755f8`/`a4f2e2d` (`432/1296/81`, `5400/32400/1296`, and
`121500/1822500/50625` at D=1/2/4).  Finite sparse nonzero counts are
recorded as empirical headroom only; the formal bound uses the dense
factor blocks.

Even the best finite sparse ratio is small on this scale:
121,500/7,312 = 16.62x at D=4 on p=19/67/313 (4.05 log2 bits), and
121,500/27,760 = 4.38x on p=37.  A constant sparse factor of that size
cannot close the multi-thousand-bit 256-bit gap.

`D1` accepted jet counts are 521 square jet pairs, 61 final jets and
277 channel-equivalent components `[61,52,52,54,58]`; parity is exact
on p=19/37/67/313 (`47755f8`, `a4f2e2d`).  The stream formula is exact
on `r=13,31,73,349`: `3r^2` label terms and `390r^2` F_p ops
(`ead964e`, `a85d4e5`).

### Dense product-frame representation sizes

These are exact sizes of the literal dense product-frame objects, not
general lower bounds for CP-compressed lists:

| case | K4 factor block entry bits | K4 full map entry bits | terminal dense vector entry bits | terminal factor-jet entry bits | rho ref |
|---|---:|---:|---:|---:|---:|
| p16477_15bit | 160.91 | 631.91 | 233.23 | 76.23 | 21.87 |
| 64bit_prevprime | 325.00 | 1282.00 | 473.32 | 154.32 | 51.01 |
| 72bit_prevprime | 337.17 | 1330.17 | 489.49 | 158.49 | 55.35 |
| 128bit_prevprime | 452.00 | 1787.00 | 666.32 | 221.32 | 85.01 |
| 256bit_prevprime | 633.00 | 2508.00 | 913.32 | 288.32 | 151.00 |

## 4. Rank-16 geometry and its cost

Direct canonical check: `rank(T_o)=16`, D_L support `16` nonzero / `65` zero labels, zeros/simple/multi = [65, 32, 33].  The verified D/dD
factor law synthesizes 81 values and 324 derivatives from 16 nonzero
labels after obtaining `c` and `cp`; this removes the full 81-coordinate
label expansion but does not remove the plane/lattice search needed to
obtain `c`/`cp` or the `r^2` streamed contraction.

## 5. Assumptions and limits

- Tier A is an unconditional upper bound for the *product-frame*
  specialization (`q_D^4`), not for the literal generic `binom(D+80,80)`
  table.  No claim that the product-frame substitution equals the full
  generic K_D for arbitrary degree is made.
- Tier B additionally assumes the CP-jet list is kept within the stated
  rank/support cap `J_D`; finite K4 evidence verifies the representation.
  If a dense vector is materialized instead, Tier A is the fallback.
- Sparse K-row nonzero counts are verified only at finite D=1/2/4 and
  are not used as a formal large-D sparsity assumption.
- WHT is a dense product-frame upper bound; it wins only at
  `0/0/0/4/5` low levels (15/64/72/128/256), while direct CP-jet
  pairing dominates the deep levels.
- The fusion formula `390r^2` is an exact finite-loop count, not a
  sub-r^2 or `Lp[1/2,O(1)]` claim.  It is the tightest structured
  operation bound reported here, but remains above rho at all four sizes.
- No 100x, asymptotic, or 256-bit ECDLP claim is made.

## 6. Receipt

- Command: `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s4_lp_structured_81_cost.py --write-json reports/s4-lp-structured-81-cost.json --write-md reports/s4_lp_structured_81_cost.md`
- Seed: `None` (deterministic)
- Python: `3.14.10`; NumPy: `2.5.5`; SymPy: `1.14.0`; python-flint: `0.9.0`
- Wall: `20.025 s`; peak child RSS: `427804 KiB`
- Formal-results exact check: `True` (6/6 lines)

