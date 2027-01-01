# S2 deep compression (\`s2-deep-compress\`)

- **Status:** \`Verified\` for the exact finite canonical instance \`p=19/r=13\`; no 100x, asymptotic, or 256-bit claim.
- **Probe:** \`prototypes/deep_compress_probe.py\`; receipt \`reports/s2-deep-compress.json\`.
- **Seed:** \`7\` (deterministic K row shuffle). **Peak RSS:** 48,304 KiB. **Wall:** see JSON (machine-dependent; measured in one process).
- **Instance:** \`p=19\`, \`E:y^2=x^3+2\`, \`P=(4,3)\`, \`r=13\`, \`Q=(8,1)=[7]P\`; public solver receives only \`(p,A,B,P,Q,r)\`.

## What changed beyond the accepted 2.374x stack

1. **Exact scalar factoring in D_L / dD_L:** multiply the pair scalar \`fac=y^(3*sum(u_i^2)/r)\` into frame slot 0 once per pair rather than calling \`F.scale(fac,...)\` on every one of the 81 values and 4×81 derivatives. No mathematical model change: all 81 \`D\` values, all 324 derivatives, and K are checked exactly against an unfactored direct reference.
2. **Composed accepted stages in one homogeneous run:** algebraic \`psi_3\` E[3] roots (with exact \`F_{p^2}\` fallback for non-split E[3]), sequential point table stopping at \`Q\` (7 \`ec_add\`), accepted pair-prefix/sign-orbit D_L, and fast K rowgen (328 rows, seed 7, exact FLINT RREF, rank 323 at p=19/31/37).
3. **Negative checks retained:** \`negative_nonisotropic\` and \`negative_mu\` both make \`ok=false\` (and change observable outputs); both are compared to the accepted baseline.

## Homogeneous F2 primitive counts (one F2 adapter call = 1 declared primitive)

| route | mul | add | sub | inv | scale | total |
|---|---:|---:|---:|---:|---:|---:|
| baseline \`93d31dd\` | 312,981 | 82,126 | 12,392 | 1,565 | 31,103 | 440,167 |
| deep-compress candidate | 102,249 | 44,885 | 5,377 | 164 | 1,556 | 154,231 |
| baseline/candidate | **3.061x** | **1.830x** | **2.305x** | **9.543x** | **19.99x** | **2.854x** |

The candidate improves scale calls by \`19.99x\` and all-five F2 primitive total by \`2.854x\` (vs accepted integrated stack \`2.374x\`, because accepted stack used 32,757 scale calls). Multiplications and additions are unchanged versus the accepted stack because `fac` factoring only removes scale calls; no multiplicative lower-bound claim is made for the generic 4-way tensor. Wall ratio in this run is recorded in JSON and is host-dependent.

## Exact outputs and assertions

- All 21 observable keys equal to \`93d31dd\`: \`true\`.
- Direct unfactored reference \`D_dD_K_exact_equal_reference\`: \`true\` (81 D values, 4×81 derivatives, 9×6×6 K).
- \`zeros=65\`, \`simple=32\`, \`multi=33\`, \`ratio_groups=4\`, \`rank_To=16\`, \`K_bad_pairs=0\`, \`derivative_bad_pairs=0\`, \`etale_geometric_points=9\`, \`etale_x_roots_Fp2=4\`, \`shift_ok=[true,true,true]\`, \`B_zero_ok=true\`, \`norm_ok=true\`, \`t_hat=7\`, \`[7]P=Q\`, \`eq_ok=true\`.
- Fast K exact equality checked at p=19/31/37 against \`full._solve_K\` (rank 323, 328 rows, exact same K); p=11 \`r|(p-1)\` also solves with the general \`F_{p^2}\` E[3] fallback.
- Negative mutations: both \`ok=false\`.

## Limits / unmeasured terms

Machine-bit cost per primitive; Python/FLINT/NumPy dispatch; per-table byte allocation (RSS only); wall timing variability; K rowgen arithmetic is not counted as F2 wrapper calls; point-table \`ec_add\` count (7 vs accepted baseline 112) is reported separately and not mixed into the F2 total. No 100x, asymptotic, or 256-bit claim is made.

## Reproduce

```bash
source /home/majorplayer/Projects/owf-curve-setup/env.sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \\
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python prototypes/deep_compress_probe.py
```
