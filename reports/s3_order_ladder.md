# S3 matched prime-order ladder (\`s3-order-ladder\`)

- **Status:** \`Verified matched-prime-order ladder\`; **largest verified matched order = 32 bits** (\`p=2148484381\`, \`r=2148560233\`, both 32 bits). No 64/128/256-bit recovery claim; no 256-bit claim.
- **Probe:** \`scripts/s3_order_ladder.py\`; isolated public-input child \`prototypes/order_solver.py\`; exact route \`prototypes/order_ladder_route.py\` (BSGS plane indices + exact HNF/LLL norm-r extraction); fixture validation \`scripts/validate_order_ladder_curves.sage\`.
- **Curve construction:** SageMath 10.10, short Weierstrass \`y^2=x^3+2\`, prime group order \`r\` of the same bit length as \`p\`. All six curves 8,16,32,64,128,256 bits are validated with \`r=#E(F_p)\`, prime and matching bit length.
- **Budget:** 60 min / 3 GiB RSS. Actual run: 4.05 s, peak child RSS 90,004 KiB.
- **Operation model:** parent generates fresh \`t\` outside; isolated child receives only \`(p,A,B,P,Q,r)\`; exact Fp arithmetic; BSGS finds the eight plane points' P-indices (O(sqrt r) memory/time), exact HNF+LLL finds norm-r vector, columns give orthogonal quaternion \`B\`; parent independently checks \`[t_hat]P=Q\`.

## Matched p/r ladder

| field p | p bits | order r | r bits | log2 r | sqrt-r security bits | BSGS baby steps | result | t_hat verified |
|---:|---:|---:|---:|---:|---:|---:|---|---|
| 139 | 8 | 163 | 8 | 7.35 | 3.67 | 13 | pass | yes |
| 33211 | 16 | 33349 | 16 | 15.03 | 7.51 | 183 | pass | yes |
| 2148484381 | 32 | 2148560233 | 32 | 31.00 | 15.50 | 46,353 | pass | yes |
| 9223372037854778803 | 64 | 9223372043186831161 | 64 | 63.00 | 31.50 | 3,037,000,502 | budget obstruction | no attempt |

- At 8-bit matched order \`p=139/r=163\`, the full structural route (frames, K, To, étale, 21 keys, negatives not needed here) also passes: \`zeros=65, simple=32, multi=33, ratio_groups=4, rank_To=16, K_bad=0, derivative_bad=0, etale x=4/geometric=9, B_zero_ok, norm_ok, t_hat=20\`.
- At 16/32-bit matched order, exact recovery is the minimal structural B route (q, orthogonal quaternion B, q in plane, \`[t_hat]P=Q\`); full D_L/K/To route would cost O(r^2)/O(p) and was not run.
- At 64 bits, BSGS preflight requires ~3.037e9 baby steps (~3 GiB+ and >60 min), a reproducible budget obstruction; 128/256-bit curves are constructed and validated but recovery is not claimed.

## Exactness / limits

- Parent verifies every passing rung's fresh \`t\` by \`[t_hat]P=Q\`; child output is `orth_ok=true`, `q_in_plane=true`, `eq_ok=true`.
- BSGS uses O(sqrt r) time and memory; for 32-bit r it takes 0.84 s locally. The 64-bit failure is a budget obstruction, not a mathematical impossibility.
- No 256-bit or asymptotic claim; field bits and order bits are reported separately.

## Reproduce

```bash
source /home/majorplayer/Projects/owf-curve-setup/env.sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s3_order_ladder.py
sage scripts/validate_order_ladder_curves.sage
```

Artifact: \`reports/s3-order-ladder.json\` (SHA-256 \`017b138264ea14c23667901dc30451975183a443cf9fecf17a0256ba2207cc36\`).
