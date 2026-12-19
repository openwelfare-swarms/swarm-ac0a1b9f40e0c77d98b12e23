# S3 bit ladder (\`s3-bit-ladder\`)

- **Status:** \`Verified finite ladder\` (16/16 isolated instances pass; no 256-bit/asymptotic claim).
- **Probe:** \`scripts/s3_bit_ladder.py\` with isolated child \`prototypes/structure_solver.py\` and exact ladder helpers \`prototypes/ladder_route.py\`; receipt \`reports/s3-bit-ladder.json\`.
- **Instance ladder:** one fresh public scalar per rung; solver receives only \`(p,A,B,P,Q,r)\`, parent independently verifies \`[t_hat]P=Q\`.
- **Declared budget:** 75 min wall / 3 GiB RSS. Actual run: 43.3 s / 112,580 KiB peak child RSS; all 16 rungs passed (rungs ordered by field bits, plus one 14-bit field / 9-bit order rung).
- **Maximum verified field bits:** **20** (\`p=528799\`, \`r=31\`, key/order bits 6 on that rung).
- **Maximum verified prime-order/key bits:** **9** (\`p=10039\`, \`r=283\`, \`t=123\`; field bits 14).
- **Operation model:** isolated child; exact \`Fp/Fp2\` arithmetic; structural D/dD route (corrected general formula) with accepted fast K rowgen/RREF, algebraic E[3], point-table/plane-index construction; scope is finite-instance exact recovery, not a bit-operation asymptotic claim.

## Ladder results

| field p | p bits | r | r bits | fresh t | status | wall s |
|---:|---:|---:|---:|---:|---|---:|
| 37 | 6 | 31 | 5 | 12 | pass | 0.15 |
| 97 | 7 | 13 | 4 | 1 | pass | 0.07 |
| 131 | 8 | 11 | 4 | 1 | pass | 0.19 |
| 263 | 9 | 11 | 4 | 4 | pass | 0.43 |
| 523 | 10 | 13 | 4 | 2 | pass | 0.14 |
| 1051 | 11 | 13 | 4 | 5 | pass | 0.62 |
| 2069 | 12 | 23 | 5 | 2 | pass | 18.90 |
| 4099 | 13 | 37 | 6 | 27 | pass | 0.18 |
| 8221 | 14 | 13 | 4 | 5 | pass | 0.09 |
| 16519 | 15 | 13 | 4 | 5 | pass | 0.12 |
| 32797 | 16 | 31 | 5 | 7 | pass | 0.23 |
| 65551 | 17 | 37 | 6 | 13 | pass | 0.33 |
| 131203 | 18 | 13 | 4 | 5 | pass | 0.61 |
| 262351 | 19 | 19 | 5 | 7 | pass | 0.93 |
| 528799 | 20 | 31 | 5 | 7 | pass | 2.24 |
| 10039 | 14 | 283 | 9 | 123 | pass | 6.85 |

Every passing rung satisfies \`ok=true\`, \`eq_ok=true\`, parent \`[t_hat]P=Q\`, \`zeros=65\`, \`simple=32\`, \`multi=33\`, \`ratio_groups=4\`, \`rank_To=16\`, \`To_symmetric=true\`, \`K_bad_pairs=0\`, \`derivative_bad_pairs=0\`, psi3 squarefree, E3 x-roots 4, geometric points 9, \`B_zero_ok=true\`, \`norm_ok=true\`.

## Explicit limits

The ladder uses scalable exact point-list construction and an explicit O(p log p) Fp2 square-root \`norm_W\` helper in \`ladder_route.py\` solely to avoid p² tables for large p; canonical accepted route/receipts are unchanged. The rungs are finite exact instances; no 256-bit, asymptotic, or cryptographic-curve claim is made. The K rowgen timing at p=2069 includes the accepted p² point enumeration cost; no hidden bit-cost normalization is claimed.

## Reproduce

```bash
source /home/majorplayer/Projects/owf-curve-setup/env.sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s3_bit_ladder.py
```

Artifact: \`reports/s3-bit-ladder.json\` (SHA-256 \`28fd177f158d676393faabf63dbebb0906887eb575bc4681c0aa26ed15139655\`).
