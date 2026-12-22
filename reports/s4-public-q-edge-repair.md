# s4-public-q-edge-repair

Status: **Supported, not verified (independent replay pending): Q=-P lift and r=1mod4 duplicate-projective-line fourth-root Q repaired; public full_box Fseries route exact on every edge Q for p19..p313,p1033,p15; no fallback.**

- Script: `scripts/s4_public_q_edge_repair.py` (sha256 `252814d484242b44dc320a30e873b84db5b0db2e6b87504d97394abfa5d0660c`)
- Checks: `PASS`; wall `127.22s`; peak RSS `316052 KiB`

| curve | t (fourth root) | t_hat | [t]P=Q | keys/DdD/K/B | forbidden 0/0/0/0 | orbit 405 match | wall |
|---|---:|---:|---|---|---|---:|---:|
| canonical_p19_r13 | 1 | 1 | True | True | 0/0/0/0 | True | 0.34s |
| canonical_p19_r13 | 5 | 5 | True | True | 0/0/0/0 | True | 0.50s |
| canonical_p19_r13 | 8 | 8 | True | True | 0/0/0/0 | True | 0.49s |
| canonical_p19_r13 | 12 | 12 | True | True | 0/0/0/0 | True | 0.50s |
| larger_p37_r31 | 1 | 1 | True | True | 0/0/0/0 | True | 0.58s |
| larger_p37_r31 | 30 | 30 | True | True | 0/0/0/0 | True | 0.58s |
| larger_p67_r73 | 1 | 1 | True | True | 0/0/0/0 | True | 0.55s |
| larger_p67_r73 | 27 | 27 | True | True | 0/0/0/0 | True | 0.38s |
| larger_p67_r73 | 46 | 46 | True | True | 0/0/0/0 | True | 0.59s |
| larger_p67_r73 | 72 | 72 | True | True | 0/0/0/0 | True | 0.44s |
| larger_p313_r349 | 1 | 1 | True | True | 0/0/0/0 | True | 0.64s |
| larger_p313_r349 | 136 | 136 | True | True | 0/0/0/0 | True | 0.65s |
| larger_p313_r349 | 213 | 213 | True | True | 0/0/0/0 | True | 1.04s |
| larger_p313_r349 | 348 | 348 | True | True | 0/0/0/0 | True | 1.07s |
| larger_p1033_r1087 | 1 | 1 | True | True | 0/0/0/0 | None | 2.39s |
| larger_p1033_r1087 | 1086 | 1086 | True | True | 0/0/0/0 | None | 2.16s |
| p15_p16477_r16693 | 1 | 1 | True | True | 0/0/0/0 | None | 9.98s |
| p15_p16477_r16693 | 5349 | 5349 | True | True | 0/0/0/0 | None | 8.58s |
| p15_p16477_r16693 | 11344 | 11344 | True | True | 0/0/0/0 | None | 9.52s |
| p15_p16477_r16693 | 16692 | 16692 | True | True | 0/0/0/0 | None | 13.49s |

## Direct root-cause controls

- Q=-P lift: `R=O` accepted with unit origin frame; K6/dual controls pass; `_fdual` matches periodic frames.
- r=1 mod 4 edge Q: duplicate projective `(vmod,wmod)` lines are detected and every `G` permutation is a bijection.
- Perturbed non-edge Q controls: [{'curve': 'canonical_p19_r13', 't': 2, 'exit_code': 0, 't_hat': 2, 't_hat_equals_t': True, 'verify': {'t_hat_P_equals_Q': True}}, {'curve': 'larger_p37_r31', 't': 7, 'exit_code': 0, 't_hat': 7, 't_hat_equals_t': True, 'verify': {'t_hat_P_equals_Q': True}}, {'curve': 'larger_p67_r73', 't': 11, 'exit_code': 0, 't_hat': 11, 't_hat_equals_t': True, 'verify': {'t_hat_P_equals_Q': True}}]

No fallback to orbit/direct81; every edge 405 contracts exactly to its D/dD; p19..p313 also match the independent orbit 405 oracle (p1033/p15 have no independent orbit 405 oracle in this gate); no 64-bit or sub-r^2 field-op claim.
