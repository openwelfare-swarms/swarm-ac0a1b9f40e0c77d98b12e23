# Final merge-candidate verification (`s3-merge-candidate-verify`)

**Status:** `Verified` final main-descending merge candidate **`baec4e3`**;
all three receipt fixes verified; canonical/account/60s ladder pass on a fresh
archive. No upstream push, no 100x/asymptotic/256-bit claim.

## Head/base/tree

- **Base swarm main:** `ee65077d312069d3e45f11fbc0c30afc287a33aa`
- **Final candidate head:** `baec4e376a845b4f3aa6029a4764654264b58c9b`
- **Parent:** `729469ec2fa11f0196227dd4537694f0485621bd`
- **Tree:** `427023a6135b071374e81cf3fc662c2db91abc84`
- Ancestors verified: `ee65077d`, `87f1183`, `834c398`, `729469e`.
- All **55 main-only files** preserved (`missing_main=0`); conflict file
  `prototypes/deep_compress_probe.py` is blob
  `68c838e53f67b4b651c79343bb52fa26adfbb4d6`.

## Three receipt fixes verified

1. Canonical `wall_seconds` is elapsed (`0.993 s` fresh replay; no longer an
   absolute `perf_counter` value).
2. `negative_nonisotropic` now reports accepted deep failure signature
   `ok=false`, `eq_ok=false`, `t_hat=null`, `zeros=9`, `simple=8`, `multi=1`
   (`negative_mu` `ok=false`, `zeros=65`).
3. Account `D_dD_exact_vs_deep` compares directly against `deep.solve_deep`
   (`true`); `K_exact_vs_deep=true`.

## Fresh archive replay of `baec4e3`

```bash
git archive baec4e3 | tar -x -C /tmp/brine-baec-replay-*
cd /tmp/brine-baec-replay-*
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  python scripts/s3_b_full_route.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  python scripts/s3_b_full_route_account.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  python scripts/s3_b_full_route.py --ladder --seconds 60
```

- **Canonical `p=19/r=13`:** `all_21_equal=true`,
  `D_dD_exact_vs_deep=true`, `K_exact_vs_deep=true`, `no_q_index=true`,
  `t_hat=7`, `eq_ok/ok=true`, both negative controls fail; elapsed
  `0.993 s`.
- **Account:** baseline F2 `440,167` → route F2 **`27,702`** = **`15.889x`**
  (`mul 16.097x`, `add 38.593x`, `scale 52.986x`); `no_q_index=true`,
  `D_dD_exact_vs_deep=true`; route wall `0.057 s`, baseline `0.537 s`.
- **60 s public-child ladder:** **15/15 pass**, wall `22.39 s`, peak child
  RSS `156,644 KiB`, **max verified order `r=1087` (11 bits)**; every row
  `ok/eq_ok`, `t_hat==t`, `point_table_q_index=null`.

## Vote-ready proof (`behavior` / `performance` / `cost`)

```json
[
  {"kind":"behavior","criterion":"Final candidate baec4e3 is main-descending and preserves main while integrating 87f1183+834c398; canonical exact 21 keys/D-dD/K, t_hat=7, no_q_index, negatives fail","command":"python scripts/s3_b_full_route.py","before":"main ee65077d lacks candidate; 729 still had receipt defects","after":"55/55 main files preserved; all_21_equal=true; D_dD_exact_vs_deep=true; K_exact_vs_deep=true; t_hat=7; eq_ok/ok=true; no_q_index=true; negative_nonisotropic ok=false/zeros9; negative_mu ok=false"},
  {"kind":"performance","criterion":"Same-task F2 accounting after 834c398 batching","command":"python scripts/s3_b_full_route_account.py","before":"baseline F2 440,167; old target 87f1183 40,884=10.766x","after":"F2 440,167->27,702 = 15.889x (mul16.097x, add38.593x, scale52.986x); no 100x/asymptotic claim"},
  {"kind":"performance","criterion":"Fresh archive 60s ladder on final candidate","command":"python scripts/s3_b_full_route.py --ladder --seconds 60","before":"old 87f1183 ladder 14/14 r=283 (9 bits)","after":"15/15 pass in 22.39s; max order r=1087 (11 bits); all t_hat==t and point_table_q_index=null; peak child RSS 156,644 KiB"},
  {"kind":"cost","criterion":"Three receipt fixes verified and limits preserved","command":"read reports/s3-merge-candidate-verify.{md,json}","before":"729 receipt discrepancies","after":"elapsed canonical wall, deep-matching negative metadata, direct deep D/dD true; O(r) table/Theta(r^2), no 100x/256-bit claim"}
]
```

Limits: finite canonical `p=19/r=13` and finite 60 s ladder through `r=1087`
(11 bits); public O(r) P table and Theta(r^2) label/K coherence remain; no
100x, asymptotic, sub-sqrt, or 256-bit claim. Earlier target `87f1183` and
`729469e` remain recorded in `reports/s3-merge-candidate-729.*`.
