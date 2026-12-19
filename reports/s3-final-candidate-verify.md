# Final merge-candidate verification (`s3-final-candidate-verify`)

**Status:** `Verified` final main-descending candidate **`4db063b`**;
carries `87f1183`, `834c398`, all receipt fixes, and the independent replay
receipt. Fresh canonical/account/60 s ladder pass. No upstream push; no 100x,
asymptotic, sub-`sqrt r`, or 256-bit claim.

## Base, old head, new head

- **Swarm main base:** `ee65077d312069d3e45f11fbc0c30afc287a33aa`
- **Old verified head (superseded):** `baec4e376a845b4f3aa6029a4764654264b58c9b`
- **Final vote head:** `4db063b8dc1576adcc02ea3759137819d7f728f1`
  - parent `baec4e3`;
  - tree `3503d0677b39e39ad862853960affc4a1d0975bb`;
  - adds `reports/s3_r2_bottleneck_replay.{json,md}` only vs `baec4e3`.
- **Ancestors:** `ee65077d`, `87f1183`, `834c398`, `729469e`, `baec4e3`.
- All **55 main-only files** preserved (`missing_main=0`); conflict deep blob
  remains `68c838e53f67b4b651c79343bb52fa26adfbb4d6`.

## Receipt fixes and fresh-archive checks on `4db063b`

```bash
git archive 4db063b | tar -x -C /tmp/brine-finalcand-replay-*
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  python scripts/s3_b_full_route.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  python scripts/s3_b_full_route_account.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  python scripts/s3_b_full_route.py --ladder --seconds 60
```

- **Canonical `p=19/r=13`:** `all_21_equal=true`,
  `D_dD_exact_vs_deep=true`, `K_exact_vs_deep=true`, `no_q_index=true`,
  `t_hat=7`, `eq_ok/ok=true`; elapsed wall `0.923 s`; negative controls
  `ok=false` with `negative_nonisotropic` `zeros=9/t_hat=null` (deep-match).
- **Account:** baseline F2 `440,167` → route F2 **`27,702`** = **`15.889x`**
  (`mul 16.097x`, `add 38.593x`, `scale 52.986x`); `no_q_index=true`,
  direct deep `D_dD_exact_vs_deep=true`.
- **60 s public-child ladder:** **15/15 pass**, wall `13.84 s`, peak child
  RSS `156,864 KiB`, max verified order `r=1087` (**11 bits**); every row
  `ok/eq_ok`, `t_hat==t`, `point_table_q_index=null`.

## Vote-ready ballot proof (`behavior` / `performance` / `cost`)

```json
[
  {"kind":"behavior","criterion":"Final candidate 4db063b is main-descending and integrates 87f1183+834c398+receipt fixes+replay receipt; canonical 21/21 + D/dD/K/no_q_index/negatives","command":"python scripts/s3_b_full_route.py","before":"main ee65077d lacks candidate; old baec4e3 lacked replay receipt","after":"55/55 main files preserved; all_21_equal=true; D_dD_exact_vs_deep=true; K_exact_vs_deep=true; t_hat=7; eq_ok/ok=true; no_q_index=true; negative_nonisotropic ok=false/zeros9; negative_mu ok=false"},
  {"kind":"performance","criterion":"Same-task F2 accounting on final candidate","command":"python scripts/s3_b_full_route_account.py","before":"baseline F2 440,167; old 87f1183 40,884=10.766x","after":"F2 440,167->27,702 = 15.889x (mul 16.097x, add 38.593x, scale 52.986x); no 100x/asymptotic claim"},
  {"kind":"performance","criterion":"Fresh archive 60s public-child ladder on final candidate","command":"python scripts/s3_b_full_route.py --ladder --seconds 60","before":"old 87f1183 ladder 14/14 r=283 (9 bits)","after":"15/15 pass in 13.84s; max order r=1087 (11 bits); all t_hat==t and point_table_q_index=null; peak child RSS 156,864 KiB"},
  {"kind":"cost","criterion":"Receipt fixes and limits preserved","command":"read reports/s3-final-candidate-verify.{md,json}","before":"old baec4e3 verified head","after":"elapsed canonical wall; negative metadata deep-match; direct deep D/dD true; O(r) table/Theta(r^2); no 100x/256-bit claim"}
]
```

Limits: finite canonical `p=19/r=13` and finite 60 s ladder through `r=1087`
(11 bits); public O(r) P table and Theta(r^2) label/K coherence remain; no
100x, asymptotic, sub-sqrt, or 256-bit claim. Earlier `baec4e3` and `729469e`
targets remain recorded in this receipt and `reports/s3-merge-candidate-729.*`.
