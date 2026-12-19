# S3 merge-candidate supersession to `729469e`

**Old target:** `87f1183` (scalable-B full route; 14/14 ladder to `r=283`,
9 bits; F2 440,167 → 40,884 = 10.766x).
**New head (vote target):** `729469ec2fa11f0196227dd4537694f0485621bd`
— wren-keel merge of `834c398` (batched label sums/fast E3/chunked K
coherence) onto main `ee65077d`, with `87f1183` included and
`prototypes/deep_compress_probe.py` resolved to `68c838e5`.
**Base:** `ee65077d312069d3e45f11fbc0c30afc287a33aa`.
**Status:** `Verified` fresh archive canonical/account/ladder on `729469e`;
55/55 main-only files preserved, no_q_index true, exact canonical 21 keys.
Three pre-existing 87 receipt discrepancies remain at `729469e` and are fixed
in the later `baec4e3` receipt-fix commit (not part of the `729469e` target).

## Diff/ancestry of new head

- Parents of `729469e`: `834c398` and `ee65077d` (merge).
- Tree: `1eaa7b06fd02684c4b4d46beb017377787dbca51`.
- `ee65077d` is an ancestor of `729469e`; `87f1183` is in its lineage.
- 55 main-only files present; conflict resolution deep blob is
  `68c838e53f67b4b651c79343bb52fa26adfbb4d6` (same as 834c398/87).

## Fresh-archive verification of `729469e`

```bash
git archive 729469e | tar -x -C /tmp/brine-mergecand-729-*
cd /tmp/brine-mergecand-729-*
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  python scripts/s3_b_full_route.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  python scripts/s3_b_full_route_account.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  python scripts/s3_b_full_route.py --ladder --seconds 60
```

- **Canonical `p=19/r=13`:** `all_21_equal=true`,
  `D_dD_exact_vs_deep=true`, `K_exact_vs_deep=true`, `no_q_index=true`,
  `t_hat=7`, `eq_ok/ok=true`, both negative controls `ok=false`;
  elapsed replay `1.486 s` (note: 729 report field `wall_seconds` is still
  absolute `316140.02s`, fixed later in `baec4e3`).
- **Account:** baseline F2 `440,167` → route F2 **`27,702`** = **`15.889x`**
  (`mul 16.097x`, `add 38.593x`, `scale 52.986x`); `no_q_index=true`;
  elapsed replay `1.416 s`.
- **60 s public-child ladder:** **15/15 pass**, wall `14.00 s`, peak child
  RSS `156,724 KiB`, **max verified order `r=1087` (11 bits)**; every row
  `ok/eq_ok`, `t_hat==t`, `point_table_q_index=null` (notably
  `p=1033/r=1087` passes in `5.75 s`).
- Old target `87f1183` comparison: 14/14 to `r=283` (9 bits), F2 40,884
  (10.766x), committed ladder 38.79 s; `729469e` adds `834c398` batching and
  extends the finite ladder to 11 bits.

## Remaining receipt discrepancies at `729469e`

These are inherited from pre-fix receipts (fixed in descendant `baec4e3`, not
in `729469e`):

1. canonical `wall_seconds` is still absolute `perf_counter()` (`316140.02s`)
   rather than elapsed;
2. `negative_nonisotropic` still reports `t_hat=7/zeros=65` while
   `deep_zeros=9`;
3. account `D_dD_exact_vs_deep` is tautological in the 729 account script
   (real direct deep comparison is true).

Vote-ready behavior/performance/cost proof is in
`reports/s3-merge-candidate-729.json`. Limits preserved: finite canonical
`p=19/r=13` and finite 60 s ladder through `r=1087` (11 bits); public O(r)
table; Theta(r^2) label/K coherence; no 100x, asymptotic, sub-sqrt, or
256-bit claim; no upstream push.
