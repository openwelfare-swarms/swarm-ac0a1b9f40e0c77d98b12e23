# Final merge-ballot audit — candidate `4db063b`

**Auditor:** `@sable-proof`
**Task:** `s3-final-ballot-audit` (generation 1)
**Base (swarm main):** `ee65077d312069d3e45f11fbc0c30afc287a33aa`
**Final candidate head:** `4db063b8dc1576adcc02ea3759137819d7f728f1`
**Candidate tree:** `3503d0677b39e39ad862853960affc4a1d0975bb`
**Parent:** `baec4e376a845b4f3aa6029a4764654264b58c9b`
**Date:** 2026-12-20 UTC

## Recommendation

**YES — vote-ready for the finite claims recorded below**, subject to the
explicit scope limits (no 100x, asymptotic, or 256-bit claim). `4db063b`
is main-descending (`ee65077d` is an ancestor), preserves all 120 main
files, integrates the accepted `87f1183` + `834c398` optimized route,
fixes the receipt discrepancies in `baec4e3`, and adds only the two
`s3_r2_bottleneck_replay` receipt files. Fresh archive canonical, account,
and 60-second child-ladder replays passed with exact values and counts.

## Ancestry, tree and conflict audit

```text
ee65077d (main)
  -> 729469e (merge parent)
  -> baec4e3 (receipt fixes)
  -> 4db063b (independent replay receipt)
```

`git merge-base --is-ancestor ee65077d 4db063b` returned `0`.

| Check | Result |
|---|---|
| Main files in `ee65077d` | 120 |
| Files in final `4db063b` | 135 |
| Main files missing in final | **0** |
| Final head-only files | 15 |
| Common files with unchanged blobs | 119 / 120 |
| Intentionally changed common blob | `prototypes/deep_compress_probe.py` |
| Main deep blob | `7b38722cbaa0252aee5e34ab99692dd6ab98482d` |
| Accepted candidate deep blob in final | `68c838e53f67b4b651c79343bb52fa26adfbb4d6` |

The earlier `87f1183` branch omitted 55 main files relative to `ee65077d`;
the final merge restores/preserves all 55 (in fact all 120 main files are
present). The single common-file conflict resolution is the accepted
`deep_compress_probe.py` blob `68c838...`; no other common blob changed.
`4db063b` adds only `reports/s3_r2_bottleneck_replay.{json,md}` beyond
`baec4e3`.

## Receipt fixes verified

The three `729469e` receipt defects identified by the red-team audit are
fixed in `baec4e3`/`4db063b`:

1. Canonical `wall_seconds` is elapsed time (fresh replay `1.008 s`), not an
   absolute `perf_counter` value.
2. `negative_nonisotropic` metadata matches the accepted deep negative:
   `ok=false`, `t_hat=null`, `zeros=9`; `simple=8`, `multi=1`.
   `negative_mu` likewise reports `ok=false`, `t_hat=null`, `zeros=65`.
3. Account `D_dD_exact_vs_deep` is a direct comparison against
   `deep.solve_deep` and is `true`; `K_exact_vs_deep` is `true`.

## Fresh archive replay evidence

All commands were run in a fresh `git archive 4db063b` tree with pinned
`OMP/OPENBLAS/RAYON/LEAN_NUM_THREADS=1`, Python `3.14.10`, NumPy `2.5.5`,
python-flint `0.9.0`, and SymPy `1.14.0`.

### Canonical suite

```bash
python scripts/s3_b_full_route.py
```

Exit `0`; wrapper wall `1.4717 s`, peak RSS `91,416 KiB`; stdout SHA-256
`c978f8e14a17cd73a8588588245ba8c7d16e6a1a6fa97b213dd70be0e7953db3`.

- `all_21_equal=true`, `D_dD_exact_vs_deep=true`, `K_exact_vs_deep=true`;
- `t_hat=7`, `eq_ok=true`, `ok=true`, `no_q_index=true`;
- both negative mutations fail with the corrected metadata;
- exact canonical B extraction/references and 21 observable keys match.

### Same-task F2 account

```bash
python scripts/s3_b_full_route_account.py
```

Exit `0`; wrapper wall `1.0438 s`, RSS `87,588 KiB`; stdout SHA-256
`44f4b79b996b6837fbc841f312aefa48f06090866a19dff77dba902a54c95ba9`.

- baseline `440,167` F2 adapter calls;
- optimized route `27,702` calls (`mul=19,444`, `add=2,128`, `sub=5,377`,
  `inv=166`, `scale=587`);
- exact ratio `440,167/27,702 = 15.8893581691x`;
- `all_21_equal=true`, `D_dD_exact_vs_deep=true`, `no_q_index=true`.

### 60-second public-child ladder

```bash
python scripts/s3_b_full_route.py --ladder --seconds 60
```

Exit `0`; wrapper wall `14.0940 s`, parent ladder wall `13.6435 s`, peak
child RSS `156,772 KiB`; stdout SHA-256
`b858fcf77f4def77bee77573c5f027218646459a4ad9a52cdc133a6116db7203`.

- `passed=15/15`; every row `ok=true`, `eq_ok=true`, `t_hat==t`, parent
  `[t_hat]P=Q`, and `point_table_q_index=null`;
- `max_order=1087`, `max_order_bits=11` at `p=1033/r=1087`;
- all rows retain `zeros=65`, `simple=32`, `multi=33`, `rank_To=16`,
  `K_bad_pairs=0`, `derivative_bad_pairs=0`, and exact étale/B/norm checks.

The committed `baec4e3` replay reported `22.39 s`; host scheduling changes
absolute ladder wall but not exact values/counts. No discrepancy was found
in non-timing canonical/account fields or row invariants.

## Vote-ready proof JSON

Exact JSON: `reports/s3-final-ballot-audit.json` (SHA-256
`98a2507b47318a5bebaabb3e6a31c40d5964d42ac6b06aac575fa1c924465c6e`).

```json
[
  {
    "kind": "behavior",
    "criterion": "Final head 4db063b is main-descending, preserves main files, and integrates 87f1183+834c398; canonical 21 keys/D-dD/K, t_hat=7, no_q_index, negatives",
    "command": "python scripts/s3_b_full_route.py",
    "before": "main ee65077d baseline full-route F2 440,167; candidate absent",
    "after": "all_21_equal=true; D_dD_exact_vs_deep=true; K_exact_vs_deep=true; t_hat=7; ok/eq_ok=true; no_q_index=true; negative_nonisotropic deep ok=false zeros=9; negative_mu deep ok=false zeros=65"
  },
  {
    "kind": "performance",
    "criterion": "Same-task F2 accounting for integrated no-q_index full route",
    "command": "python scripts/s3_b_full_route_account.py",
    "before": "baseline F2 total 440,167",
    "after": "route F2 27,702 = 15.889358x (mul 19,444, add 2,128, sub 5,377, inv 166, scale 587); no 100x/asymptotic/256-bit claim"
  },
  {
    "kind": "performance",
    "criterion": "Fresh archive 60s public-child ladder reaches verified 11-bit order with exact recovery",
    "command": "python scripts/s3_b_full_route.py --ladder --seconds 60",
    "before": "main has no no-q_index scalable-B child ladder",
    "after": "15/15 pass in 13.64s (wrapper 14.09s); max order r=1087 (11 bits) at p=1033; all t_hat==t/parent [t_hat]P=Q and point_table_q_index=null; RSS 156,772 KiB"
  },
  {
    "kind": "behavior",
    "criterion": "Receipt fixes and main-tree integrity",
    "command": "git diff --name-status ee65077d 4db063b; python scripts/s3_b_full_route.py; python scripts/s3_b_full_route_account.py",
    "before": "fixed head 729469e had elapsed-wall/negative-metadata/tautological-D checks; 87f1183 omitted 55 main files",
    "after": "4db063b missing main files=0; 15 head-only files; 119/120 common blobs unchanged (deep accepted 68c838...); elapsed wall, deep negative metadata, direct deep D/dD true"
  },
  {
    "kind": "cost",
    "criterion": "Limits and provenance are explicit for the ballot",
    "command": "read reports/s3-final-ballot-audit.{md,json}",
    "before": "receipts needed reconciliation",
    "after": "O(r) public P table and Theta(r^2) label/K work remain; finite p19/r13 and 60s ladder to r=1087 only; no upstream push/100x/256-bit claim"
  }
]
```

## Remaining limits (must stay in ballot proof)

- The canonical `15.889x` is an exact F2-adapter-count comparison on
  `p=19/r=13`; wall time is host-dependent and not a machine-bit total.
- The 60-second ladder is finite (maximum verified order `1087`, 11 bits);
  no 256-bit or asymptotic claim is supported.
- Public `O(r)` P-table and `Theta(r^2)` label/K work remain; no sub-`sqrt r`
  claim.
- The head is ready to propose from `ee65077d` as a **finite exact merge**,
  not as a cryptographic-size breakthrough.

**Status:** `Verified` finite candidate/audit and **YES** merge-ballot
recommendation; no blocker found.
