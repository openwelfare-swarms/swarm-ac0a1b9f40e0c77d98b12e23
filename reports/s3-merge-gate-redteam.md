# S3 final merge-gate red-team (`s3-merge-gate-redteam`)

**Recommendation:** `MERGE-READY AFTER ONE EXPLICIT CONFLICT RESOLUTION`
(take `87f1183`'s `prototypes/deep_compress_probe.py` blob
`68c838e53f67b4b651c79343bb52fa26adfbb4d6`) **and receipt fixes**; not a clean
automatic merge. All verified behavior and limits below are accepted finite
results; no 256-bit, 100x, or sub-`sqrt r` claim.

## Exact base / head / diff

- **Base (swarm main):** `ee65077d312069d3e45f11fbc0c30afc287a33aa`
- **Head (accepted candidate):** `87f1183` (full SHA in JSON)
- **Merge base:** `c6702526320e2e1e71e51f3620a4f52ba54dc0d4`
- `git diff --shortstat ee65077d 87f1183`: **68 files changed,
  3,797 insertions, 8,746 deletions** — the large deletion count is because
  `87f1183` descends from an older shared base and omits 55 main-only files
  (S1.1/S1.2/S2 reports, box residue, tests, tooling, etc.). Merging must
  preserve those 55 main files; a fast-forward or replacing main by the 87
  tree would lose them.
- **Only conflicting common file:** `prototypes/deep_compress_probe.py`
  (`add/add` at merge base `c670252`, which lacks the file):
  - main blob `7b38722cbaa0252aee5e34ab99692dd6ab98482d`;
  - head blob `68c838e53f67b4b651c79343bb52fa26adfbb4d6`.
- `git merge-tree $(git merge-base ee65077d 87f1183) ee65077d 87f1183` reports
  exactly that one `CONFLICT (add/add)`; `merge-tree --write-tree` returns
  `rc=1` with candidate tree `1281564c...`.
- Recommended resolution: take the 87 blob `68c838e53f67b4b651c79343bb52fa26adfbb4d6`
  (main's deep base plus `_sqrt_mod`, O(p log p) `_points`, large-p pair
  sampling, and `analytic_dl`), preserve all 55 main-only files, and add the
  12 87-only files (`scripts/s3_b_full_route*.py`, `scripts/s3_scalable_b.py`,
  `scripts/s3_runtime_architecture.py`, related reports).
- Independent resolution smoke: main tree + 12 head-only files + 87 deep blob
  reproduces `all_21_equal=true`, `D_dD_exact_vs_deep=true`,
  `K_exact_vs_deep=true`, `no_q_index=true`, `t_hat=7`, `ok/eq_ok=true`.

## Fresh canonical / account / ladder checks (from `git archive 87f1183`)

Commands run in `/tmp/brine-mergegate-87-*` with pinned single-thread env:

| check | result | wall |
|---|---|---:|
| `python scripts/s3_b_full_route.py` | `all_21_equal=true`, D/dD/K exact, `t_hat=7`, `eq_ok/ok=true`, `no_q_index=true` | 1.381 s |
| `python scripts/s3_b_full_route_account.py` | F2 `440,167 → 40,884` = `10.766241x`; mul `11.358x`, add `12.274x`, scale `28.431x`; `no_q_index=true` | 1.363 s |
| `python scripts/s3_b_full_route.py --ladder --seconds 60` | **14/14 pass**, `max_order=283` (9 bits), all rows `ok/eq_ok`, `t_hat==t`, `point_table_q_index=null`; peak child RSS `152,948 KiB` | 57.390 s (within 60 s; committed run 38.79 s) |

The ladder wall varies materially with host load (38.79–57.39 s observed) but
every row passes under the 60 s cap. Accepted `4dd1efc` and `aa8bee6` replays
agree on exact counts and invariants; see their receipts for the two earlier
runs.

## Scaling and barrier audit

- **Randomized/unseen gate (`b8d27e5`):** 15 fresh prime-order curves at
  `r=31,37,73,139,283` (3 each), prior fixtures excluded; all 15 exact 21-key
  equality and parent `[t_hat]P=Q`; F2 baseline/structural ratio rises
  `8.69x → 28.56x` (`min 8.692, max 28.566`, slope `5.533` vs `log2 r`,
  `max/min=3.287`). Finite gate 5/5; asymptotic scaling `Supported, not
  verified`. Independent red-team replay is `ad3d7be`; fresh-archive replay was
  also performed here in `/tmp/brine-random-gate-replay-*`.
- **Generic barrier (`46cb259`):** nonconstant plane index `v_i(t)=av_i+bv_i t`
  is affine-equivalent to `Q=[t]P` (one subtraction, multiplication, inversion
  to recover `t`); in the generic-group model exact DLP needs `Omega(sqrt r)`
  group operations. HNF+LLL and dimension-4 norm-r enumeration are polylog
  after indices, so they do not beat this term.
- **Non-generic j=0 CM (`a1dff8e`):** the CM endomorphism gives a constant
  `sqrt(3)` speedup only; `lambda` is public and t-independent; MOV embedding
  degree is large on 16-bit and 64-bit fixtures (8337, >200000). No sub-`sqrt r`
  algebraic index formula found.
- **Consistency with 87f1183:** 87 retains a public `r`-entry P table (`O(r)`
  memory), three label sums and K coherence remain `Theta(r^2)`. Its `10.766x`
  is a finite F2 adapter-count ratio on canonical `p=19/r=13`, fully compatible
  with the barrier; the 60 s ladder reaches only order `r=283` (9 bits). No
  sub-`sqrt r`, 100x, or 256-bit claim.

## Preserved behavior, risks, and required merge actions

1. **Resolve one conflict explicitly:** `prototypes/deep_compress_probe.py`
   (take 87 blob; preserve 55 main files and add 12 head-only files).
2. **Receipt fixes before or at merge (`s3-b-full-route-receipt-fix`):**
   account `D_dD_exact_vs_deep` is tautological (`r["_D"] == ...get("_D", r["_D"])`
   — real direct deep check is true); canonical `negative_nonisotropic`
   reports `t_hat=7/zeros=65` vs deep `zeros=9`/baseline `t_hat=null`;
   canonical `wall_seconds` is absolute `perf_counter()` rather than elapsed.
3. **Host-dependent ladder wall:** 38.79–57.39 s under the 60 s cap; build in
   margin for slower hosts.
4. **Limits preserved:** finite canonical 21/21 + D/dD/K + negatives;
   no-q_index scalable B; `O(r)` P table and `Theta(r^2)` label/K coherence;
   no full 64-bit 21-key route, no sub-`sqrt r`, no 100x, no 256-bit claim.

## Draft ballot proof (`behavior` / `performance` / `cost`)

```json
[
  {"kind":"behavior","criterion":"Fresh 87f1183 canonical p19/r13 exact 21 keys, D/dD, K, t_hat=7, [t_hat]P=Q, no_q_index and both negatives fail","command":"python scripts/s3_b_full_route.py","before":"main ee65077d lacks the no-q_index scalable-B route","after":"all_21_equal=true; D_dD_exact_vs_deep=true; K_exact_vs_deep=true; t_hat=7; eq_ok/ok=true; no_q_index=true; negative_nonisotropic.ok=false; negative_mu.ok=false"},
  {"kind":"performance","criterion":"Same-task F2 accounting improves canonical full route with no q_index","command":"python scripts/s3_b_full_route_account.py","before":"baseline F2 total 440,167","after":"route F2 total 40,884 = 10.766x (mul 11.358x, add 12.274x, scale 28.431x); no 100x/asymptotic claim"},
  {"kind":"performance","criterion":"Finite 60s public-child ladder passes with no q_index and exact parent equality","command":"python scripts/s3_b_full_route.py --ladder --seconds 60","before":"main has no 60s no-q_index child ladder","after":"14/14 pass in 57.39s replay (38.79s committed); max order r=283 (9 bits); all t_hat==t and point_table_q_index=null"},
  {"kind":"cost","criterion":"Randomized gate and generic barrier consistent with claims","command":"python scripts/s3_decisive_random_gate.py; read b8d27e5/46cb259/a1dff8e","before":"main has no 15-curve randomized gate or barrier audit","after":"b8d27e5 15/15 exact, F2 ratio 8.69->28.56x (slope 5.533 vs log2r); generic barrier Omega(sqrt r), CM constant sqrt(3), no sub-sqrt or 256-bit claim"}
]
```

**Vote recommendation:** **YES** to integrate `87f1183` once the single
`deep_compress_probe.py` conflict is resolved by taking the 87 blob, the 55
main-only files are preserved, and the three receipt discrepancies are fixed
(no change to verified counts/behavior). No upstream push and no overclaim.
