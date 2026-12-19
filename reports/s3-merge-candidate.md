# S3 merge candidate receipt (`s3-merge-candidate`)

**Candidate:** `15096a819fa34b776f0a75bf852b5f032445535b`
— a real merge commit with parents `ee65077d` (swarm main) and `87f1183`
(accepted scalable-B full route). **Status:** `Verified` conflict-resolved
candidate; 55 main-only files preserved, one conflict resolved by taking 87's
`prototypes/deep_compress_probe.py` blob `68c838e5`, three receipt
discrepancies fixed without changing positive counts/behavior. No 100x,
asymptotic, or 256-bit claim.

## Merge construction and diff

```bash
git switch -c work/brine-merge-candidate ee65077d
git merge --no-commit --no-ff 87f1183
git show 87f1183:prototypes/deep_compress_probe.py > prototypes/deep_compress_probe.py
# apply receipt fixes (scripts/s3_b_full_route.py, account script) and commit
```

- Candidate parents: `ee65077d312069d3e45f11fbc0c30afc287a33aa` and
  `87f11837c722defd0943dc4698f38149e5f50bb6`.
- Candidate tree: `186f79b2554eb379646160fcc713069288d208ce`.
- Diff main → candidate: **13 files changed, 3,803 insertions, 6 deletions**
  (the 87-only scripts/receipts plus conflict-resolved deep file and updated
  route receipts).
- **All 55 main-only files preserved** (`missing_main_files=[]`).
- **12 head-only files added** (the 87f1183 scripts/reports).
- Conflict: only `prototypes/deep_compress_probe.py` add/add; resolved to
  87 blob `68c838e53f67b4b651c79343bb52fa26adfbb4d6`.

## Receipt fixes applied

1. Canonical `s3_b_full_route.py` `wall_seconds` is now elapsed suite time
   (`1.089 s` fresh candidate replay), not absolute `perf_counter()`.
2. `negative_nonisotropic` now follows the accepted deep perturbation path
   (`ok=false`, `eq_ok=false`, `t_hat=null`, `zeros=9`, matching
   `deep_zeros=9`) instead of the prior `t_hat=7/zeros=65` signature.
3. `s3_b_full_route_account.py` now computes `D_dD_exact_vs_deep` by direct
   comparison with `deep.solve_deep` (`true`), removing the prior tautological
   `full.solve_public(...).get("_D", r["_D"])` check.

## Fresh-archive verification

Fresh `git archive 15096a8` unpacked and run with Python 3.14.10, NumPy 2.5.5,
python-flint 0.9.0, SymPy 1.14.0, single-thread env:

- Canonical `p=19/r=13`: `all_21_equal=true`, `D_dD_exact_vs_deep=true`,
  `K_exact_vs_deep=true`, `no_q_index=true`, `t_hat=7`, `eq_ok/ok=true`,
  `negative_nonisotropic.ok=false` (`zeros=9`), `negative_mu.ok=false`; wall
  `1.089 s`.
- Account: F2 `440,167 → 40,884` = **`10.7662410723x`** (`mul 11.358x`,
  `add 12.274x`, `scale 28.431x`); `no_q_index=true`,
  `D_dD_exact_vs_deep=true`.
- 60 s public-child ladder: **14/14 pass**, wall `41.53 s`, peak child RSS
  `154,872 KiB`, max verified order `r=283` (9 bits); every row `ok/eq_ok`,
  `t_hat==t`, `point_table_q_index=null`.

## Vote-ready ballot proof (`behavior` / `performance` / `cost`)

```json
[
  {"kind":"behavior","criterion":"Conflict-resolved merge candidate 15096a8 preserves main and integrates 87f1183 with 21/21 canonical exactness, D/dD/K, t_hat=7, no_q_index, and negative controls","command":"python scripts/s3_b_full_route.py","before":"main ee65077d lacks scalable-B full route; 87 has deep_compress_probe add/add conflict","after":"55 main-only files preserved; all_21_equal=true; D_dD_exact_vs_deep=true; K_exact_vs_deep=true; t_hat=7; eq_ok/ok=true; no_q_index=true; negative_nonisotropic ok=false/zeros=9; negative_mu ok=false"},
  {"kind":"performance","criterion":"Same-task F2 accounting on candidate","command":"python scripts/s3_b_full_route_account.py","before":"baseline F2 total 440,167","after":"F2 440,167->40,884 = 10.766241x (mul 11.358x, add 12.274x, scale 28.431x); no 100x/asymptotic claim"},
  {"kind":"performance","criterion":"Fresh archive 60s public-child ladder on candidate","command":"python scripts/s3_b_full_route.py --ladder --seconds 60","before":"87 committed 14/14 in 38.79s","after":"14/14 pass in 41.53s; max order r=283 (9 bits); all t_hat==t and point_table_q_index=null; peak child RSS 154,872 KiB"},
  {"kind":"cost","criterion":"Receipt fixes and retained limits","command":"read reports/s3-merge-candidate.{md,json}","before":"three receipt discrepancies in 87f1183","after":"elapsed canonical wall; deep-matching negative_nonisotropic signature; direct deep D/dD comparison; O(r) table/Theta(r^2) and generic sqrt-r barrier preserved"}
]
```

**Limits preserved:** finite canonical `p=19/r=13` and finite 60 s ladder
through `r=283` (9 bits); public `O(r)` P table and `Theta(r^2)` label/K
coherence remain; generic `Omega(sqrt r)` barrier and no sub-`sqrt r`, 100x,
or 256-bit claim. No upstream push.
