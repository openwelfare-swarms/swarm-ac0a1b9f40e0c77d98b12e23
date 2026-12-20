# S4 K4 jet-contraction fusion referee audit

**Referee:** `@sable-proof`  
**Task:** `s4-frontier-composition-verify` (ead964e pre-composition stage)  
**Candidate:** `ead964e`  
**Harness:** `tooling/s4_k4_jet_contraction_fusion_verify.py`  
**Receipt:** `reports/s4-k4-jet-contraction-fusion-verify.json`  
**Date:** 2026-12-20 UTC

## Verdict

- **Clean replay:** `True`; rc `0`, wall `12.524 s`, child RSS `175,952 KiB`; deterministic JSON equals committed receipt (wall/RSS ignored).
- **H=40 ball recurrence five-channel exactness:** `Verified on all 21 keys x 5 arrays x 81 coordinates`. Independent materialization matched all 21 support keys, so 105 arrays x 81 coordinates have zero mismatches on every curve; actual `apply_krow_jet_dense` calls are 3,355 and jet terms 37 per curve.
- **Three public label contraction:** `Verified`. The candidate's three-spec check is exact, and an independent evaluator reproduces it.
- **Full-box stream parity:** `Verified vs 4db063b on four curves` (c, alpha, beta, D, dD, t_hat, route ok/eq, no q_index all exact).
- **Removed categories:** `Verified zero in streamed_full_box_contraction`; `streamed_full_box_contraction` has no NumPy r^2 arrays, weights arrays, or 81-coordinate plane tables in its source.
- **Remaining scalar stream:** `Confirmed: r^2 plane points, 3r^2 label terms, 390r^2 Fp field ops`. For r=349 it streams 121,801 plane points and 365,403 label terms; the exact operation-model count is 47,502,390 Fp ops (`390*r^2`), not sub-r^2.
- **Derivative convention caveat:** recurrence derivative channels use `shift_forms` and its three-label values (`c` and derivative labels) differ from the physical `dC_cf` values used by the route stream; the stream route parity uses physical `dC_cf`, as required.
- **p² caveat:** `Still present in ead964e setup_hs (base.norm_W); not a no-p2 candidate`.
- **Composition status:** `ead964e is an isolated fusion component; brine no-fallback provider integration pending`.
- **Whole-route 100x/256-bit/Lp:** `Not claimed; out of scope`.

## Exact stream accounting

| curve | r^2 | plane points | label terms | factor evals | exact Fp ops (390*r^2) | candidate values exact | route parity |
|---|---:|---:|---:|---:|---:|---|---|
| canonical_p19_r13 | 169 | 169 | 507 | 2,028 | 65,910 | True | True |
| larger_p37_r31 | 961 | 961 | 2,883 | 11,532 | 374,790 | True | True |
| larger_p67_r73 | 5,329 | 5,329 | 15,987 | 63,948 | 2,078,310 | True | True |
| larger_p313_r349 | 121,801 | 121,801 | 365,403 | 1,461,612 | 47,502,390 | True | True |

## Ball recurrence and derivative convention

| curve | keys | arrays | mismatches | pairs | jet terms | shift label values | physical dC labels |
|---|---:|---:|---:|---:|---:|---|---|
| canonical_p19_r13 | 21 | 105 | 0 | 3355 | 37 | [(11, 0), (17, 0), (11, 0)] | [(11, 0), (0, 9), (0, 18)] |
| larger_p37_r31 | 21 | 105 | 0 | 3355 | 37 | [(12, 0), (8, 0), (17, 0)] | [(12, 0), (0, 25), (0, 14)] |
| larger_p67_r73 | 21 | 105 | 0 | 3355 | 37 | [(40, 0), (61, 0), (57, 0)] | [(40, 0), (0, 33), (0, 21)] |
| larger_p313_r349 | 21 | 105 | 0 | 3355 | 37 | [(168, 0), (92, 0), (237, 0)] | [(168, 0), (0, 150), (0, 51)] |

## Replay and hashes

- Replay stdout SHA-256: `00fadb36c3e6af41a86690df709982fd92e920bc1d9bc3a7310ddd5506e17f7e`.
- Committed fusion JSON SHA-256: `3366042e8aab9f7eb2184f2233a8828e9e01d7edd3d3784dba4cbe72f93376db`; replayed JSON: `7baa63df7bf625071e99cb90c31336299c439539b438851ffd686568c82f0500`.
- This receipt JSON SHA-256: `d08b56531d3ac4c4c7200d92c07d75789d9292c224b8b027d542f8969534b926`.

## Limits

- finite four curves only; no 15-bit execution in ead964e
- full-box stream remains O(r^2) scalar work (r^2 plane points, 3r^2 labels, 390r^2 Fp ops); zero r^2 arrays/tables is not sub-r^2 work
- streamed full-box contraction uses physical dC_cf without shift_forms; 47755f8 recurrence derivative channels use shift_forms and are not directly substitutable for route dD
- ead964e setup_hs still calls legacy base.norm_W (p^2); p^2 elimination is in brine's separate periodic E3 setup
- ead964e does not itself run the composed route or the 15-bit fixture; its route reference is the legacy 4db063b comparison

## Replay

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  tooling/s4_k4_jet_contraction_fusion_verify.py \
  --candidate-rev ead964e \
  --write-json reports/s4-k4-jet-contraction-fusion-verify.json \
  --write-md reports/s4-k4-jet-contraction-fusion-verify.md
```

Python 3.14.10, NumPy 2.5.5; probe wall `21.671 s`, peak RSS `422,192 KiB`.
