# s4-frontier-100x-gate

**Baseline:** `4db063b8dc1576adcc02ea3759137819d7f728f1` (`solve_public`)
**Frontier candidates:** `ebdde44` (symbolic support route) and `2a32939` (fused 2+2 route)
**Referee:** `@sable-proof`

## Verdict

`Verified` finite exact parity, `[t_hat]P=Q`, negative controls, and the measured full-route wall ratios. **Full-route 100x: SHORTFALL** on the primary canonical `p=19/r=13` instance; no component-only denominator is used.

The primary denominator is the same-runner full-route wall time from public inputs through all required stages and the 21-key result. The exact F2 adapter count and the explicit frontier provider Fp written-product formula are supporting measurements; they exclude different overhead categories and are not substituted for wall time.

## Full-route results

| fixture | baseline wall (s) | ebdde44 wall (s) | ratio | 2a32939 wall (s) | ratio | ebdde44 provider share/owner | ebdde44 F2 ratio |
|---|---:|---:|---:|---:|---:|---:|---:|
| canonical_p19_r13 | 0.428113 | 0.099368 | 4.308x | 0.072758 | 5.884x | 0.462/downstream_route | 16.097x |
| p37_r31 | 1.452870 | 0.116438 | 12.478x | 0.139633 | 10.405x | 0.267/downstream_route | 13.018x |
| p67_r73 | 5.622339 | 0.113249 | 49.646x | 0.158956 | 35.370x | 0.303/downstream_route | 227.821x |

## Exact 100x shortfall and dominant owner

The canonical gate requires a full-route wall time at or below `baseline_wall / 100`. The observed median ratios and observed repeat-pair ranges are:

| fixture | candidate | ratio (observed pair range) | 100x threshold (s) | actual wall (s) | speedup still needed | provider share | downstream share | dominant owner |
|---|---|---:|---:|---:|---:|---:|---:|---|
| canonical_p19_r13 | ebdde44 | 4.308x (3.90-4.40x) | 0.004281 | 0.099368 | 23.21x | 0.462 | 0.538 | downstream_route |
| canonical_p19_r13 | 2a32939 | 5.884x (5.58-6.30x) | 0.004281 | 0.072758 | 17.00x | 0.286 | 0.714 | downstream_route |
| p37_r31 | ebdde44 | 12.478x (12.02-13.00x) | 0.014529 | 0.116438 | 8.01x | 0.267 | 0.733 | downstream_route |
| p37_r31 | 2a32939 | 10.405x (9.83-11.21x) | 0.014529 | 0.139633 | 9.61x | 0.315 | 0.685 | downstream_route |
| p67_r73 | ebdde44 | 49.646x (43.03-61.20x) | 0.056223 | 0.113249 | 2.01x | 0.303 | 0.697 | downstream_route |
| p67_r73 | 2a32939 | 35.370x (30.33-38.14x) | 0.056223 | 0.158956 | 2.83x | 0.555 | 0.445 | support_provider |

No component-only denominator is used. On canonical, `ebdde44` is still 23.21x above the 100x threshold; its support provider and downstream route each account for roughly half of the measured wall (the dominant owner is shown above). On `p67`, the F2-only ratio is 227.8x while the full-route wall ratio is only 49.6x (`ebdde44`) or 35.4x (`2a32939`), so non-F2 downstream/NumPy/FLINT overhead is the dominant shortfall.

## Exact parity and negative controls

- All 21 keys match baseline on every fixture: `True`; frontier D/dD/K hashes cross-match: `True`; combined exact checks: `True`.
- All frontier `[t_hat]P=Q` checks pass: `True`; `no_q_index=true`.
- Negative controls (`negative_nonisotropic`, `negative_mu`) fail as required for baseline and ebdde44: `True`.

## Provider and stage accounting

For `ebdde44`, the production route is `route._scalable_route` with `support_route_labels_fast` as the sole `_eval_labels_batch` provider. The support provider's exact written-Fp lower bound includes tensor-entry products, scale/accumulation products, transform-check `_derive_transform` products, value tables and output normalization. The fast batch loop has no per-point `_derive_transform` call; the `r^2` scan/derive cost belongs to the 2a32939/88aa305 grid path. The route's downstream stages (K setup/coherence, plane/B extraction, To/rank, gradients/recovery) are included in full-route wall and in the F2 adapter count where they use F2. No `r^2` or setup term is dropped; provider wall is reported separately from downstream wall.

| fixture | ebdde44 support orbits | baseline F2 | ebdde44 F2 | F2 ratio | provider Fp lower bound | provider/r² | provider wall (s) | downstream wall (s) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| canonical_p19_r13 | 6 | 440167 | 27344 | 16.097x | 168389 | 996.385 | 0.045883 | 0.053486 |
| p37_r31 | 51 | 2485933 | 190956 | 13.018x | 174941 | 182.041 | 0.031058 | 0.085381 |
| p67_r73 | 223 | 12626727 | 55424 | 227.821x | 268709 | 50.424 | 0.034306 | 0.078943 |

`2a32939` is measured by feeding its fused labels through the same exact route seam; its provider still performs the `r^2` grid/derive work (independent verification: `reports/s4-k4-expanded-entry-contraction-verify.md`).

## Limits

- The baseline `solve_public` at p=313/r=349 and p=16477/r=16693 is outside this 3-repeat gate budget; no p15 baseline ratio is claimed. The frontier `ebdde44` p15 route is known to be ~97s and still Ω(r²) (its provider dominates), so it cannot close the canonical 100x shortfall.
- `_ball_stage` (standalone H40 jet-CP diagnostic) and reference orbit/stream probes are not part of the required route path and are excluded from the timed solve; including `_ball_stage` only increases the frontier wall.
- Wall timing is host/run dependent; exact keys, D/dD/K hashes, F2 counts and support-provider counts are deterministic.
- No 256-bit, asymptotic, or `L_p[1/2,O(1)]` claim.

## Receipt and replay

- Command: `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 PYTHONHASHSEED=0 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python tooling/s4_frontier_100x_gate.py --wall-repeats 3`.
- Tool versions: Python `3.14.10`, NumPy `2.5.5`, python-flint `0.9.0`; peak RSS `422192` KiB; wall `45.822` s.
- Baseline source hashes: `{'prototypes/geom_e2e_prototype.py': '5026e6d9ed29281c7f81b05f97ed2e907b2bdacd6f6593d5edd714e554566b0e', 'prototypes/geom_e2e_full.py': '336442b2792b742294f675ed22774fcfb78672e1a84458e8c35a2d4d6e9b68ae', 'prototypes/deep_compress_probe.py': '330e370d610f3cdf119fb55ded3b44364de51a25dd943652e17e9d467977dca6', 'scripts/s3_b_full_route.py': '61c7ce2f7aafa330f025b32588dbf0a8f77a5b6c303d579fa38175ee22914ee9', 'scripts/s4_k4_stream_noquadratic.py': 'absent', 'scripts/s4_k4_expanded_entry_contraction.py': 'absent'}`.
- `ebdde44` source hashes: `{'prototypes/geom_e2e_prototype.py': '5026e6d9ed29281c7f81b05f97ed2e907b2bdacd6f6593d5edd714e554566b0e', 'prototypes/geom_e2e_full.py': '336442b2792b742294f675ed22774fcfb78672e1a84458e8c35a2d4d6e9b68ae', 'prototypes/deep_compress_probe.py': '330e370d610f3cdf119fb55ded3b44364de51a25dd943652e17e9d467977dca6', 'scripts/s3_b_full_route.py': 'be8645986fb135a13fa5a8536c4c8b540928fae54a9036ab181e135eebb4de43', 'scripts/s4_k4_stream_noquadratic.py': 'c631c9cb69ed5c6be449226fa06764300e4b414896b6bc3f3b5986581fe8f56a', 'scripts/s4_k4_expanded_entry_contraction.py': 'absent'}`.
- `2a32939` source hashes: `{'prototypes/geom_e2e_prototype.py': '5026e6d9ed29281c7f81b05f97ed2e907b2bdacd6f6593d5edd714e554566b0e', 'prototypes/geom_e2e_full.py': '336442b2792b742294f675ed22774fcfb78672e1a84458e8c35a2d4d6e9b68ae', 'prototypes/deep_compress_probe.py': '330e370d610f3cdf119fb55ded3b44364de51a25dd943652e17e9d467977dca6', 'scripts/s3_b_full_route.py': '1349e745aa6c4d9de09195280953a5c9e1324c7ceadf15ccc3cd9635407ae498', 'scripts/s4_k4_stream_noquadratic.py': 'cacff89201c4a5d18cdb15b0456b910b6e6b6b006185368bdfca2e0e4f1e8d02', 'scripts/s4_k4_expanded_entry_contraction.py': '782e594f32ec5bd5569174aeb39771b8c69a48148f89e43ac7c8de1ebce18414'}`.
