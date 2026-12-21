# s4-block-factor-route-integration

**Branch:** `work/brine-block-factor-route` (base compose `2826010`)  
**Provider:** `block_factor:s4_block_rank_route_provider.block_rank_component_provider (p19..p1087); direct81_box_81 (p15)`  
**Status:** `Supported, not verified (independent replay pending): full-rank crossed-block provider exact p19..p1087; p15 block rank model r^2+7560 and actual evaluator formula 585r^2; p15 direct81 route exact; no sub-r^2 or 100x claim.`  
**Receipt:** `assembled from same-runner p19..p1087 block_provider and p15 direct81 receipts; no component-only denominator`

## Active production / probe-only separation

Production is independently executable with all references disabled. Exactly one producer supplies the 81 value + 4*81 derivative component sums (or direct81 runs its G-invariant pivot scan), followed by the fixed hs contraction and route invariants. Declared balls, Delta_n, paired kernel, direct81 reference and legacy providers run only after the production outputs/counts commitment freeze and are excluded from `production_total_counter_units`. No reference feeds normalization, permutation, reconstruction, or fallback answers.

| curve | r | provider | block outer Fp muls | output adds | hs Fp2 muls | production total (counter units) | /r^2 | direct81 ref exact | legacy active=0 |
|---|---:|---|---:|---:|---:|---:|---:|---|---|
| canonical_p19_r13 | 13 | block_factor:s4_block_rank_route_provider.block_rank_component_provider | 98,865 | 68,445 | 22,680 | 212,265 | 1256.006 | True | True |
| larger_p37_r31 | 31 | block_factor:s4_block_rank_route_provider.block_rank_component_provider | 562,185 | 389,205 | 5,508 | 589,725 | 613.658 | True | True |
| larger_p67_r73 | 73 | block_factor:s4_block_rank_route_provider.block_rank_component_provider | 3,117,465 | 2,158,245 | 22,680 | 3,230,865 | 606.280 | True | True |
| larger_p313_r349 | 349 | block_factor:s4_block_rank_route_provider.block_rank_component_provider | 71,253,585 | 49,329,405 | 22,680 | 71,366,985 | 585.931 | True | True |
| larger_p1033_r1087 | 1087 | block_factor:s4_block_rank_route_provider.block_rank_component_provider | 691,217,865 | 478,535,445 | 5,508 | 691,245,405 | 585.023 | True | True |
| p16477_r16693 | 16693 | direct81_box_81 |  |  | 5,508 | 13,096,871,243 | 47.000 | n/a | True |

Counter conventions: direct81 preserves its established `box + contract` convention where hs contraction counts 5 units per Fp2 multiply; the native Fp2 count `hs_contraction_fp2_muls` is also listed. Reconciliation to Karatsuba base-field muls is reported separately in JSON (`production_reconciled_fp_karatsuba_muls_if_Fp_provider`); no extension and expanded count is double-charged.

## Production-only smoke

`canonical_p19_r13` with references `declared_balls, delta_n, paired_lifted, legacy_probe, direct81_reference`: all production invariants `True`, legacy active zero `True`, wall `1.116 s`, commitment `e0092342dda95398f5f1f1a19f70c252043ef3f0c97aaf474896bc429ff83bd6`.

## Block-rank result and exact charging

Wren `7864f1b` proves the slot-address map is injective on the full support, so every block coefficient matrix is a partial permutation matrix of rank equal to its cell count. Sum of ranks over the 129 p15 blocks: `278,656,249 = r^2` (`True`). Full c0=0 block rank `2,170,090` vs strict cap `2,162,529`; 87x87 block rank `7,569` vs cap `8`. Thus Wren's block model total is `278,663,809 = r^2 + 7,560` and is already > r^2.

The implemented full-rank block+residual evaluator charges 585 Fp products per expanded cell (5 channels x (9+27+81)), 405 output accumulation additions per cell, and 810 block/residual merge additions. Its p15 formula is `163,013,905,665` outer products and `112,855,780,845` accumulation additions; equal to `585 r^2` and `405 r^2`, not sub-r^2. It was measured exactly on p19..p1087; p15 exact route output remains direct81 (`47 r^2 + 27,540` counter units).

Provider record includes p,r, ordered directions, slot table construction, permutation/scales/t_norm, full-rank block descriptors, exact phase counters, block/residual partition, component sums and output commitment; the fixed hs contraction and route invariants are downstream. Block-provider phase counters and the separate route setup metrics are both recorded; any global setup outside those counters is listed separately, not hidden in the block-provider total.

## Advisor preflight

Official clean-scratch `gpt-6.3-astra` preflight (`reports/s4-block-factor-route-integration-advisor.txt`, sha256 `7a1512dea90fcb7efc8473302f375b0058a4453b902cbda33cb9fa06062fbd4f`) returned transport_ok. Advice applied: production-first independence, frozen commitments before references, minimal provider record, separate phase/Fp/Fp2 native counts, and entrywise block/S81/Sd81 verification with an explicit operation ledger.

## Checks

- `py_compile`: `{"exit_code": 0, "files": ["scripts/s4_block_rank_route_provider.py", "scripts/s4_mixed_cut_route_integration.py", "scripts/s4_frontier_compose_all.py", "scripts/s4_jet_direct_output_contraction.py", "scripts/s4_block_rank_factorization.py", "scripts/s4_crossed_block_support_compression.py"]}`
- `pytest_test_box_residue`: `{"command": "python -m pytest -q tests/test_box_residue.py", "failed": 0, "passed": 5, "wall_seconds": 5.19}`
- `quick_block_provider_seam`: `{"all_direct81_reference_exact": true, "all_exact": true, "commitment_sha256": "e0092342dda95398f5f1f1a19f70c252043ef3f0c97aaf474896bc429ff83bd6", "external_wall_seconds_observed": 5.458, "peak_rss_kib": 289292, "production_only_smoke": true, "rows": ["canonical_p19_r13", "larger_p37_r31"], "script_wall_seconds": 5.154136700031813}`
- `git_diff_check`: `"clean"`
- `formal_results`: `{"lines": 6, "sha256": "0eb51e23e50c25f1a9d8641404046b1a5d8fea81b66a65f31c64e49bb3d6eecc"}`

## Limits
- One active producer + hs contraction is the production denominator; balls, Delta_n, paired kernel, direct81 reference and legacy probes run after production freeze and are excluded.
- Block rank full-rank result: every M_B is a partial permutation matrix of rank |B|; sum ranks = r^2, so rank-factorized slot cost is r^2+7560 > r^2 (Wren model) and no sub-r^2 compression is possible for this crossed-block family.
- Implemented block+residual evaluator charges 585 Fp products per cell for 5-channel 81-output outer products plus 405 accumulation additions/cell and 810 merge additions; p19..p1087 measured exactly, p15 formula only (163,013,905,665 outer products).
- p15 exact production route uses direct81 47r^2+27540 counter units; block provider p15 full evaluation was not executed (memory/time), and block model vs actual evaluator units are kept separate.
- No sub-r^2, full-route 100x, Lp[1/2,O(1)], or 256-bit claim; references are probe-only and unmeasured downstream terms are listed.

Peak RSS `451,484 KiB`; total script wall `286.107 s`.
