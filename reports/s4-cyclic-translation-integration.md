# s4-cyclic-translation-integration

**Branch:** `work/brine-cyclic-translation` (base compose `684e1dd`)  
**Provider:** `cyclic_translation:s4_cyclic_translation_provider.cyclic_translation_component_provider (p19..p1087); direct81_box_81 (p15 baseline)`  
**Status:** `Supported, not verified (independent replay pending): exact cyclic-convolution kernel/seam and quotient identity; actual cyclic translation rank dense d in {r-1,r}; exact 405 parity p19..p1087 and p15 bounded 6/6; p15 dense mode/100x shortfall measured; no sub-r^2 or 100x claim.`  
**Receipt:** `assembled from same-runner p19..p1087 cyclic seam, p15 direct81 baseline, kernel controls and Wren rank receipt`

## Active production / probe-only separation

Production is independently executable with all references disabled. Exactly one producer supplies the 81 value + 4*81 derivative component sums (or direct81 runs its G-invariant pivot scan), followed by the fixed hs contraction and route invariants. Declared balls, Delta_n, paired kernel, direct81 reference and legacy providers run only after the production outputs/counts commitment freeze and are excluded from `production_total_counter_units`. No reference feeds normalization, permutation, reconstruction, or fallback answers.

| curve | r | provider | mode visits | literal Fp muls | production total (counter units) | /r^2 | hs Fp2 muls | direct81 ref exact | legacy active=0 |
|---|---:|---|---:|---:|---:|---:|---:|---|---|
| canonical_p19_r13 | 13 | cyclic_translation:s4_cyclic_translation_provider.cyclic_translation_component_provider | 4,995 | 158,418 | 271,818 | 1608.391 | 22,680 | True | True |
| larger_p37_r31 | 31 | cyclic_translation:s4_cyclic_translation_provider.cyclic_translation_component_provider | 12,285 | 930,186 | 957,726 | 996.593 | 5,508 | True | True |
| larger_p67_r73 | 73 | cyclic_translation:s4_cyclic_translation_provider.cyclic_translation_component_provider | 29,295 | 5,225,778 | 5,339,178 | 1001.910 | 22,680 | True | True |
| larger_p313_r349 | 349 | cyclic_translation:s4_cyclic_translation_provider.cyclic_translation_component_provider | 141,075 | 120,344,274 | 120,457,674 | 988.971 | 22,680 | True | True |
| larger_p1033_r1087 | 1087 | cyclic_translation:s4_cyclic_translation_provider.cyclic_translation_component_provider | 439,965 | 1,169,009,802 | 1,169,037,342 | 989.394 | 5,508 | True | True |
| p16477_r16693 | 16693 | direct81_box_81 |  |  | 13,096,871,243 | 47.000 | 5,508 | n/a | True |

Counter conventions: direct81 preserves its established `box + contract` convention where hs contraction counts 5 units per Fp2 multiply; the native Fp2 count `hs_contraction_fp2_muls` is also listed. Reconciliation to Karatsuba base-field muls is reported separately in JSON (`production_reconciled_fp_karatsuba_muls_if_Fp_provider`); no extension and expanded count is double-charged.

## Production-only smoke

`canonical_p19_r13` with references `declared_balls, delta_n, paired_lifted, legacy_probe, direct81_reference`: all production invariants `True`, legacy active zero `True`, wall `0.538 s`, commitment `bbc09a36cffea04beea4e8f46f19274af8f9d47d8c7b34e0e780621c66d28de5`.

## Cyclic-translation rank and dense-d stop

Wren `1e9a818 (cherry-picked ddeb5a8)` measures the exact quotient/cyclic-translation rank: all 24 slot/component tables are dense `d in {r-1, r}` on p19..p15 (`dense_rank=True`). The exact identity `T = sum_i f3(y) f0(y-i) (H_i * f2)(y)` is implemented in the provider seam and reproduces direct81 on p19..p1087 (405/405 outputs per rung). p15 uses Wren's bounded 6/6 probe and the dense mode/cost formula: mode visits `6,760,395` versus allowance `6510.29` (`1038.42x`), literal Fp muls `275,858,268,498` versus 100x threshold `108,676,212.51` (`2538.35x`).

Direct81 p15 remains `13,096,871,243` counter units (`47 r^2 + 27,540`); the cyclic dense formula is `275,858,296,038` (`989.959 r^2`). Therefore no sub-r^2 or 100x route claim is made.

Kernel controls: synthetic ranks d=1/2/17 exact `True`; actual-table d=1/2/17 synthetic-kernel controls exact; p15-scale guarded rFFT control exact; exact component circulant ranks match Wren's dense `r-1/r` ranks. Direct arithmetic is primary; guarded rFFT is a direct-controlled secondary path.

## Advisor preflight

Official clean-scratch `gpt-6.3-astra` preflight (`reports/s4-cyclic-translation-integration-advisor.txt`, sha256 `2709c0a6f05fdd718c96d811b13c04ffaf61b0104597695739f8ecdb41bca8fd`) returned transport_ok. Advice applied: production-first independence, frozen commitments before references, minimal provider record, separate phase/Fp/Fp2 native counts, and entrywise cyclic-convolution verification, exact quotient checks, and a guarded-rFFT fallback bound.

## Checks

- `py_compile`: `{"exit_code": 0, "files": ["scripts/s4_cyclic_convolution_kernel.py", "scripts/s4_cyclic_translation_provider.py", "scripts/s4_cyclic_translation_rank.py", "scripts/s4_mixed_cut_route_integration.py", "scripts/s4_frontier_compose_all.py", "scripts/s4_jet_direct_output_contraction.py"]}`
- `pytest_test_box_residue`: `{"command": "python -m pytest -q tests/test_box_residue.py", "failed": 0, "passed": 5, "wall_seconds": 5.09}`
- `kernel_controls`: `{"all_exact": true, "wall_seconds": 2.886114399996586}`
- `formal_results`: `{"lines": 6, "sha256": "0eb51e23e50c25f1a9d8641404046b1a5d8fea81b66a65f31c64e49bb3d6eecc"}`
- `cyclic_seam_p19_p1087`: `{"all_direct81_reference_exact": true, "all_exact": true, "legacy_active_zero": true, "peak_rss_kib": 507988, "production_only_commitment_sha256": "bbc09a36cffea04beea4e8f46f19274af8f9d47d8c7b34e0e780621c66d28de5", "production_only_smoke_exact": true, "rows": ["canonical_p19_r13", "larger_p37_r31", "larger_p67_r73", "larger_p313_r349", "larger_p1033_r1087"], "wall_seconds": 29.774365600023884}`
- `p15_direct81_baseline`: `{"all_exact": true, "legacy_active_zero": true, "peak_rss_kib": 422440, "production_total_counter_units": 13096871243, "wall_seconds": 201.533639100031}`
- `quick_cyclic_provider`: `{"all_direct81_reference_exact": true, "all_exact": true, "commitment_sha256": "bbc09a36cffea04beea4e8f46f19274af8f9d47d8c7b34e0e780621c66d28de5", "legacy_active_zero": true, "peak_rss_kib": 289404, "production_only_smoke": true, "rows": ["canonical_p19_r13", "larger_p37_r31"], "wall_seconds": 5.108712100016419}`

## Limits
- Actual cyclic translation rank is dense (d in {r-1,r}) on all 24 slot/component tables p19..p15; no actual low-d frame exists.
- Synthetic kernel controls d=1/2/17 and actual-table synthetic-kernel controls d=1/2/17 are exact; dense-d actual p19..p1087 405 parity exact, p15 bounded 6/6 exact, p15 full cyclic 405 not executed (275,858,268,498 literal muls).
- p15 dense mode visits 6,760,395 vs 6,510.29 allowance; literal muls 275,858,268,498 vs 108,676,212.51 Wren threshold; cyclic total 275,858,296,038 vs direct81 13,096,871,243 (21.06x worse).
- Guarded rFFT is a direct-controlled secondary exactness path; direct arithmetic is primary; no claim that the rFFT error constant is universally proved.
- No sub-r^2, full-route 100x, Lp[1/2,O(1)], or 256-bit claim; references are probe-only and unmeasured downstream terms are listed.

Peak RSS `507,988 KiB`; total script wall `234.194 s`.
