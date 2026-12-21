# Mixed-cut route integration

**Branch:** `work/brine-mixed-cut-route` (base compose `afe2439`)  
**Provider:** `mixed_cut:s4_mixed_cut_incidence_factorization.mixed_cut_component_provider`  
**Status:** `Supported, not verified (independent replay pending): one active component producer followed by exact hs contraction; all other components are probe-only after production freeze; no duplicate active contraction and zero active legacy calls.`  
**Receipt:** `/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python /home/majorplayer/Projects/owf-curve-research-worktrees/brine-loom/scripts/s4_mixed_cut_route_integration.py --provider mixed_cut --provider-module s4_mixed_cut_incidence_factorization --provider-function mixed_cut_component_provider --curves canonical_p19_r13,larger_p37_r31,larger_p67_r73,larger_p313_r349,larger_p1033_r1087 --out-json reports/s4-mixed-cut-route-integration-provider.json --out-md reports/s4-mixed-cut-route-integration-provider.md`

## Active production / probe-only separation

Production is independently executable with all references disabled. Exactly one producer supplies the 81 value + 4*81 derivative component sums (or direct81 runs its G-invariant pivot scan), followed by the fixed hs contraction and route invariants. Declared balls, Delta_n, paired kernel, direct81 reference and legacy providers run only after the production outputs/counts commitment freeze and are excluded from `production_total_counter_units`. No reference feeds normalization, permutation, reconstruction, or fallback answers.

| curve | r | production total (counter units) | /r^2 | hs Fp2 muls | reference-only upper | direct81 ref exact | legacy active=0 |
|---|---:|---:|---:|---:|---:|---|---|
| canonical_p19_r13 | 13 | 289,656 | 1713.941 | 22,680 | 21,864,456 | True | True |
| larger_p37_r31 | 31 | 832,356 | 866.135 | 5,508 | 21,995,064 | True | True |
| larger_p67_r73 | 73 | 3,735,072 | 700.895 | 22,680 | 22,504,176 | True | True |
| larger_p313_r349 | 349 | 67,523,652 | 554.377 | 22,680 | 32,269,392 | True | True |
| larger_p1033_r1087 | 1087 | 597,731,724 | 505.880 | 5,508 | 110,557,440 | True | True |

Counter conventions: direct81 preserves its established `box + contract` convention where hs contraction counts 5 units per Fp2 multiply; the native Fp2 count `hs_contraction_fp2_muls` is also listed. Reconciliation to Karatsuba base-field muls is reported separately in JSON (`production_reconciled_fp_karatsuba_muls_if_Fp_provider`); no extension and expanded count is double-charged.

## Production-only smoke

`canonical_p19_r13` with references `declared_balls, delta_n, paired_lifted, legacy_probe, direct81_reference`: all production invariants `True`, legacy active zero `True`, wall `0.585 s`, commitment `bca0448a2863fd74000d2f95fb472409d1405ee0d9932c7ad025c7a062867361`.

## Provider contract / mixed-cut

The provider seam consumes a callable returning `component_sums=(S81,Sd81)` in original factor order over Fp, plus domain p,r, ordered directions, factor C/dC, scales/permutation/sign/zero conventions, and exact counts. The fixed hs map, extension-field representation and reconstruction stay downstream. The accepted 2ebe194 bucketed circuit is wired via `--provider delta_opt`, and Wren's 48b6c2f `mixed_cut_component_provider` is wired via `--provider mixed_cut`; both are independently checked against direct81 on p19..p1087 and are schoolbook > r^2. The exact 9-term p15 digit identity has `27q+405h+L = 292,656,604 > r^2 = 278,656,249`, so the finite target is Refuted for that family.

For a mixed-cut provider, the advisory test is exact: precise definitions/units for q,h,L; complete entrywise equality for all 81+324 entries; construction, indexing, multiplicities and exceptional cases counted; and `27q+405h+L = o(r^2)` in common units. The remaining owner is an open mixed-cut family with a complete contraction circuit; no sub-r^2 claim is made.

## Advisor preflight

Official clean-scratch `gpt-6.3-astra` preflight (`reports/s4-mixed-cut-route-integration-advisor.txt`, sha256 `b1d2cba4b7dfe8839d3a74115715ebfa0da85691fe0907dfd73f9ed62abb1694`) returned transport_ok. Advice applied: production-first independence, frozen commitments before references, minimal provider record, separate Fp/Fp2 native counts, and entrywise mixed-cut verification with a uniform asymptotic condition.
## Checks

- `py_compile`: `{"exit_code": 0, "files": ["scripts/s4_frontier_compose_all.py", "scripts/s4_jet_direct_output_contraction.py", "scripts/s4_mixed_cut_route_integration.py", "scripts/s4_delta_optimized_circuit.py", "scripts/s4_mixed_cut_incidence_factorization.py"]}`
- `pytest_test_box_residue`: `{"command": "python -m pytest -q tests/test_box_residue.py", "failed": 0, "passed": 5, "wall_seconds": 5.35}`
- `quick_production_seam_direct81`: `{"all_exact": true, "commitment_sha256": "8cf88b4f864fa0e7575128d41d33aae5aa5be332ee75afdaf6bb25b1eab4ca37", "peak_rss_kib": 288488, "production_only_smoke": true, "rows": ["canonical_p19_r13", "larger_p37_r31"], "wall_seconds": 4.7020021000062115}`
- `quick_production_seam_mixed_cut`: `{"all_direct81_reference_exact": true, "all_exact": true, "commitment_sha256": "bca0448a2863fd74000d2f95fb472409d1405ee0d9932c7ad025c7a062867361", "peak_rss_kib": 288688, "production_only_smoke": true, "rows": ["canonical_p19_r13", "larger_p37_r31"], "wall_seconds": 5.233173499989789}`
- `git_diff_check`: `"clean"`
- `formal_results`: `{"lines": 6, "sha256": "0eb51e23e50c25f1a9d8641404046b1a5d8fea81b66a65f31c64e49bb3d6eecc"}`

## Limits
- Reference probes are not active production work; production_total_counter_units is the active route denominator.
- direct81 box+contraction is 39r^2+27540 and its exact index work is 8r^2, so production_total_counter_units is 47r^2+27540; delta_opt/mixed-cut 405 schoolbook is > r^2 on finite tested rungs; a new mixed-cut family is the only possible sub-r^2 path.
- hs contraction counter uses direct81's 5-unit convention per Fp2 multiply; exact Fp2 multiply count is also reported separately.
- No full-route 100x, Lp[1/2,O(1)], or 256-bit claim is made from this component ledger.
- Provider contract follows clean-room advice: exact Fp S81/Sd81 in original factor order, explicit domain/scales/permutation/sign/zero conventions, fixed hs/reconstruction downstream, no producer-answer feedback; mixed-cut sub-r2 requires 27q+405h+L=o(r^2) in common units plus entrywise checks.
- Committed mixed-cut provider 48b6c2f is wired and exact on p19..p1087; its best exact p15 identity has 27q+405h+L=292,656,604 > r^2=278,656,249 (target not reached), fixed-cut address rank is r^2, and the remaining owner is an open mixed-cut family with a complete contraction circuit.

Peak RSS `507,664 KiB`; total script wall `29.844 s`.
