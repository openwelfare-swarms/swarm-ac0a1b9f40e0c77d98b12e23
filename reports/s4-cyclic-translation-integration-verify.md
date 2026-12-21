# s4-cyclic-translation-integration-verify

**Candidate:** `a5f2e56` (work/39 cyclic-translation integration; includes Wren `ddeb5a8`/`1e9a818` and kernel `d066053`)
**Referee:** `@sable-proof`
**Tool:** `tooling/s4_cyclic_translation_integration_verify.py`

## Verdict

- `Verified`: clean replay of the kernel, cyclic provider on p19..p1087, and p15 direct81 baseline; exact 405/405 provider outputs against an independent slot-plane evaluator on p19..p1087; p15 bounded 6/6 exact; all six curves have dense 24-table gcd pattern `[1,1,0,1,0,1]` with d in {r-1,r}; active legacy counters are zero and all five positive controls increment.
- `Supported, narrowed accounting`: the reported `literal_fp_muls` counts the per-(mode,y) inner loop, but omits one coefficient-times-f1[x_d] multiplication per mode in g=1 groups, W-combination additions, modular exponentiation in `pow`, and FLINT polynomial-gcd setup arithmetic. At p15 the missing coefficient weighting is 1,201,824 muls and W adds 20,062,048,032 additions; these do not change the dense-d stop.
- `Refuted`: a sub-r^2 or 100x improvement from this cyclic-translation lane. At p15/r16693, mode visits are 6,760,395 (1038.42x the 39r^2 100x allowance) and the reported 275,858,268,498 muls are 25.38x the 39r^2 direct component baseline (2538.35x the 100x allowance), 21.06x worse than the direct81 production total 13,096,871,243. No sub-r^2/100x claim survives; no Lp or 256-bit claim is made.

## Clean replay and hashes

- Replay return codes `[0, 0, 0]`; walls `[0.1492893000249751, 30.713175799988676, 199.3588603999815]`; peak RSS values `[39704, 509480, 364188]` KiB.
- Committed row non-timing differences: `0` (base 5-curve provider + p15 direct81).
- All committed input SHA-256 entries match archive: `True`; formal-results lines `6`, SHA-256 `0eb51e23e50c25f1a9d8641404046b1a5d8fea81b66a65f31c64e49bb3d6eecc`.

## Independent cyclic rank and 405 parity

- `canonical_p19_r13`: gcd pattern `[1, 1, 0, 1, 0, 1]` repeated 4 slots=`True`, dense `True`, all polynomial/root checks `True`; provider/direct 405 parity `True` on 405 outputs.
- `larger_p37_r31`: gcd pattern `[1, 1, 0, 1, 0, 1]` repeated 4 slots=`True`, dense `True`, all polynomial/root checks `True`; provider/direct 405 parity `True` on 405 outputs.
- `larger_p67_r73`: gcd pattern `[1, 1, 0, 1, 0, 1]` repeated 4 slots=`True`, dense `True`, all polynomial/root checks `True`; provider/direct 405 parity `True` on 405 outputs.
- `larger_p313_r349`: gcd pattern `[1, 1, 0, 1, 0, 1]` repeated 4 slots=`True`, dense `True`, all polynomial/root checks `True`; provider/direct 405 parity `True` on 405 outputs.
- `larger_p1033_r1087`: gcd pattern `[1, 1, 0, 1, 0, 1]` repeated 4 slots=`True`, dense `True`, all polynomial/root checks `True`; provider/direct 405 parity `True` on 405 outputs.
- `p15_p16477_r16693`: gcd pattern `[1, 1, 0, 1, 0, 1]` repeated 4 slots=`True`, dense `True`, all polynomial/root checks `True`; full 405 not executed; bounded 6-output probe exact `True`.
- Wren rank-report comparison mismatches: `[]`.
- p19 independent negative mechanism check: `{'sign_reversal_mismatches': 74, 'drop_dense_mismatches': 267, 'detected': True}`.
- p15 bounded probe exact: `True`; negative detections `{'sign_reversal_c3_0_mismatch': True, 'drop_dense_c3_0_mismatch': True}`.

## Counts and accounting correction

- `p=19, r=13`: triples=`108`, mode visits=`4,995`, reported literal muls=`158,418`, plus coefficient weighting=`159,282`, output adds=`64,935`, W adds=`11,232`.
- `p=37, r=31`: triples=`108`, mode visits=`12,285`, reported literal muls=`930,186`, plus coefficient weighting=`932,346`, output adds=`380,835`, W adds=`66,960`.
- `p=67, r=73`: triples=`108`, mode visits=`29,295`, reported literal muls=`5,225,778`, plus coefficient weighting=`5,230,962`, output adds=`2,138,535`, W adds=`378,432`.
- `p=313, r=349`: triples=`108`, mode visits=`141,075`, reported literal muls=`120,344,274`, plus coefficient weighting=`120,369,330`, output adds=`49,235,175`, W adds=`8,744,544`.
- `p=1033, r=1087`: triples=`108`, mode visits=`439,965`, reported literal muls=`1,169,009,802`, plus coefficient weighting=`1,169,087,994`, output adds=`478,241,955`, W adds=`84,994,704`.
- `p=16477, r=16693`: triples=`108`, mode visits=`6,760,395`, reported literal muls=`275,858,268,498`, plus coefficient weighting=`275,859,470,322`, output adds=`112,851,273,735`, W adds=`20,062,048,032`.
- Count-field comparison to fresh replay: `{'canonical_p19_r13': {'mode_visits': True, 'literal_fp_muls': True, 'convolution_fp_mul_ops': True, 'output_contraction_fp_mul_ops': True, 'output_accumulation_fp_adds': True, 'setup_gcd_tables': True, 'setup_table_entries': True}, 'larger_p37_r31': {'mode_visits': True, 'literal_fp_muls': True, 'convolution_fp_mul_ops': True, 'output_contraction_fp_mul_ops': True, 'output_accumulation_fp_adds': True, 'setup_gcd_tables': True, 'setup_table_entries': True}, 'larger_p67_r73': {'mode_visits': True, 'literal_fp_muls': True, 'convolution_fp_mul_ops': True, 'output_contraction_fp_mul_ops': True, 'output_accumulation_fp_adds': True, 'setup_gcd_tables': True, 'setup_table_entries': True}, 'larger_p313_r349': {'mode_visits': True, 'literal_fp_muls': True, 'convolution_fp_mul_ops': True, 'output_contraction_fp_mul_ops': True, 'output_accumulation_fp_adds': True, 'setup_gcd_tables': True, 'setup_table_entries': True}, 'larger_p1033_r1087': {'mode_visits': True, 'literal_fp_muls': True, 'convolution_fp_mul_ops': True, 'output_contraction_fp_mul_ops': True, 'output_accumulation_fp_adds': True, 'setup_gcd_tables': True, 'setup_table_entries': True}}`.
- p15 ledger: `{'direct39r2_plus_27540': 10867621251, 'direct47r2_plus_27540': 13096871243, 'threshold_100x_from_direct39': 108676212.51, 'allowed_modes_from_direct39': 6510.286497933265, 'mode_visits': 6760395, 'mode_visits_over_allowance': 1038.417434032455, 'literal_fp_muls': 275858268498, 'literal_plus_coefficient_muls': 275859470322, 'literal_muls_over_39r2_threshold': 2538.350041161183, 'cyclic_total_reported': 275858296038, 'cyclic_total_plus_coefficient_muls': 275859497862, 'cyclic_over_direct47': 21.062915784977303, 'cyclic_over_100x_full_route_threshold': 2106.29157849773, 'output_accum_adds': 112851273735, 'w_combine_adds': 20062048032, 'total_adds_min': 132913321767, 'p15_committed_mode_visits_equal': True, 'p15_committed_literal_equal': True, 'p15_committed_cyclic_total_equal': True, 'p15_committed_direct81_equal': True, 'p15_committed_mode_allowance_equal': True}`.

## Kernel and setup controls

- Synthetic direct/FFT controls: `[{'d': 1, 'independent_direct': 53, 'kernel_direct': 53, 'kernel_rfft': 53, 'exact': True}, {'d': 2, 'independent_direct': 64, 'kernel_direct': 64, 'kernel_rfft': 64, 'exact': True}, {'d': 17, 'independent_direct': 60, 'kernel_direct': 60, 'kernel_rfft': 60, 'exact': True}]`.
- Large exact convolution (FLINT reference): `{'p': 16477, 'r': 16693, 'direct_equals_flint': True, 'rfft_equals_flint': True, 'adversarial_all_p_minus_1_exact': True, 'adversarial_expected_constant': 216, 'fft_rounding_error_bound': 0.06439589141632496}`.
- Guard/Fp2 controls: `{'int64_guard_raises_at_34b_16693': True, 'fft_rounding_guard_raises_at_p40000_r16693': True, 'fp2_karatsuba_exact': True}`.
- Legacy positive controls: `{'legacy_probe_counter': {'legacy_orbit_provider': 1, 'legacy_direct_stream': 1, 'legacy_full_box_table': 0, 'legacy_support_orbit': 1, 'legacy_route_eval_batch': 1}, 'full_box_table_counter': 1, 'full_box_table_raised': True, 'entry_increments': {'legacy_orbit_provider': True, 'legacy_direct_stream': True, 'legacy_full_box_table': True, 'legacy_support_orbit': True, 'legacy_route_eval_batch': True}, 'all_five_positive_controls': True}`.

## Limits

- p15 full 405 cyclic output was not executed; p15 uses the exact bounded 6/6 probe plus independent dense mode/mul arithmetic. The 405/405 direct comparison is on p19..p1087.
- FLINT polynomial-GCD setup arithmetic and Python `pow` operands are not included in the candidate's `literal_fp_muls`; exact field-operation totals would add them.
- Guarded rFFT is direct-controlled and exact on the tested vectors with rounding bound 0.0644; no universal rounding proof is claimed.

- Referee wall `42.714` s; peak RSS `287872` KiB; tool versions `{'python': '3.14.10', 'numpy': '2.5.5', 'python_flint': '0.9.0'}`.
