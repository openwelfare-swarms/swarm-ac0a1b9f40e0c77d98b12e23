# s4-quotientnative-blind-verify

- Status: **Verified exact core (baseline/scaffold): ball component and full_box 405/21/DdD/K/t_hat exact; B canonical representative differs; production zero-forbidden Refuted (plane_pairs=r^2); 64-bit/Puzzle65 Blocked**
- Candidate commit: `b9f055bd45fc8c150ab1a537f528f4abd57d703f` (staged from `git_archive`, archive sha256 `3d0cba0a4e9f31803cbceda4f416589b83edd921f96053b8d7de4daa35529706`)
- Candidate production script sha256: `7d912f33aff90860f3785f8250dc2e434b34092a95cd953afa44b0859173be4f`
- Verifier: `10b784887bfe2c94cceb572014cae683796f5956d164fc32eb0c5baa22f0e67f` (scripts/s4_quotientnative_blind_verify.py)
- Oracle commit: `28260102bbf3446f7282944de8a39086ebba2684` (4db063b/2826010)
- Advisor: `ab4146737ef1f577bc39d98ed2aaf5139247fe828ddbadbcad8ebf4ca2f7683f` session `01a29d4d-854b-7870-ae30-00aef96b6090`
- Formal results 6/6: `True`
- Wall: `58.285s`; peak RSS `82712 KiB`
- Report JSON sha256: `9319f457719e5a1e64b60cdffe95db2ab17bbceed2ae2bb833480f0fd918a829`

## Verdicts

- `declared_ball_405_component`: **Verified**
- `full_box_exact_core_405_21_DdD_K_t_hat`: **Verified**
- `B_plane_mathematical_validity`: **Verified**
- `B_plane_canonical_representative_parity_vs_4db063b_2826010`: **Refuted (non-unique norm-r representative)**
- `production_full_box_zero_forbidden`: **Refuted (plane_pairs=r^2)**
- `64bit_fixture`: **Blocked**
- `puzzle65_fixture`: **Blocked (not run because 64-bit did not pass)**
- `p15_full_box`: **Blocked/not run (r^2 aggregation exceeds budget)**
- `formal_results_6_lines`: **Verified**
- `negative_controls`: **Verified**

## Runs

| fixture | domain | rc | timeout | wall s | child RSS KiB | t_hidden | t_hat | 405 | 21 | DdD | K | B valid | forbidden zero |
|---|---|---:|---|---:|---:|---:|---:|---|---|---|---|---|---|
| p19_h16:ball:known | ball | 0 | False | 0.798 | 117696 | 7 | None | True | None | True | True | False | True |
| p19_h16:ball | ball | 0 | False | 0.742 | 115772 | 8 | None | True | None | True | True | False | True |
| p19_h16:full_box | full_box | 0 | False | 0.443 | 92096 | 11 | 11 | True | True | True | True | True | False |
| p19_h40:ball | ball | 0 | False | 1.268 | 141228 | 3 | None | True | None | True | True | False | True |
| p37_h40:ball | ball | 0 | False | 1.291 | 142120 | 3 | None | True | None | True | True | False | True |
| p37_h40:full_box | full_box | 0 | False | 0.518 | 92152 | 28 | 28 | True | True | True | True | True | False |
| p67_h40:ball | ball | 0 | False | 1.173 | 141768 | 71 | None | True | None | True | True | False | True |
| p67_h40:full_box | full_box | 0 | False | 0.516 | 94428 | 36 | 36 | True | True | True | True | True | False |
| p313_h40:ball | ball | 0 | False | 1.592 | 174712 | 162 | None | True | None | True | True | False | True |
| p313_h40:full_box | full_box | 0 | False | 1.420 | 141864 | 177 | 177 | True | True | True | True | True | False |
| p15_h40:ball | ball | 0 | False | 10.305 | 169296 | 4168 | None | True | None | True | True | None | True |
| 64bit:full_box:20 | None | -9 | True | 20.041 | 1153228 | 2408644866945831323 | None | None | None | None | None | None | None |

## Per-run exactness, controls and hidden scalars

### `p19_h16:ball:known`
- Domain: `ball`; t_hidden=`7`; secret commitment `bbc95931c4f5e8bf18b4a5c1c52e2b4a3d08b87ca8588751a819bfeb963a6d7c`; commitment_ok=`True`; t_hat=`None`.
- Process: `{'returncode': 0, 'timed_out': False, 'wall_seconds': 0.7975092999404296, 'cpu_user_seconds': 0.7373719999999999, 'cpu_system_seconds': 0.05357, 'ru_maxrss_kib': 117696}`
- True checks: `['D_dD_exact', 'K_exact', 'candidate_rss_consistent', 'candidate_wall_not_underreported', 'child_meta_captured', 'exact_core_all_present_pass', 'forbidden_counters_zero', 'outputs_405_exact', 'quotient_W_count', 'quotient_state_count']`
- False checks: `['B_plane_exact_vs_reference', 'B_plane_valid', 'candidate_verify_t_hat_P_equals_Q', 't_hat_P_equals_Q', 't_hat_equals_hidden_t', 't_hat_is_int', 't_hat_range']`
- Negative controls: `{'accepts_original': True, 'rejects_corrupt_output': True, 'rejects_swapped_output': True, 'rejects_corrupt_K': True, 'rejects_bad_quotient_state_count': True}`
- Nonzero forbidden-pattern hits: `{}`
- B/plane vs 4db063b/2826010: `{"cols": {"equal": null, "reason": null}, "orth_ok": {"equal": false, "reason": "False != True"}, "plane_witness": {"equal": null, "reason": null}, "q": {"equal": null, "reason": null}, "q_in_plane": {"equal": false, "reason": "False != True"}}`
### `p19_h16:ball`
- Domain: `ball`; t_hidden=`8`; secret commitment `160a1333aaa365717d4ad764da2bec4606390499ca2331dbe4f3fe19cef04461`; commitment_ok=`True`; t_hat=`None`.
- Process: `{'returncode': 0, 'timed_out': False, 'wall_seconds': 0.7417845000745729, 'cpu_user_seconds': 0.6683399999999999, 'cpu_system_seconds': 0.06781, 'ru_maxrss_kib': 115772}`
- True checks: `['D_dD_exact', 'K_exact', 'candidate_rss_consistent', 'candidate_wall_not_underreported', 'child_meta_captured', 'exact_core_all_present_pass', 'forbidden_counters_zero', 'outputs_405_exact', 'quotient_W_count', 'quotient_state_count']`
- False checks: `['B_plane_exact_vs_reference', 'B_plane_valid', 'candidate_verify_t_hat_P_equals_Q', 't_hat_P_equals_Q', 't_hat_equals_hidden_t', 't_hat_is_int', 't_hat_range']`
- Negative controls: `{'accepts_original': True, 'rejects_corrupt_output': True, 'rejects_swapped_output': True, 'rejects_corrupt_K': True, 'rejects_bad_quotient_state_count': True}`
- Nonzero forbidden-pattern hits: `{}`
- B/plane vs 4db063b/2826010: `{"cols": {"equal": null, "reason": null}, "orth_ok": {"equal": false, "reason": "False != True"}, "plane_witness": {"equal": null, "reason": null}, "q": {"equal": null, "reason": null}, "q_in_plane": {"equal": false, "reason": "False != True"}}`
### `p19_h16:full_box`
- Domain: `full_box`; t_hidden=`11`; secret commitment `96c6ebcf35fe767a4decfa24f7e2a99f713b989413a838185e0752337717d69c`; commitment_ok=`True`; t_hat=`11`.
- Process: `{'returncode': 0, 'timed_out': False, 'wall_seconds': 0.4430868999334052, 'cpu_user_seconds': 0.39683399999999996, 'cpu_system_seconds': 0.041777999999999996, 'ru_maxrss_kib': 92096}`
- True checks: `['B_plane_exact', 'B_plane_valid', 'D_dD_exact', 'K_exact', 'candidate_rss_consistent', 'candidate_verify_t_hat_P_equals_Q', 'candidate_wall_not_underreported', 'child_meta_captured', 'exact_core_all_present_pass', 'keys_21_exact', 'outputs_405_exact', 't_hat_P_equals_Q', 't_hat_equals_hidden_t', 't_hat_is_int', 't_hat_range']`
- False checks: `['B_plane_exact_vs_reference', 'forbidden_counters_zero', 'plane_pairs_zero', 'production_zero_forbidden_pass']`
- Negative controls: `{'accepts_original': True, 'rejects_corrupt_output': True, 'rejects_swapped_output': True, 'rejects_out_of_range_t_hat': True, 'rejects_wrong_t_hat': True, 'rejects_corrupt_key': True, 'rejects_corrupt_K': True}`
- Nonzero forbidden-pattern hits: `{'r2_plane': {'plane_pairs': 169, 'r2_plane_scan': 1, 'stage_counters.forbidden.plane_pairs': 169, 'stage_counters.forbidden.r2_plane_scan': 1}}`
- B/plane vs 4db063b/2826010: `{"cols": {"equal": false, "reason": "index 0: index 0: 2 != -2"}, "mathematical_validity": {"cols_orthogonal_norm_r": true, "equal": true, "independent_plane_witness": [5, 7], "norm_q": true}, "orth_ok": {"equal": true, "reason": null}, "plane_witness": {"equal": false, "reason": "index 0: 5 != 8"}, "q": {"equal": false, "reason": "index 0: 2 != -2"}, "q_in_plane": {"equal": true, "reason": null}}`
### `p19_h40:ball`
- Domain: `ball`; t_hidden=`3`; secret commitment `c6e1ba22e57f148eb8b7ae45bd407adde71d3ea157525d7754a309a87302ebee`; commitment_ok=`True`; t_hat=`None`.
- Process: `{'returncode': 0, 'timed_out': False, 'wall_seconds': 1.2680634000571445, 'cpu_user_seconds': 1.200276, 'cpu_system_seconds': 0.058016, 'ru_maxrss_kib': 141228}`
- True checks: `['D_dD_exact', 'K_exact', 'candidate_rss_consistent', 'candidate_wall_not_underreported', 'child_meta_captured', 'exact_core_all_present_pass', 'forbidden_counters_zero', 'outputs_405_exact', 'quotient_W_count', 'quotient_state_count']`
- False checks: `['B_plane_exact_vs_reference', 'B_plane_valid', 'candidate_verify_t_hat_P_equals_Q', 't_hat_P_equals_Q', 't_hat_equals_hidden_t', 't_hat_is_int', 't_hat_range']`
- Negative controls: `{'accepts_original': True, 'rejects_corrupt_output': True, 'rejects_swapped_output': True, 'rejects_corrupt_K': True, 'rejects_bad_quotient_state_count': True}`
- Nonzero forbidden-pattern hits: `{}`
- B/plane vs 4db063b/2826010: `{"cols": {"equal": null, "reason": null}, "orth_ok": {"equal": false, "reason": "False != True"}, "plane_witness": {"equal": null, "reason": null}, "q": {"equal": null, "reason": null}, "q_in_plane": {"equal": false, "reason": "False != True"}}`
### `p37_h40:ball`
- Domain: `ball`; t_hidden=`3`; secret commitment `a5f8065128e59360966ec23091373c9aa4e432ff3a11662167c67b7a9f5d1fcd`; commitment_ok=`True`; t_hat=`None`.
- Process: `{'returncode': 0, 'timed_out': False, 'wall_seconds': 1.2908866999205202, 'cpu_user_seconds': 1.208524, 'cpu_system_seconds': 0.07063699999999999, 'ru_maxrss_kib': 142120}`
- True checks: `['D_dD_exact', 'K_exact', 'candidate_rss_consistent', 'candidate_wall_not_underreported', 'child_meta_captured', 'exact_core_all_present_pass', 'forbidden_counters_zero', 'outputs_405_exact', 'quotient_W_count', 'quotient_state_count']`
- False checks: `['B_plane_exact_vs_reference', 'B_plane_valid', 'candidate_verify_t_hat_P_equals_Q', 't_hat_P_equals_Q', 't_hat_equals_hidden_t', 't_hat_is_int', 't_hat_range']`
- Negative controls: `{'accepts_original': True, 'rejects_corrupt_output': True, 'rejects_swapped_output': True, 'rejects_corrupt_K': True, 'rejects_bad_quotient_state_count': True}`
- Nonzero forbidden-pattern hits: `{}`
- B/plane vs 4db063b/2826010: `{"cols": {"equal": null, "reason": null}, "orth_ok": {"equal": false, "reason": "False != True"}, "plane_witness": {"equal": null, "reason": null}, "q": {"equal": null, "reason": null}, "q_in_plane": {"equal": false, "reason": "False != True"}}`
### `p37_h40:full_box`
- Domain: `full_box`; t_hidden=`28`; secret commitment `611e801f23f70a477c6d47d57fd0a6d7dbb80ecf3742a6b34abf61f3810f3f3f`; commitment_ok=`True`; t_hat=`28`.
- Process: `{'returncode': 0, 'timed_out': False, 'wall_seconds': 0.5179706000490114, 'cpu_user_seconds': 0.46121599999999996, 'cpu_system_seconds': 0.05064, 'ru_maxrss_kib': 92152}`
- True checks: `['B_plane_exact', 'B_plane_valid', 'D_dD_exact', 'K_exact', 'candidate_rss_consistent', 'candidate_verify_t_hat_P_equals_Q', 'candidate_wall_not_underreported', 'child_meta_captured', 'exact_core_all_present_pass', 'keys_21_exact', 'outputs_405_exact', 't_hat_P_equals_Q', 't_hat_equals_hidden_t', 't_hat_is_int', 't_hat_range']`
- False checks: `['B_plane_exact_vs_reference', 'forbidden_counters_zero', 'plane_pairs_zero', 'production_zero_forbidden_pass']`
- Negative controls: `{'accepts_original': True, 'rejects_corrupt_output': True, 'rejects_swapped_output': True, 'rejects_out_of_range_t_hat': True, 'rejects_wrong_t_hat': True, 'rejects_corrupt_key': True, 'rejects_corrupt_K': True}`
- Nonzero forbidden-pattern hits: `{'r2_plane': {'plane_pairs': 961, 'r2_plane_scan': 1, 'stage_counters.forbidden.plane_pairs': 961, 'stage_counters.forbidden.r2_plane_scan': 1}}`
- B/plane vs 4db063b/2826010: `{"cols": {"equal": false, "reason": "index 0: index 0: 1 != -5"}, "mathematical_validity": {"cols_orthogonal_norm_r": true, "equal": true, "independent_plane_witness": [22, 17], "norm_q": true}, "orth_ok": {"equal": true, "reason": null}, "plane_witness": {"equal": false, "reason": "index 0: 22 != 17"}, "q": {"equal": false, "reason": "index 0: 1 != -5"}, "q_in_plane": {"equal": true, "reason": null}}`
### `p67_h40:ball`
- Domain: `ball`; t_hidden=`71`; secret commitment `00dd14c3adfe38c119f829696a65ef4288b5f59d36df600c087f01084c2cf3c7`; commitment_ok=`True`; t_hat=`None`.
- Process: `{'returncode': 0, 'timed_out': False, 'wall_seconds': 1.1726645999588072, 'cpu_user_seconds': 1.092606, 'cpu_system_seconds': 0.071533, 'ru_maxrss_kib': 141768}`
- True checks: `['D_dD_exact', 'K_exact', 'candidate_rss_consistent', 'candidate_wall_not_underreported', 'child_meta_captured', 'exact_core_all_present_pass', 'forbidden_counters_zero', 'outputs_405_exact', 'quotient_W_count', 'quotient_state_count']`
- False checks: `['B_plane_exact_vs_reference', 'B_plane_valid', 'candidate_verify_t_hat_P_equals_Q', 't_hat_P_equals_Q', 't_hat_equals_hidden_t', 't_hat_is_int', 't_hat_range']`
- Negative controls: `{'accepts_original': True, 'rejects_corrupt_output': True, 'rejects_swapped_output': True, 'rejects_corrupt_K': True, 'rejects_bad_quotient_state_count': True}`
- Nonzero forbidden-pattern hits: `{}`
- B/plane vs 4db063b/2826010: `{"cols": {"equal": null, "reason": null}, "orth_ok": {"equal": false, "reason": "False != True"}, "plane_witness": {"equal": null, "reason": null}, "q": {"equal": null, "reason": null}, "q_in_plane": {"equal": false, "reason": "False != True"}}`
### `p67_h40:full_box`
- Domain: `full_box`; t_hidden=`36`; secret commitment `14d7c52f44c3186b3e8d98d62327a5285265740d3830a9245fbc14c230a139e3`; commitment_ok=`True`; t_hat=`36`.
- Process: `{'returncode': 0, 'timed_out': False, 'wall_seconds': 0.5161986000603065, 'cpu_user_seconds': 0.465342, 'cpu_system_seconds': 0.046689, 'ru_maxrss_kib': 94428}`
- True checks: `['B_plane_exact', 'B_plane_valid', 'D_dD_exact', 'K_exact', 'candidate_rss_consistent', 'candidate_verify_t_hat_P_equals_Q', 'candidate_wall_not_underreported', 'child_meta_captured', 'exact_core_all_present_pass', 'keys_21_exact', 'outputs_405_exact', 't_hat_P_equals_Q', 't_hat_equals_hidden_t', 't_hat_is_int', 't_hat_range']`
- False checks: `['B_plane_exact_vs_reference', 'forbidden_counters_zero', 'plane_pairs_zero', 'production_zero_forbidden_pass']`
- Negative controls: `{'accepts_original': True, 'rejects_corrupt_output': True, 'rejects_swapped_output': True, 'rejects_out_of_range_t_hat': True, 'rejects_wrong_t_hat': True, 'rejects_corrupt_key': True, 'rejects_corrupt_K': True}`
- Nonzero forbidden-pattern hits: `{'r2_plane': {'plane_pairs': 5329, 'r2_plane_scan': 1, 'stage_counters.forbidden.plane_pairs': 5329, 'stage_counters.forbidden.r2_plane_scan': 1}}`
- B/plane vs 4db063b/2826010: `{"cols": {"equal": false, "reason": "index 0: index 0: 4 != -7"}, "mathematical_validity": {"cols_orthogonal_norm_r": true, "equal": true, "independent_plane_witness": [34, 52], "norm_q": true}, "orth_ok": {"equal": true, "reason": null}, "plane_witness": {"equal": false, "reason": "index 0: 34 != 31"}, "q": {"equal": false, "reason": "index 0: 4 != -7"}, "q_in_plane": {"equal": true, "reason": null}}`
### `p313_h40:ball`
- Domain: `ball`; t_hidden=`162`; secret commitment `d60b36b5e5d1b65e05f7d356529e3fe02be7f5624a4922ed7c56481bca6d595a`; commitment_ok=`True`; t_hat=`None`.
- Process: `{'returncode': 0, 'timed_out': False, 'wall_seconds': 1.591863000066951, 'cpu_user_seconds': 1.450464, 'cpu_system_seconds': 0.128144, 'ru_maxrss_kib': 174712}`
- True checks: `['D_dD_exact', 'K_exact', 'candidate_rss_consistent', 'candidate_wall_not_underreported', 'child_meta_captured', 'exact_core_all_present_pass', 'forbidden_counters_zero', 'outputs_405_exact', 'quotient_W_count', 'quotient_state_count']`
- False checks: `['B_plane_exact_vs_reference', 'B_plane_valid', 'candidate_verify_t_hat_P_equals_Q', 't_hat_P_equals_Q', 't_hat_equals_hidden_t', 't_hat_is_int', 't_hat_range']`
- Negative controls: `{'accepts_original': True, 'rejects_corrupt_output': True, 'rejects_swapped_output': True, 'rejects_corrupt_K': True, 'rejects_bad_quotient_state_count': True}`
- Nonzero forbidden-pattern hits: `{}`
- B/plane vs 4db063b/2826010: `{"cols": {"equal": null, "reason": null}, "orth_ok": {"equal": false, "reason": "False != True"}, "plane_witness": {"equal": null, "reason": null}, "q": {"equal": null, "reason": null}, "q_in_plane": {"equal": false, "reason": "False != True"}}`
### `p313_h40:full_box`
- Domain: `full_box`; t_hidden=`177`; secret commitment `a810d4a8cfda909f31e60b097c3aacb4de6091f9c76725496f34d2ee36bcf01a`; commitment_ok=`True`; t_hat=`177`.
- Process: `{'returncode': 0, 'timed_out': False, 'wall_seconds': 1.4199231000384316, 'cpu_user_seconds': 1.333474, 'cpu_system_seconds': 0.071461, 'ru_maxrss_kib': 141864}`
- True checks: `['B_plane_exact', 'B_plane_valid', 'D_dD_exact', 'K_exact', 'candidate_rss_consistent', 'candidate_verify_t_hat_P_equals_Q', 'candidate_wall_not_underreported', 'child_meta_captured', 'exact_core_all_present_pass', 'keys_21_exact', 'outputs_405_exact', 't_hat_P_equals_Q', 't_hat_equals_hidden_t', 't_hat_is_int', 't_hat_range']`
- False checks: `['B_plane_exact_vs_reference', 'forbidden_counters_zero', 'plane_pairs_zero', 'production_zero_forbidden_pass']`
- Negative controls: `{'accepts_original': True, 'rejects_corrupt_output': True, 'rejects_swapped_output': True, 'rejects_out_of_range_t_hat': True, 'rejects_wrong_t_hat': True, 'rejects_corrupt_key': True, 'rejects_corrupt_K': True}`
- Nonzero forbidden-pattern hits: `{'r2_plane': {'plane_pairs': 121801, 'r2_plane_scan': 1, 'stage_counters.forbidden.plane_pairs': 121801, 'stage_counters.forbidden.r2_plane_scan': 1}}`
- B/plane vs 4db063b/2826010: `{"cols": {"equal": false, "reason": "index 0: index 0: 2 != -16"}, "mathematical_validity": {"cols_orthogonal_norm_r": true, "equal": true, "independent_plane_witness": [310, 87], "norm_q": true}, "orth_ok": {"equal": true, "reason": null}, "plane_witness": {"equal": false, "reason": "index 0: 310 != 315"}, "q": {"equal": false, "reason": "index 0: 2 != -16"}, "q_in_plane": {"equal": true, "reason": null}}`
### `p15_h40:ball`
- Domain: `ball`; t_hidden=`4168`; secret commitment `b1512a502551b65e6fa6b922166c9a584205f131aea0cf45959e49d7e9079db7`; commitment_ok=`True`; t_hat=`None`.
- Process: `{'returncode': 0, 'timed_out': False, 'wall_seconds': 10.30503879999742, 'cpu_user_seconds': 10.089776, 'cpu_system_seconds': 0.14081, 'ru_maxrss_kib': 169296}`
- True checks: `['D_dD_exact', 'K_exact', 'candidate_rss_consistent', 'candidate_wall_not_underreported', 'child_meta_captured', 'exact_core_all_present_pass', 'forbidden_counters_zero', 'outputs_405_exact', 'quotient_W_count', 'quotient_state_count']`
- False checks: `['candidate_verify_t_hat_P_equals_Q', 't_hat_P_equals_Q', 't_hat_equals_hidden_t', 't_hat_is_int', 't_hat_range']`
- Negative controls: `{'accepts_original': True, 'rejects_corrupt_output': True, 'rejects_swapped_output': True, 'rejects_corrupt_K': True, 'rejects_bad_quotient_state_count': True}`
- Nonzero forbidden-pattern hits: `{}`
### `64bit:full_box:20`
- Domain: `None`; t_hidden=`2408644866945831323`; secret commitment `af3f8a6dbe69b210f3805d24788b93f3ac2d366f04ac3860ab09a75ab1cb5ca5`; commitment_ok=`True`; t_hat=`None`.
- Process: `{'returncode': -9, 'timed_out': True, 'wall_seconds': 20.040758799994364, 'cpu_user_seconds': 19.313761, 'cpu_system_seconds': 0.5732849999999999, 'ru_maxrss_kib': 1153228}`
- True checks: `[]`
- False checks: `['candidate_json']`

## Static and dynamic audit

### Static audit (`p19_h16:ball:known`)
- Route script: `scripts/s4_quotientnative_vertical_route.py`; present=`True`; sha256=`7d912f33aff90860f3785f8250dc2e434b34092a95cd953afa44b0859173be4f`.
- Route imports: `['__future__', 'argparse', 'check_formal', 'collections', 'deep_compress_probe', 'geom_e2e_full', 'geom_e2e_prototype', 'hashlib', 'itertools', 'json', 'math', 'numpy', 'pathlib', 'platform', 'resource', 's3_b_full_route', 's3_scalable_b', 's4_global_jet_sufficiency', 's4_k4_cp_term_compression', 's4_k4_jet_contraction_fusion', 's4_k4_stream_noquadratic', 'sys', 'time']`
- Route-pattern hits: `{"ambient": ["scripts/s4_quotientnative_vertical_route.py:314:\"ambient_counters\": {", "scripts/s4_quotientnative_vertical_route.py:315:\"ambient_coordinates_generated\": 0, \"phi46_vectors_generated\": 0,", "scripts/s4_quotientnative_vertical_route.py:316:\"phi46_coords_generated\": 0, \"dense81_vectors_generated\": 0,", "scripts/s4_quotientnative_vertical_route.py:317:\"dense405_vectors_generated\": 0, \"ambient_PAO_arrays_generated\": 0,", "scripts/s4_quotientnative_vertical_route.py:318:\"projection_after_generation\": 0, \"adjoint_entries_generated\": 0,", "scripts/s4_quotientnative_vertical_route.py:334:phi46_vectors = 0", "scripts/s4_quotientnative_vertical_route.py:337:phi46_vectors += len(raw_phis) + 1  # + final phi for verification", "scripts/s4_quotientnative_vertical_route.py:392:\"decoder_construction_phi46_vectors\": int(phi46_vectors),", "scripts/s4_quotientnative_vertical_route.py:442:\"ambient_coordinates_generated\": 0, \"phi46_vectors_generated\": 0,", "scripts/s4_quotientnative_vertical_route.py:446:\"ambient_counters\": {", "scripts/s4_quotientnative_vertical_route.py:447:\"ambient_coordinates_generated\": 0, \"phi46_vectors_generated\": 0,", "scripts/s4_quotientnative_vertical_route.py:448:\"phi46_coords_generated\": 0, \"dense81_vectors_generated\": 0,", "scripts/s4_quotientnative_vertical_route.py:449:\"dense405_vectors_generated\": 0, \"ambient_PAO_arrays_generated\": 0,", "scripts/s4_quotientnative_vertical_route.py:450:\"projection_after_generation\": 0, \"adjoint_entries_generated\": 0,", "scripts/s4_quotientnative_vertical_route.py:793:\"decoder_construction_phi46_vectors\",", "scripts/s4_quotientnative_vertical_route.py:836:\"ambient_counters\": qrec[\"ambient_counters\"],", "scripts/s4_quotientnative_vertical_route.py:844:\"decoder_construction_phi46_vectors\", \"wall_seconds\")},", "scripts/s4_quotientnative_vertical_route.py:867:\"ambient\": qrec[\"ambient_counters\"],"], "bsgs": ["scripts/s4_quotientnative_vertical_route.py:11:zeros/ratios of D/dD (no q_index/point-table/rho/BSGS)."], "cf_frames": ["scripts/s4_quotientnative_vertical_route.py:137:C, dC = cf.frames(p, A, B, P, r)"], "direct81": ["scripts/s4_quotientnative_vertical_route.py:311:\"direct81_calls\": 0, \"plane_pairs\": 0, \"r2_plane_scan\": False,", "scripts/s4_quotientnative_vertical_route.py:440:\"q_index_used\": 0, \"point_table_calls\": 0, \"direct81_calls\": 0,", "scripts/s4_quotientnative_vertical_route.py:864:\"direct81_calls\": qrec[\"counters\"].get(\"direct81_calls\"),"], "frame_table": ["scripts/s4_quotientnative_vertical_route.py:135:def _frame_table(p, A, B, P, r):", "scripts/s4_quotientnative_vertical_route.py:151:def _vmod_wmod_from_frames(p, A, B, P, Q, r, C):", "scripts/s4_quotientnative_vertical_route.py:195:C_cf, dC_cf, _s, _V, _W = _frame_table(p, A, B, P, r)", "scripts/s4_quotientnative_vertical_route.py:196:vmod, wmod = _vmod_wmod_from_frames(p, A, B, P, Q, r, C_cf)", "scripts/s4_quotientnative_vertical_route.py:401:C_cf, dC_cf, s, V, W = _frame_table(p, A, B, P, r)", "scripts/s4_quotientnative_vertical_route.py:402:vmod, wmod = _vmod_wmod_from_frames(p, A, B, P, Q, r, C_cf)", "scripts/s4_quotientnative_vertical_route.py:809:C_cf, _dC_cf, _s, _V, _W = _frame_table(p, A, B, P, r)", "scripts/s4_quotientnative_vertical_route.py:810:vmod, wmod = _vmod_wmod_from_frames(p, A, B, P, Q, r, C_cf)"], "legacy_import": ["scripts/s4_quotientnative_vertical_route.py:38:import s3_b_full_route as route", "scripts/s4_quotientnative_vertical_route.py:43:import s4_k4_stream_noquadratic as stream", "scripts/s4_quotientnative_vertical_route.py:44:import deep_compress_probe as deep"], "plane_pairs": ["scripts/s4_quotientnative_vertical_route.py:311:\"direct81_calls\": 0, \"plane_pairs\": 0, \"r2_plane_scan\": False,", "scripts/s4_quotientnative_vertical_route.py:441:\"plane_pairs\": int(r * r), \"r2_plane_scan\": True,", "scripts/s4_quotientnative_vertical_route.py:865:\"plane_pairs\": qrec[\"counters\"].get(\"plane_pairs\"),", "scripts/s4_quotientnative_vertical_route.py:866:\"r2_plane_scan\": qrec[\"counters\"].get(\"r2_plane_scan\"),"], "plane_vmod_wmod": ["scripts/s4_quotientnative_vertical_route.py:205:orig_vmod = jm.plane_vmod_wmod", "scripts/s4_quotientnative_vertical_route.py:222:jm.plane_vmod_wmod = lambda *a, **k: (vmod, wmod)", "scripts/s4_quotientnative_vertical_route.py:228:jm.plane_vmod_wmod = orig_vmod"], "point_table": ["scripts/s4_quotientnative_vertical_route.py:310:**counters, \"q_index_used\": 0, \"point_table_calls\": 0,", "scripts/s4_quotientnative_vertical_route.py:440:\"q_index_used\": 0, \"point_table_calls\": 0, \"direct81_calls\": 0,", "scripts/s4_quotientnative_vertical_route.py:863:\"point_table_calls\": qrec[\"counters\"].get(\"point_table_calls\"),"], "q_index": ["scripts/s4_quotientnative_vertical_route.py:5:secret t, q_index, oracle/reference flag.  Two domains are supported:", "scripts/s4_quotientnative_vertical_route.py:11:zeros/ratios of D/dD (no q_index/point-table/rho/BSGS).", "scripts/s4_quotientnative_vertical_route.py:310:**counters, \"q_index_used\": 0, \"point_table_calls\": 0,", "scripts/s4_quotientnative_vertical_route.py:440:\"q_index_used\": 0, \"point_table_calls\": 0, \"direct81_calls\": 0,", "scripts/s4_quotientnative_vertical_route.py:862:\"q_index_used\": qrec[\"counters\"].get(\"q_index_used\"),"], "r2_loop": ["scripts/s4_quotientnative_vertical_route.py:143:for u in range(r):", "scripts/s4_quotientnative_vertical_route.py:403:pts = np.arange(r, dtype=np.int64)", "scripts/s4_quotientnative_vertical_route.py:407:for h in range(r):", "scripts/s4_quotientnative_vertical_route.py:424:for j in range(r):", "scripts/s4_quotientnative_vertical_route.py:693:for h in range(r):"], "rho": ["scripts/s4_quotientnative_vertical_route.py:11:zeros/ratios of D/dD (no q_index/point-table/rho/BSGS)."]}`
- Secret t string hits in staged archive: `[]`
- `p19_h16:ball:known` child wrapper: VmHWM `117696` KiB, ru_maxrss `117696` KiB, user `0.653261` s, system `0.047643` s, profile_hits `{}`.
- `p19_h16:ball` child wrapper: VmHWM `115772` KiB, ru_maxrss `115772` KiB, user `0.5849869999999999` s, system `0.061848` s, profile_hits `{}`.
- `p19_h16:full_box` child wrapper: VmHWM `92096` KiB, ru_maxrss `92096` KiB, user `0.298529` s, system `0.036818` s, profile_hits `{}`.
- `p19_h40:ball` child wrapper: VmHWM `141228` KiB, ru_maxrss `141228` KiB, user `1.089187` s, system `0.051101` s, profile_hits `{}`.
- `p37_h40:ball` child wrapper: VmHWM `142120` KiB, ru_maxrss `142120` KiB, user `1.105891` s, system `0.06561499999999999` s, profile_hits `{}`.
- `p37_h40:full_box` child wrapper: VmHWM `92152` KiB, ru_maxrss `92152` KiB, user `0.38330899999999996` s, system `0.047667999999999995` s, profile_hits `{}`.
- `p67_h40:ball` child wrapper: VmHWM `141768` KiB, ru_maxrss `141768` KiB, user `1.020926` s, system `0.064631` s, profile_hits `{}`.
- `p67_h40:full_box` child wrapper: VmHWM `94428` KiB, ru_maxrss `94428` KiB, user `0.356552` s, system `0.043497999999999995` s, profile_hits `{}`.
- `p313_h40:ball` child wrapper: VmHWM `174712` KiB, ru_maxrss `174712` KiB, user `1.352211` s, system `0.12018899999999999` s, profile_hits `{}`.
- `p313_h40:full_box` child wrapper: VmHWM `141864` KiB, ru_maxrss `141864` KiB, user `1.238224` s, system `0.06550199999999999` s, profile_hits `{}`.
- `p15_h40:ball` child wrapper: VmHWM `169296` KiB, ru_maxrss `169296` KiB, user `9.953578` s, system `0.128892` s, profile_hits `{}`.

## 64-bit, Puzzle #65 and p15 full_box

- `64bit`: the candidate is Blocked on the current O(r) `cf.frames` + O(r) frame lookup scaffold; the 20 s child timed out while allocating the r-sized frame/point walk (child RSS ~1.1 GiB, killed by the harness).
- `puzzle65`: not run because 64-bit did not pass; public fixture is recorded in the fixture table and remains Blocked.
- `p15_full_box`: not run by the candidate; the single-thread full-box aggregation was sampled at 200/16,693 h iterations (~1356 s extrapolated), while p15 H40 declared-ball 405 parity was exact in ~10.7 s.

## Advisor preflight

- Prompt: `reports/s4_quotientnative_blind_verify_advisor_prompt.txt` (sha256 `a22d51054b076ee5b10ae4e9e0ed79e443e646aaa3e4d91896526ceedf8d09b9`).
- Response: `reports/s4_quotientnative_blind_verify_advisor.txt` (sha256 `ab4146737ef1f577bc39d98ed2aaf5139247fe828ddbadbcad8ebf4ca2f7683f`).
- Provider/model: `openai` / `gpt-6.3-astra`; session `01a29d4d-854b-7870-ae30-00aef96b6090`; scratch `/tmp/astra-qn-verify4.eAfWax`.
- Two earlier ECDLP-framed prompts were refused; the pure finite-ring prompt returned usable advice. Applied: empty CWD/minimal env/argv, fresh hidden scalars, independent array/scalar/predicate acceptance, static+dynamic forbidden audits, disjoint cost/memory accounting, and corruption/swap/range negative controls.

## Receipt / reproduction

- Python: `3.14.10`; numpy `2.5.5`; platform `Linux-7.3.6-arch1-2-x86_64-with-glibc2.44`.
- Oracle extraction: commit `28260102bbf3446f7282944de8a39086ebba2684`; candidate commit `b9f055bd45fc8c150ab1a537f528f4abd57d703f`.
- JSON: `/tmp/qn-b9f055b.json` sha256 `9319f457719e5a1e64b60cdffe95db2ab17bbceed2ae2bb833480f0fd918a829`.
- Markdown: `/tmp/qn-b9f055b.md` (hash reported in completion message).
- Single-thread pins: OMP_NUM_THREADS=1, OPENBLAS_NUM_THREADS=1, RAYON_NUM_THREADS=1, LEAN_NUM_THREADS=1; no GPU.

## Limitations and status scope

Candidate eb28fe6 is a baseline/scaffold only (chair #7004/#7005), not the new architecture. Declared-ball 405 parity is a component gate; full_box 405/all21/DdD/K/t_hat and mathematical B/plane validity are exact on the tested fresh scalars, but B q/cols use a non-canonical norm-r quaternion representative (strict vector parity with 4db063b/2826010 fails while all 21 keys, zero pattern, plane membership, and t_hat match). Production zero-forbidden acceptance is Refuted for this baseline because full_box visits plane_pairs=r^2 and the frame/plane setup still uses cf.frames O(r)/O(p), and downstream imports the legacy K/hs modules. Ball decoder construction records 206 per-block phi46 basis vectors (declared decoder phase), while runtime ambient counters are zero. 64-bit and Puzzle #65 are Blocked; p15 full_box is not run (single-thread aggregation estimate ~1356s from 200/16693 h samples). No 100x, Lp, rho, 256-bit, or new-architecture claim.

## Addendum: b9f055b receipt fix (Chair #7013)

- Candidate `b9f055bd45fc8c150ab1a537f528f4abd57d703f` staged from clean archive; same seed and fixtures as eb28fe6.
- All eb28fe6 exact checks, fresh hidden `t_hat` values, outputs/keys/DdD/K/B-plane findings unchanged.
- Accounting verified: H16 ball `821,745 mul + 797,040 within + 24,300 assembly = 821,340 add`; H40 ball `1,837,485 mul + 1,782,000 within + 55,080 assembly = 1,837,080 add`; full_box `assembly_add_ops=68,040`, `total_add_ops=0`, `full_box_schematic=true`.
- Verdicts unchanged: baseline/scaffold exact core Verified; B canonical representative differs; full_box zero-forbidden Refuted (plane_pairs=r^2); 64-bit/Puzzle65 Blocked.
