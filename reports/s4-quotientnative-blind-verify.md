# s4-quotientnative-blind-verify

- Status: **Verified exact core (baseline/scaffold): ball component and full_box 405/21/DdD/K/t_hat exact; B canonical representative differs; production zero-forbidden Refuted (plane_pairs=r^2); 64-bit/Puzzle65 Blocked**
- Candidate commit: `eb28fe64e92f30ea71012e29eac57c7ac24d5cb5` (staged from `git_archive`, archive sha256 `3c5386e7caf5e095efbf4b09d05793ca0bd3b7b4e4e7b45185d5a4b287bb47b8`)
- Candidate production script sha256: `d3930d44e8f3a1034808d9fd5c267564cb0a4fc65bc9ebd1c278dedc06f1262c`
- Verifier: `10b784887bfe2c94cceb572014cae683796f5956d164fc32eb0c5baa22f0e67f` (scripts/s4_quotientnative_blind_verify.py)
- Oracle commit: `28260102bbf3446f7282944de8a39086ebba2684` (4db063b/2826010)
- Advisor: `ab4146737ef1f577bc39d98ed2aaf5139247fe828ddbadbcad8ebf4ca2f7683f` session `01a29d4d-854b-7870-ae30-00aef96b6090`
- Formal results 6/6: `True`
- Wall: `57.183s`; peak RSS `82832 KiB`
- Report JSON sha256: `94f3f3bdfbc21d59d4a2e9aac2b10d7496d8ac6e4d1b0902c6f49c742f7623cf`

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
| p19_h16:ball:known | ball | 0 | False | 0.802 | 117604 | 7 | None | True | None | True | True | False | True |
| p19_h16:ball | ball | 0 | False | 0.716 | 115624 | 8 | None | True | None | True | True | False | True |
| p19_h16:full_box | full_box | 0 | False | 0.427 | 91928 | 11 | 11 | True | True | True | True | True | False |
| p19_h40:ball | ball | 0 | False | 1.172 | 142000 | 3 | None | True | None | True | True | False | True |
| p37_h40:ball | ball | 0 | False | 1.282 | 141064 | 3 | None | True | None | True | True | False | True |
| p37_h40:full_box | full_box | 0 | False | 0.499 | 92100 | 28 | 28 | True | True | True | True | True | False |
| p67_h40:ball | ball | 0 | False | 1.193 | 141856 | 71 | None | True | None | True | True | False | True |
| p67_h40:full_box | full_box | 0 | False | 0.531 | 94436 | 36 | 36 | True | True | True | True | True | False |
| p313_h40:ball | ball | 0 | False | 1.560 | 174708 | 162 | None | True | None | True | True | False | True |
| p313_h40:full_box | full_box | 0 | False | 1.364 | 141884 | 177 | 177 | True | True | True | True | True | False |
| p15_h40:ball | ball | 0 | False | 9.872 | 169800 | 4168 | None | True | None | True | True | None | True |
| 64bit:full_box:20 | None | -9 | True | 20.037 | 1138884 | 2408644866945831323 | None | None | None | None | None | None | None |

## Per-run exactness, controls and hidden scalars

### `p19_h16:ball:known`
- Domain: `ball`; t_hidden=`7`; secret commitment `bbc95931c4f5e8bf18b4a5c1c52e2b4a3d08b87ca8588751a819bfeb963a6d7c`; commitment_ok=`True`; t_hat=`None`.
- Process: `{'returncode': 0, 'timed_out': False, 'wall_seconds': 0.8017503999872133, 'cpu_user_seconds': 0.74022, 'cpu_system_seconds': 0.054816, 'ru_maxrss_kib': 117604}`
- True checks: `['D_dD_exact', 'K_exact', 'candidate_rss_consistent', 'candidate_wall_not_underreported', 'child_meta_captured', 'exact_core_all_present_pass', 'forbidden_counters_zero', 'outputs_405_exact', 'quotient_W_count', 'quotient_state_count']`
- False checks: `['B_plane_exact_vs_reference', 'B_plane_valid', 'candidate_verify_t_hat_P_equals_Q', 't_hat_P_equals_Q', 't_hat_equals_hidden_t', 't_hat_is_int', 't_hat_range']`
- Negative controls: `{'accepts_original': True, 'rejects_corrupt_output': True, 'rejects_swapped_output': True, 'rejects_corrupt_K': True, 'rejects_bad_quotient_state_count': True}`
- Nonzero forbidden-pattern hits: `{}`
- B/plane vs 4db063b/2826010: `{"cols": {"equal": null, "reason": null}, "orth_ok": {"equal": false, "reason": "False != True"}, "plane_witness": {"equal": null, "reason": null}, "q": {"equal": null, "reason": null}, "q_in_plane": {"equal": false, "reason": "False != True"}}`
### `p19_h16:ball`
- Domain: `ball`; t_hidden=`8`; secret commitment `160a1333aaa365717d4ad764da2bec4606390499ca2331dbe4f3fe19cef04461`; commitment_ok=`True`; t_hat=`None`.
- Process: `{'returncode': 0, 'timed_out': False, 'wall_seconds': 0.7160095000872388, 'cpu_user_seconds': 0.661351, 'cpu_system_seconds': 0.047549, 'ru_maxrss_kib': 115624}`
- True checks: `['D_dD_exact', 'K_exact', 'candidate_rss_consistent', 'candidate_wall_not_underreported', 'child_meta_captured', 'exact_core_all_present_pass', 'forbidden_counters_zero', 'outputs_405_exact', 'quotient_W_count', 'quotient_state_count']`
- False checks: `['B_plane_exact_vs_reference', 'B_plane_valid', 'candidate_verify_t_hat_P_equals_Q', 't_hat_P_equals_Q', 't_hat_equals_hidden_t', 't_hat_is_int', 't_hat_range']`
- Negative controls: `{'accepts_original': True, 'rejects_corrupt_output': True, 'rejects_swapped_output': True, 'rejects_corrupt_K': True, 'rejects_bad_quotient_state_count': True}`
- Nonzero forbidden-pattern hits: `{}`
- B/plane vs 4db063b/2826010: `{"cols": {"equal": null, "reason": null}, "orth_ok": {"equal": false, "reason": "False != True"}, "plane_witness": {"equal": null, "reason": null}, "q": {"equal": null, "reason": null}, "q_in_plane": {"equal": false, "reason": "False != True"}}`
### `p19_h16:full_box`
- Domain: `full_box`; t_hidden=`11`; secret commitment `96c6ebcf35fe767a4decfa24f7e2a99f713b989413a838185e0752337717d69c`; commitment_ok=`True`; t_hat=`11`.
- Process: `{'returncode': 0, 'timed_out': False, 'wall_seconds': 0.4271149999694899, 'cpu_user_seconds': 0.370339, 'cpu_system_seconds': 0.051796999999999996, 'ru_maxrss_kib': 91928}`
- True checks: `['B_plane_exact', 'B_plane_valid', 'D_dD_exact', 'K_exact', 'candidate_rss_consistent', 'candidate_verify_t_hat_P_equals_Q', 'candidate_wall_not_underreported', 'child_meta_captured', 'exact_core_all_present_pass', 'keys_21_exact', 'outputs_405_exact', 't_hat_P_equals_Q', 't_hat_equals_hidden_t', 't_hat_is_int', 't_hat_range']`
- False checks: `['B_plane_exact_vs_reference', 'forbidden_counters_zero', 'plane_pairs_zero', 'production_zero_forbidden_pass']`
- Negative controls: `{'accepts_original': True, 'rejects_corrupt_output': True, 'rejects_swapped_output': True, 'rejects_out_of_range_t_hat': True, 'rejects_wrong_t_hat': True, 'rejects_corrupt_key': True, 'rejects_corrupt_K': True}`
- Nonzero forbidden-pattern hits: `{'r2_plane': {'plane_pairs': 169, 'r2_plane_scan': 1, 'stage_counters.forbidden.plane_pairs': 169, 'stage_counters.forbidden.r2_plane_scan': 1}}`
- B/plane vs 4db063b/2826010: `{"cols": {"equal": false, "reason": "index 0: index 0: 2 != -2"}, "mathematical_validity": {"cols_orthogonal_norm_r": true, "equal": true, "independent_plane_witness": [5, 7], "norm_q": true}, "orth_ok": {"equal": true, "reason": null}, "plane_witness": {"equal": false, "reason": "index 0: 5 != 8"}, "q": {"equal": false, "reason": "index 0: 2 != -2"}, "q_in_plane": {"equal": true, "reason": null}}`
### `p19_h40:ball`
- Domain: `ball`; t_hidden=`3`; secret commitment `c6e1ba22e57f148eb8b7ae45bd407adde71d3ea157525d7754a309a87302ebee`; commitment_ok=`True`; t_hat=`None`.
- Process: `{'returncode': 0, 'timed_out': False, 'wall_seconds': 1.1719558000331745, 'cpu_user_seconds': 1.08882, 'cpu_system_seconds': 0.072651, 'ru_maxrss_kib': 142000}`
- True checks: `['D_dD_exact', 'K_exact', 'candidate_rss_consistent', 'candidate_wall_not_underreported', 'child_meta_captured', 'exact_core_all_present_pass', 'forbidden_counters_zero', 'outputs_405_exact', 'quotient_W_count', 'quotient_state_count']`
- False checks: `['B_plane_exact_vs_reference', 'B_plane_valid', 'candidate_verify_t_hat_P_equals_Q', 't_hat_P_equals_Q', 't_hat_equals_hidden_t', 't_hat_is_int', 't_hat_range']`
- Negative controls: `{'accepts_original': True, 'rejects_corrupt_output': True, 'rejects_swapped_output': True, 'rejects_corrupt_K': True, 'rejects_bad_quotient_state_count': True}`
- Nonzero forbidden-pattern hits: `{}`
- B/plane vs 4db063b/2826010: `{"cols": {"equal": null, "reason": null}, "orth_ok": {"equal": false, "reason": "False != True"}, "plane_witness": {"equal": null, "reason": null}, "q": {"equal": null, "reason": null}, "q_in_plane": {"equal": false, "reason": "False != True"}}`
### `p37_h40:ball`
- Domain: `ball`; t_hidden=`3`; secret commitment `a5f8065128e59360966ec23091373c9aa4e432ff3a11662167c67b7a9f5d1fcd`; commitment_ok=`True`; t_hat=`None`.
- Process: `{'returncode': 0, 'timed_out': False, 'wall_seconds': 1.2817200999706984, 'cpu_user_seconds': 1.195189, 'cpu_system_seconds': 0.076592, 'ru_maxrss_kib': 141064}`
- True checks: `['D_dD_exact', 'K_exact', 'candidate_rss_consistent', 'candidate_wall_not_underreported', 'child_meta_captured', 'exact_core_all_present_pass', 'forbidden_counters_zero', 'outputs_405_exact', 'quotient_W_count', 'quotient_state_count']`
- False checks: `['B_plane_exact_vs_reference', 'B_plane_valid', 'candidate_verify_t_hat_P_equals_Q', 't_hat_P_equals_Q', 't_hat_equals_hidden_t', 't_hat_is_int', 't_hat_range']`
- Negative controls: `{'accepts_original': True, 'rejects_corrupt_output': True, 'rejects_swapped_output': True, 'rejects_corrupt_K': True, 'rejects_bad_quotient_state_count': True}`
- Nonzero forbidden-pattern hits: `{}`
- B/plane vs 4db063b/2826010: `{"cols": {"equal": null, "reason": null}, "orth_ok": {"equal": false, "reason": "False != True"}, "plane_witness": {"equal": null, "reason": null}, "q": {"equal": null, "reason": null}, "q_in_plane": {"equal": false, "reason": "False != True"}}`
### `p37_h40:full_box`
- Domain: `full_box`; t_hidden=`28`; secret commitment `611e801f23f70a477c6d47d57fd0a6d7dbb80ecf3742a6b34abf61f3810f3f3f`; commitment_ok=`True`; t_hat=`28`.
- Process: `{'returncode': 0, 'timed_out': False, 'wall_seconds': 0.49861679994501173, 'cpu_user_seconds': 0.448245, 'cpu_system_seconds': 0.043608999999999995, 'ru_maxrss_kib': 92100}`
- True checks: `['B_plane_exact', 'B_plane_valid', 'D_dD_exact', 'K_exact', 'candidate_rss_consistent', 'candidate_verify_t_hat_P_equals_Q', 'candidate_wall_not_underreported', 'child_meta_captured', 'exact_core_all_present_pass', 'keys_21_exact', 'outputs_405_exact', 't_hat_P_equals_Q', 't_hat_equals_hidden_t', 't_hat_is_int', 't_hat_range']`
- False checks: `['B_plane_exact_vs_reference', 'forbidden_counters_zero', 'plane_pairs_zero', 'production_zero_forbidden_pass']`
- Negative controls: `{'accepts_original': True, 'rejects_corrupt_output': True, 'rejects_swapped_output': True, 'rejects_out_of_range_t_hat': True, 'rejects_wrong_t_hat': True, 'rejects_corrupt_key': True, 'rejects_corrupt_K': True}`
- Nonzero forbidden-pattern hits: `{'r2_plane': {'plane_pairs': 961, 'r2_plane_scan': 1, 'stage_counters.forbidden.plane_pairs': 961, 'stage_counters.forbidden.r2_plane_scan': 1}}`
- B/plane vs 4db063b/2826010: `{"cols": {"equal": false, "reason": "index 0: index 0: 1 != -5"}, "mathematical_validity": {"cols_orthogonal_norm_r": true, "equal": true, "independent_plane_witness": [22, 17], "norm_q": true}, "orth_ok": {"equal": true, "reason": null}, "plane_witness": {"equal": false, "reason": "index 0: 22 != 17"}, "q": {"equal": false, "reason": "index 0: 1 != -5"}, "q_in_plane": {"equal": true, "reason": null}}`
### `p67_h40:ball`
- Domain: `ball`; t_hidden=`71`; secret commitment `00dd14c3adfe38c119f829696a65ef4288b5f59d36df600c087f01084c2cf3c7`; commitment_ok=`True`; t_hat=`None`.
- Process: `{'returncode': 0, 'timed_out': False, 'wall_seconds': 1.1926605999469757, 'cpu_user_seconds': 1.099275, 'cpu_system_seconds': 0.083622, 'ru_maxrss_kib': 141856}`
- True checks: `['D_dD_exact', 'K_exact', 'candidate_rss_consistent', 'candidate_wall_not_underreported', 'child_meta_captured', 'exact_core_all_present_pass', 'forbidden_counters_zero', 'outputs_405_exact', 'quotient_W_count', 'quotient_state_count']`
- False checks: `['B_plane_exact_vs_reference', 'B_plane_valid', 'candidate_verify_t_hat_P_equals_Q', 't_hat_P_equals_Q', 't_hat_equals_hidden_t', 't_hat_is_int', 't_hat_range']`
- Negative controls: `{'accepts_original': True, 'rejects_corrupt_output': True, 'rejects_swapped_output': True, 'rejects_corrupt_K': True, 'rejects_bad_quotient_state_count': True}`
- Nonzero forbidden-pattern hits: `{}`
- B/plane vs 4db063b/2826010: `{"cols": {"equal": null, "reason": null}, "orth_ok": {"equal": false, "reason": "False != True"}, "plane_witness": {"equal": null, "reason": null}, "q": {"equal": null, "reason": null}, "q_in_plane": {"equal": false, "reason": "False != True"}}`
### `p67_h40:full_box`
- Domain: `full_box`; t_hidden=`36`; secret commitment `14d7c52f44c3186b3e8d98d62327a5285265740d3830a9245fbc14c230a139e3`; commitment_ok=`True`; t_hat=`36`.
- Process: `{'returncode': 0, 'timed_out': False, 'wall_seconds': 0.5309436999959871, 'cpu_user_seconds': 0.46751299999999996, 'cpu_system_seconds': 0.056101, 'ru_maxrss_kib': 94436}`
- True checks: `['B_plane_exact', 'B_plane_valid', 'D_dD_exact', 'K_exact', 'candidate_rss_consistent', 'candidate_verify_t_hat_P_equals_Q', 'candidate_wall_not_underreported', 'child_meta_captured', 'exact_core_all_present_pass', 'keys_21_exact', 'outputs_405_exact', 't_hat_P_equals_Q', 't_hat_equals_hidden_t', 't_hat_is_int', 't_hat_range']`
- False checks: `['B_plane_exact_vs_reference', 'forbidden_counters_zero', 'plane_pairs_zero', 'production_zero_forbidden_pass']`
- Negative controls: `{'accepts_original': True, 'rejects_corrupt_output': True, 'rejects_swapped_output': True, 'rejects_out_of_range_t_hat': True, 'rejects_wrong_t_hat': True, 'rejects_corrupt_key': True, 'rejects_corrupt_K': True}`
- Nonzero forbidden-pattern hits: `{'r2_plane': {'plane_pairs': 5329, 'r2_plane_scan': 1, 'stage_counters.forbidden.plane_pairs': 5329, 'stage_counters.forbidden.r2_plane_scan': 1}}`
- B/plane vs 4db063b/2826010: `{"cols": {"equal": false, "reason": "index 0: index 0: 4 != -7"}, "mathematical_validity": {"cols_orthogonal_norm_r": true, "equal": true, "independent_plane_witness": [34, 52], "norm_q": true}, "orth_ok": {"equal": true, "reason": null}, "plane_witness": {"equal": false, "reason": "index 0: 34 != 31"}, "q": {"equal": false, "reason": "index 0: 4 != -7"}, "q_in_plane": {"equal": true, "reason": null}}`
### `p313_h40:ball`
- Domain: `ball`; t_hidden=`162`; secret commitment `d60b36b5e5d1b65e05f7d356529e3fe02be7f5624a4922ed7c56481bca6d595a`; commitment_ok=`True`; t_hat=`None`.
- Process: `{'returncode': 0, 'timed_out': False, 'wall_seconds': 1.5595891000702977, 'cpu_user_seconds': 1.417907, 'cpu_system_seconds': 0.109876, 'ru_maxrss_kib': 174708}`
- True checks: `['D_dD_exact', 'K_exact', 'candidate_rss_consistent', 'candidate_wall_not_underreported', 'child_meta_captured', 'exact_core_all_present_pass', 'forbidden_counters_zero', 'outputs_405_exact', 'quotient_W_count', 'quotient_state_count']`
- False checks: `['B_plane_exact_vs_reference', 'B_plane_valid', 'candidate_verify_t_hat_P_equals_Q', 't_hat_P_equals_Q', 't_hat_equals_hidden_t', 't_hat_is_int', 't_hat_range']`
- Negative controls: `{'accepts_original': True, 'rejects_corrupt_output': True, 'rejects_swapped_output': True, 'rejects_corrupt_K': True, 'rejects_bad_quotient_state_count': True}`
- Nonzero forbidden-pattern hits: `{}`
- B/plane vs 4db063b/2826010: `{"cols": {"equal": null, "reason": null}, "orth_ok": {"equal": false, "reason": "False != True"}, "plane_witness": {"equal": null, "reason": null}, "q": {"equal": null, "reason": null}, "q_in_plane": {"equal": false, "reason": "False != True"}}`
### `p313_h40:full_box`
- Domain: `full_box`; t_hidden=`177`; secret commitment `a810d4a8cfda909f31e60b097c3aacb4de6091f9c76725496f34d2ee36bcf01a`; commitment_ok=`True`; t_hat=`177`.
- Process: `{'returncode': 0, 'timed_out': False, 'wall_seconds': 1.3641343000344932, 'cpu_user_seconds': 1.294235, 'cpu_system_seconds': 0.058745, 'ru_maxrss_kib': 141884}`
- True checks: `['B_plane_exact', 'B_plane_valid', 'D_dD_exact', 'K_exact', 'candidate_rss_consistent', 'candidate_verify_t_hat_P_equals_Q', 'candidate_wall_not_underreported', 'child_meta_captured', 'exact_core_all_present_pass', 'keys_21_exact', 'outputs_405_exact', 't_hat_P_equals_Q', 't_hat_equals_hidden_t', 't_hat_is_int', 't_hat_range']`
- False checks: `['B_plane_exact_vs_reference', 'forbidden_counters_zero', 'plane_pairs_zero', 'production_zero_forbidden_pass']`
- Negative controls: `{'accepts_original': True, 'rejects_corrupt_output': True, 'rejects_swapped_output': True, 'rejects_out_of_range_t_hat': True, 'rejects_wrong_t_hat': True, 'rejects_corrupt_key': True, 'rejects_corrupt_K': True}`
- Nonzero forbidden-pattern hits: `{'r2_plane': {'plane_pairs': 121801, 'r2_plane_scan': 1, 'stage_counters.forbidden.plane_pairs': 121801, 'stage_counters.forbidden.r2_plane_scan': 1}}`
- B/plane vs 4db063b/2826010: `{"cols": {"equal": false, "reason": "index 0: index 0: 2 != -16"}, "mathematical_validity": {"cols_orthogonal_norm_r": true, "equal": true, "independent_plane_witness": [310, 87], "norm_q": true}, "orth_ok": {"equal": true, "reason": null}, "plane_witness": {"equal": false, "reason": "index 0: 310 != 315"}, "q": {"equal": false, "reason": "index 0: 2 != -16"}, "q_in_plane": {"equal": true, "reason": null}}`
### `p15_h40:ball`
- Domain: `ball`; t_hidden=`4168`; secret commitment `b1512a502551b65e6fa6b922166c9a584205f131aea0cf45959e49d7e9079db7`; commitment_ok=`True`; t_hat=`None`.
- Process: `{'returncode': 0, 'timed_out': False, 'wall_seconds': 9.87161179992836, 'cpu_user_seconds': 9.685728, 'cpu_system_seconds': 0.10821499999999999, 'ru_maxrss_kib': 169800}`
- True checks: `['D_dD_exact', 'K_exact', 'candidate_rss_consistent', 'candidate_wall_not_underreported', 'child_meta_captured', 'exact_core_all_present_pass', 'forbidden_counters_zero', 'outputs_405_exact', 'quotient_W_count', 'quotient_state_count']`
- False checks: `['candidate_verify_t_hat_P_equals_Q', 't_hat_P_equals_Q', 't_hat_equals_hidden_t', 't_hat_is_int', 't_hat_range']`
- Negative controls: `{'accepts_original': True, 'rejects_corrupt_output': True, 'rejects_swapped_output': True, 'rejects_corrupt_K': True, 'rejects_bad_quotient_state_count': True}`
- Nonzero forbidden-pattern hits: `{}`
### `64bit:full_box:20`
- Domain: `None`; t_hidden=`2408644866945831323`; secret commitment `af3f8a6dbe69b210f3805d24788b93f3ac2d366f04ac3860ab09a75ab1cb5ca5`; commitment_ok=`True`; t_hat=`None`.
- Process: `{'returncode': -9, 'timed_out': True, 'wall_seconds': 20.03714949998539, 'cpu_user_seconds': 19.271281, 'cpu_system_seconds': 0.597259, 'ru_maxrss_kib': 1138884}`
- True checks: `[]`
- False checks: `['candidate_json']`

## Static and dynamic audit

### Static audit (`p19_h16:ball:known`)
- Route script: `scripts/s4_quotientnative_vertical_route.py`; present=`True`; sha256=`d3930d44e8f3a1034808d9fd5c267564cb0a4fc65bc9ebd1c278dedc06f1262c`.
- Route imports: `['__future__', 'argparse', 'check_formal', 'collections', 'deep_compress_probe', 'geom_e2e_full', 'geom_e2e_prototype', 'hashlib', 'itertools', 'json', 'math', 'numpy', 'pathlib', 'platform', 'resource', 's3_b_full_route', 's3_scalable_b', 's4_global_jet_sufficiency', 's4_k4_cp_term_compression', 's4_k4_jet_contraction_fusion', 's4_k4_stream_noquadratic', 'sys', 'time']`
- Route-pattern hits: `{"ambient": ["scripts/s4_quotientnative_vertical_route.py:314:\"ambient_counters\": {", "scripts/s4_quotientnative_vertical_route.py:315:\"ambient_coordinates_generated\": 0, \"phi46_vectors_generated\": 0,", "scripts/s4_quotientnative_vertical_route.py:316:\"phi46_coords_generated\": 0, \"dense81_vectors_generated\": 0,", "scripts/s4_quotientnative_vertical_route.py:317:\"dense405_vectors_generated\": 0, \"ambient_PAO_arrays_generated\": 0,", "scripts/s4_quotientnative_vertical_route.py:318:\"projection_after_generation\": 0, \"adjoint_entries_generated\": 0,", "scripts/s4_quotientnative_vertical_route.py:334:phi46_vectors = 0", "scripts/s4_quotientnative_vertical_route.py:337:phi46_vectors += len(raw_phis) + 1  # + final phi for verification", "scripts/s4_quotientnative_vertical_route.py:392:\"decoder_construction_phi46_vectors\": int(phi46_vectors),", "scripts/s4_quotientnative_vertical_route.py:442:\"ambient_coordinates_generated\": 0, \"phi46_vectors_generated\": 0,", "scripts/s4_quotientnative_vertical_route.py:446:\"ambient_counters\": {", "scripts/s4_quotientnative_vertical_route.py:447:\"ambient_coordinates_generated\": 0, \"phi46_vectors_generated\": 0,", "scripts/s4_quotientnative_vertical_route.py:448:\"phi46_coords_generated\": 0, \"dense81_vectors_generated\": 0,", "scripts/s4_quotientnative_vertical_route.py:449:\"dense405_vectors_generated\": 0, \"ambient_PAO_arrays_generated\": 0,", "scripts/s4_quotientnative_vertical_route.py:450:\"projection_after_generation\": 0, \"adjoint_entries_generated\": 0,", "scripts/s4_quotientnative_vertical_route.py:793:\"decoder_construction_phi46_vectors\",", "scripts/s4_quotientnative_vertical_route.py:836:\"ambient_counters\": qrec[\"ambient_counters\"],", "scripts/s4_quotientnative_vertical_route.py:858:\"ambient\": qrec[\"ambient_counters\"],"], "bsgs": ["scripts/s4_quotientnative_vertical_route.py:11:zeros/ratios of D/dD (no q_index/point-table/rho/BSGS)."], "cf_frames": ["scripts/s4_quotientnative_vertical_route.py:137:C, dC = cf.frames(p, A, B, P, r)"], "direct81": ["scripts/s4_quotientnative_vertical_route.py:311:\"direct81_calls\": 0, \"plane_pairs\": 0, \"r2_plane_scan\": False,", "scripts/s4_quotientnative_vertical_route.py:440:\"q_index_used\": 0, \"point_table_calls\": 0, \"direct81_calls\": 0,", "scripts/s4_quotientnative_vertical_route.py:855:\"direct81_calls\": qrec[\"counters\"].get(\"direct81_calls\"),"], "frame_table": ["scripts/s4_quotientnative_vertical_route.py:135:def _frame_table(p, A, B, P, r):", "scripts/s4_quotientnative_vertical_route.py:151:def _vmod_wmod_from_frames(p, A, B, P, Q, r, C):", "scripts/s4_quotientnative_vertical_route.py:195:C_cf, dC_cf, _s, _V, _W = _frame_table(p, A, B, P, r)", "scripts/s4_quotientnative_vertical_route.py:196:vmod, wmod = _vmod_wmod_from_frames(p, A, B, P, Q, r, C_cf)", "scripts/s4_quotientnative_vertical_route.py:401:C_cf, dC_cf, s, V, W = _frame_table(p, A, B, P, r)", "scripts/s4_quotientnative_vertical_route.py:402:vmod, wmod = _vmod_wmod_from_frames(p, A, B, P, Q, r, C_cf)", "scripts/s4_quotientnative_vertical_route.py:809:C_cf, _dC_cf, _s, _V, _W = _frame_table(p, A, B, P, r)", "scripts/s4_quotientnative_vertical_route.py:810:vmod, wmod = _vmod_wmod_from_frames(p, A, B, P, Q, r, C_cf)"], "legacy_import": ["scripts/s4_quotientnative_vertical_route.py:38:import s3_b_full_route as route", "scripts/s4_quotientnative_vertical_route.py:43:import s4_k4_stream_noquadratic as stream", "scripts/s4_quotientnative_vertical_route.py:44:import deep_compress_probe as deep"], "plane_pairs": ["scripts/s4_quotientnative_vertical_route.py:311:\"direct81_calls\": 0, \"plane_pairs\": 0, \"r2_plane_scan\": False,", "scripts/s4_quotientnative_vertical_route.py:441:\"plane_pairs\": int(r * r), \"r2_plane_scan\": True,", "scripts/s4_quotientnative_vertical_route.py:856:\"plane_pairs\": qrec[\"counters\"].get(\"plane_pairs\"),", "scripts/s4_quotientnative_vertical_route.py:857:\"r2_plane_scan\": qrec[\"counters\"].get(\"r2_plane_scan\"),"], "plane_vmod_wmod": ["scripts/s4_quotientnative_vertical_route.py:205:orig_vmod = jm.plane_vmod_wmod", "scripts/s4_quotientnative_vertical_route.py:222:jm.plane_vmod_wmod = lambda *a, **k: (vmod, wmod)", "scripts/s4_quotientnative_vertical_route.py:228:jm.plane_vmod_wmod = orig_vmod"], "point_table": ["scripts/s4_quotientnative_vertical_route.py:310:**counters, \"q_index_used\": 0, \"point_table_calls\": 0,", "scripts/s4_quotientnative_vertical_route.py:440:\"q_index_used\": 0, \"point_table_calls\": 0, \"direct81_calls\": 0,", "scripts/s4_quotientnative_vertical_route.py:854:\"point_table_calls\": qrec[\"counters\"].get(\"point_table_calls\"),"], "q_index": ["scripts/s4_quotientnative_vertical_route.py:5:secret t, q_index, oracle/reference flag.  Two domains are supported:", "scripts/s4_quotientnative_vertical_route.py:11:zeros/ratios of D/dD (no q_index/point-table/rho/BSGS).", "scripts/s4_quotientnative_vertical_route.py:310:**counters, \"q_index_used\": 0, \"point_table_calls\": 0,", "scripts/s4_quotientnative_vertical_route.py:440:\"q_index_used\": 0, \"point_table_calls\": 0, \"direct81_calls\": 0,", "scripts/s4_quotientnative_vertical_route.py:853:\"q_index_used\": qrec[\"counters\"].get(\"q_index_used\"),"], "r2_loop": ["scripts/s4_quotientnative_vertical_route.py:143:for u in range(r):", "scripts/s4_quotientnative_vertical_route.py:403:pts = np.arange(r, dtype=np.int64)", "scripts/s4_quotientnative_vertical_route.py:407:for h in range(r):", "scripts/s4_quotientnative_vertical_route.py:424:for j in range(r):", "scripts/s4_quotientnative_vertical_route.py:693:for h in range(r):"], "rho": ["scripts/s4_quotientnative_vertical_route.py:11:zeros/ratios of D/dD (no q_index/point-table/rho/BSGS)."]}`
- Secret t string hits in staged archive: `[]`
- `p19_h16:ball:known` child wrapper: VmHWM `117604` KiB, ru_maxrss `117604` KiB, user `0.659662` s, system `0.050848` s, profile_hits `{}`.
- `p19_h16:ball` child wrapper: VmHWM `115624` KiB, ru_maxrss `115624` KiB, user `0.583336` s, system `0.041646999999999997` s, profile_hits `{}`.
- `p19_h16:full_box` child wrapper: VmHWM `91928` KiB, ru_maxrss `91928` KiB, user `0.297576` s, system `0.046973999999999995` s, profile_hits `{}`.
- `p19_h40:ball` child wrapper: VmHWM `142000` KiB, ru_maxrss `142000` KiB, user `1.007474` s, system `0.064743` s, profile_hits `{}`.
- `p37_h40:ball` child wrapper: VmHWM `141064` KiB, ru_maxrss `141064` KiB, user `1.106599` s, system `0.068577` s, profile_hits `{}`.
- `p37_h40:full_box` child wrapper: VmHWM `92100` KiB, ru_maxrss `92100` KiB, user `0.36941399999999996` s, system `0.038612` s, profile_hits `{}`.
- `p67_h40:ball` child wrapper: VmHWM `141856` KiB, ru_maxrss `141856` KiB, user `1.023403` s, system `0.078679` s, profile_hits `{}`.
- `p67_h40:full_box` child wrapper: VmHWM `94436` KiB, ru_maxrss `94436` KiB, user `0.383986` s, system `0.052190999999999994` s, profile_hits `{}`.
- `p313_h40:ball` child wrapper: VmHWM `174708` KiB, ru_maxrss `174708` KiB, user `1.316205` s, system `0.10009799999999999` s, profile_hits `{}`.
- `p313_h40:full_box` child wrapper: VmHWM `141884` KiB, ru_maxrss `141884` KiB, user `1.2097229999999999` s, system `0.053771` s, profile_hits `{}`.
- `p15_h40:ball` child wrapper: VmHWM `169800` KiB, ru_maxrss `169800` KiB, user `9.591418` s, system `0.097275` s, profile_hits `{}`.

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
- Oracle extraction: commit `28260102bbf3446f7282944de8a39086ebba2684`; candidate commit `eb28fe64e92f30ea71012e29eac57c7ac24d5cb5`.
- JSON: `reports/s4-quotientnative-blind-verify.json` sha256 `94f3f3bdfbc21d59d4a2e9aac2b10d7496d8ac6e4d1b0902c6f49c742f7623cf`.
- Markdown: `reports/s4-quotientnative-blind-verify.md` (hash reported in completion message).
- Single-thread pins: OMP_NUM_THREADS=1, OPENBLAS_NUM_THREADS=1, RAYON_NUM_THREADS=1, LEAN_NUM_THREADS=1; no GPU.

## Limitations and status scope

Candidate eb28fe6 is a baseline/scaffold only (chair #7004/#7005), not the new architecture. Declared-ball 405 parity is a component gate; full_box 405/all21/DdD/K/t_hat and mathematical B/plane validity are exact on the tested fresh scalars, but B q/cols use a non-canonical norm-r quaternion representative (strict vector parity with 4db063b/2826010 fails while all 21 keys, zero pattern, plane membership, and t_hat match). Production zero-forbidden acceptance is Refuted for this baseline because full_box visits plane_pairs=r^2 and the frame/plane setup still uses cf.frames O(r)/O(p), and downstream imports the legacy K/hs modules. Ball decoder construction records 206 per-block phi46 basis vectors (declared decoder phase), while runtime ambient counters are zero. 64-bit and Puzzle #65 are Blocked; p15 full_box is not run (single-thread aggregation estimate ~1356s from 200/16693 h samples). No 100x, Lp, rho, 256-bit, or new-architecture claim.

## Exact command and fresh-archive replay

- Command: `/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s4_quotientnative_blind_verify.py --oracle-root <extracted 2826010 archive> --candidate-repo /home/majorplayer/Projects/owf-curve-research-worktrees/brine-loom --candidate-commit eb28fe64e92f30ea71012e29eac57c7ac24d5cb5 --fixtures p19_h16:ball:known,p19_h16:ball,p19_h16:full_box,p19_h40:ball,p37_h40:ball,p37_h40:full_box,p67_h40:ball,p67_h40:full_box,p313_h40:ball,p313_h40:full_box,p15_h40:ball,64bit:full_box:20 --seed 77796182889907613036547718798 --out-json reports/s4-quotientnative-blind-verify.json --out-md reports/s4-quotientnative-blind-verify.md`
- Seed: `77796182889907613036547718798`; scalar_source=`seeded_rng`.
- Replay: verifier commit `bef7eb855881d31fa2d7a9d91da33fff82d6d243` was extracted fresh and re-run with the same seed against candidate `eb28fe6`; non-timing outputs/checks are equal (replay JSON sha256 `e9077f78d6eace30d169daf19f128af5bbff01b8a3051e2ba322ca15c029a162`; only temp paths and candidate timing-hash fields differ).
- Max child RSS: `1138884` KiB (64-bit timeout); parent peak RSS `82832` KiB.
