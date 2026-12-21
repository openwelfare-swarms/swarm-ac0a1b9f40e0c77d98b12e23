# s4-subr2-100x-gate

**Baseline revision:** `4db063b8dc1576adcc02ea3759137819d7f728f1`
**Candidate revision:** `afe2439346f64e078590f8b2d032060fcc832104`
**Referee:** `@sable-proof`

## Frozen thresholds

- Full-route 100x: `100.0`x same-runner full-route wall, identical public inputs, all stages, no component-only denominator.
- Sub-r²: `total_fp_equivalent_muls < r²` with every provider, index, K/setup, extraction, precompute, origin/rank and recovery term charged; strict Fp2 charge 4 Fp muls, optimistic Karatsuba charge 3 reported separately.

## Full-route 100x results

| fixture | baseline kind | baseline wall (s) | candidate wall (s) | ratio | 100x | threshold (s) | shortfall |
|---|---|---:|---:|---:|---|---:|---:|
| canonical_p19_r13 | solve_public | 0.45016770000802353 | 0.02724370005307719 | 16.52373573086585 | False | 0.004501677000080235 | 6.051900225758449 |
| p37_r31 | solve_public | 1.6659515000064857 | 0.03606270003365353 | 46.19597252706615 | False | 0.016659515000064858 | 2.1646908708634753 |
| p67_r73 | solve_public | 6.241656600032002 | 0.052557700022589415 | 118.7581762015713 | True | 0.062416566000320015 | 0.8420472863297213 |
| p15_p16477_r16693 | memfix_4db_route | 522.261338500015 | 189.17200680001406 | 2.7607749546799023 | False | 5.22261338500015 | 36.2217137005267 |

### p15 baseline memory fix

- Original `solve_public` p15 attempt: `{'rc': -9, 'status': 'failed', 'stderr_tail': '', 'wall_seconds': 40.59623750002356}` (preserved failure; no ratio).
- Memory-fixed 4db063b p15 baseline (`baseline_memfix`): `{'keys': {'B_zero_ok': True, 'K_bad_pairs': 0, 'To_symmetric': True, 'derivative_bad_pairs': 0, 'derivative_pairs_checked': 69672409, 'eq_ok': True, 'etale_geometric_points': 9, 'etale_psi3_squarefree': True, 'etale_rational_points': 1, 'etale_x_roots_Fp2': 4, 'frame_y': 9007, 'multi': 33, 'norm_ok': True, 'ok': True, 'rank_To': 16, 'ratio_cols': 4, 'ratio_groups': 4, 'shift_ok': [True, True, True], 'simple': 32, 't_hat': 7, 'zeros': 65}, 'peak_rss_kib': 1071900, 'status': 'ok', 'wall_median_seconds': 522.261338500015}`.
- 21-key equality of memfix vs original `solve_public` on p19/p37/p67: `{'canonical_p19_r13': True, 'p37_r31': True, 'p67_r73': True}`.

## Exact parity and negative controls

- Candidate exact checks (keys/D_dD_K/[t_hat]P=Q/no_q_index/ok/eq_ok): `{'canonical_p19_r13': {'D_dD_K_match_memfix_baseline': True, 'key_diffs': {}, 'keys_match_baseline': True, 'no_q_index': True, 'observable_keys_match_except_k_pair_count': True, 'route_eq_ok': True, 'route_ok': True, 't_hat': 7, 't_hat_P_eq_Q': True}, 'p15_p16477_r16693': {'D_dD_K_match_memfix_baseline': True, 'key_diffs': {'derivative_pairs_checked': [69672409, 50073]}, 'keys_match_baseline': False, 'no_q_index': True, 'observable_keys_match_except_k_pair_count': True, 'route_eq_ok': True, 'route_ok': True, 't_hat': 7, 't_hat_P_eq_Q': True}, 'p37_r31': {'D_dD_K_match_memfix_baseline': True, 'key_diffs': {}, 'keys_match_baseline': True, 'no_q_index': True, 'observable_keys_match_except_k_pair_count': True, 'route_eq_ok': True, 'route_ok': True, 't_hat': 12, 't_hat_P_eq_Q': True}, 'p67_r73': {'D_dD_K_match_memfix_baseline': True, 'key_diffs': {}, 'keys_match_baseline': True, 'no_q_index': True, 'observable_keys_match_except_k_pair_count': True, 'route_eq_ok': True, 'route_ok': True, 't_hat': 3, 't_hat_P_eq_Q': True}}`.
- For p15, all observable keys and D/dD/K hashes match the memory-fixed baseline; the only key difference is `derivative_pairs_checked` (`69,672,409` full baseline checks vs `50,073` certified O(r) candidate boundary checks), not an observable or D/dD/K mismatch.
- Negative controls fail as required: `True` (details in JSON).

## Sub-r² operation ledger (p15)

- Candidate report: `afe2439:reports/s4-frontier-compose-all.json`.
- Provider terms: `{'delta_naive_fp2_muls': 5140980000, 'direct81_fp_mul_index_mod_r': 2229249992, 'direct81_fp_mul_total': 10867621251, 'paired_lifted_fp_muls': 73437804}`.
- Mandatory downstream/setup terms: `{'B_extraction_400r': '6677200', 'K_boundary_checks_600r': '10015800', 'K_rowgen_rref_and_row_cert': '36000000', 'dechirped_interface_O_r': '16693000', 'delta_table_prep': '52728000', 'direct81_action_nullspace_setup': '20000000', 'eval_table_precompute_156r': '2604108', 'origin_To_rank_729r': '12169197', 'production_ball_checks': '49500', 'recovery_verification': '1000'}` (sum `156937805`).
- Total Fp-equivalent muls (charge 3 / 4): `28750186852` / `33891166852` vs `r²=278656249`; over-r² `103.174x` / `121.624x`.
- Sub-r² verdict: charge-3 `False`, charge-4 `False`, provider-only `False` -> **Blocked**.
- Auxiliary `2ebe194` Delta-optimized circuit (p15 all-405 schoolbook): `291471521305` (`1045.990x r²`); one-delta `3114332000`; still > r².
- Mixed-cut output at gate time: `48b6c2f (work/38) mixed-cut sub-r^2 target charged and Blocked; 2826010 (work/39) integration confirms production 47r^2+27540 and legacy-zero; full-route 100x measured on afe2439 direct-batch+downstream`; the gate accepts `--candidate-rev`/`--candidate-report` when the mixed-cut commit lands.
- Mixed-cut `48b6c2f` candidate-reported p15 target `27q+405h+L = 292656604 (1.050x r²)`; with charged downstream/setup `360123909 (1.292x r²)`; provider-only `False`, total `False`.
- Brine integration `2826010` confirms production direct81 total `13096871243` (`47.000 r²`), all exact `True`, legacy zero `True`, mixed-cut target reached `False`.

## Verdicts

- Sub-r²: **Blocked** (exact shortfall above; no component-only or uncharged-stage claim).
- Full-route 100x: **Verified on p67_r73; Blocked on canonical/p37/p15**; p67 pass is the accepted measured point, while canonical/p37/p15 remain short; no 256-bit/Lp claim.
- Advisor qualifications incorporated: providers are alternatives (not summed unless executed); Fp2 terms charged at actual 3/4 Fp muls; this ledger is multiplication-only (additions/inversions/constants would only increase the Blocked shortfall); signal 9 establishes termination, not independently its cause; p15 memfix equivalence is verified on p19/p37/p67, while the original p15 run and direct p15 speedup remain unmeasured; one of four rungs passes 100x, so no all-instances claim.

## Advisor preflight

- Transcript: `reports/s4-subr2-100x-gate-advisor.txt`; official Astra clean finite-ring scratch. Exact integrated advice: sum each executed provider/index/transform/table/check/RREF/extraction/accumulation/verification term once; check `total <= r^2 - 1`; report provider excess, total excess and minimum integer reduction; rewritten baseline requires exact overlap agreement and complete resource accounting; one pass among N is one pass and N-1 failures.

## Receipt

- Command: `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python tooling/s4_subr2_100x_gate.py`; deterministic fixtures, seed=null.
- Tool versions: `{'numpy': '2.5.5', 'python': '3.14.10', 'python_flint': '0.9.0'}`; env `{'LEAN_NUM_THREADS': '1', 'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1', 'PYTHONHASHSEED': '0', 'RAYON_NUM_THREADS': '1'}`.
- Gate wall `788.524` s; parent peak RSS `422192` KiB.
- Source hashes: `{"baseline": {"prototypes/geom_e2e_full.py": "336442b2792b742294f675ed22774fcfb78672e1a84458e8c35a2d4d6e9b68ae", "scripts/s3_b_full_route.py": "61c7ce2f7aafa330f025b32588dbf0a8f77a5b6c303d579fa38175ee22914ee9", "scripts/s3_scalable_b.py": "e7b859b3f1e1fc3a935ef0689a6fa251b2a6d625c0a881d297783652749912ad", "scripts/s4_downstream_route.py": "28e7a7cc24ec1945569b5b1c640641e6cf07769a85d7635efd2cad3582a07b99"}, "candidate": {"prototypes/geom_e2e_full.py": "336442b2792b742294f675ed22774fcfb78672e1a84458e8c35a2d4d6e9b68ae", "scripts/s3_b_full_route.py": "1349e745aa6c4d9de09195280953a5c9e1324c7ceadf15ccc3cd9635407ae498", "scripts/s3_scalable_b.py": "e7b859b3f1e1fc3a935ef0689a6fa251b2a6d625c0a881d297783652749912ad", "scripts/s4_downstream_route.py": "28e7a7cc24ec1945569b5b1c640641e6cf07769a85d7635efd2cad3582a07b99"}}`.
