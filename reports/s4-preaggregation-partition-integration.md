# s4-preaggregation-partition-integration
**Status:** Supported, not verified (independent replay pending): block rank partitions feasible on p19/p37 and p67 factor2 K9, but pre-aggregation masked two-decoder reconstruction fails (cross-color paired columns lost); p67 factors1/3 have singleton obstruction; lifted masked K4 mismatch 6495/6561; no sub-r2/100x.
**Branch/base:** `work/brine-address-modulated-route` / `f9e866f`; Wren source `64d2fb5 (cherry-picked 6ef55c4+60364ae+e8eb929)`

## Block feasibility and pre-aggregation obstruction

| curve | factor | singleton ok | binary/K min | block feasible | pre-aggregation exact | masked mismatch |
|---|---:|---:|---:|---|---|---:|
| canonical_p19_r13 | 1 | 13/13 | 2 | True | False | 79 |
| canonical_p19_r13 | 2 | 13/13 | 2 | True | False | 99 |
| canonical_p19_r13 | 3 | 13/13 | 2 | True | False | 80 |
| larger_p37_r31 | 1 | 31/31 | 2 | True | False | 105 |
| larger_p37_r31 | 2 | 31/31 | 2 | True | False | 103 |
| larger_p37_r31 | 3 | 31/31 | 2 | True | False | 105 |
| larger_p67_r73 | 1 | 0/73 | obstr | False | None | None |
| larger_p67_r73 | 2 | 73/73 | 9 | True | False | 107 |
| larger_p67_r73 | 3 | 0/73 | obstr | False | None | None |

- p37 K2 block ranks 496/465, p67 factor2 K9; p67 factors1/3 have 0/73 singleton compatibility, so no partition of any color count.
- Wren `preaggregation_component_provider` contract valid on all 9 p19/p37/p67 factor rows: True; feasible-row decoded mismatches 79/99/80, 105/103/105 and 107; no exact single-output component provider is available from the masked pairing.
- Route seam `preaggregation_route_component_provider` rejected on p19 by strict direct81 parity: `direct81 reference parity failed: canonical_p19_r13` (expected obstruction); direct81 remains active.
- Constant coloring p37/p67 reproduces rank 729 -> 837 deficit 108; pre-aggregation masking loses cross-color paired columns and reconstruction fails even when block ranks are feasible.
- Lifted masked K4 identity p19 S=[0,1]: False, mismatch 6495/6561.

## Exact p15 conditional cost

- Two paired calls alone: 146,875,608 = 52.709% r^2; direct81 ratio 89.170x; Wren 100x threshold 108,676,212.51 -> meets False.
- With dense 405x1458 decoder: 147,466,098; two such decoders 148,056,588. No active sub-r2/100x claim because preaggregation theorem/mask fails.

## Baseline production parity

- Accepted direct81 p19..p15 baseline exact: True; zero legacy: True; p15 direct81 13,096,871,243 (47r^2+27,540).

## Checks

- `py_compile`: `{"exit_code": 0, "files": ["scripts/s4_preaggregation_binary_partition.py", "scripts/s4_preaggregation_partition.py", "scripts/s4_mixed_cut_route_integration.py"]}`
- `pytest_test_box_residue`: `{"command": "python -m pytest -q tests/test_box_residue.py", "failed": 0, "passed": 5}`
- `seam_synthetic_controls`: `{"all_exact": true}`
- `route_seam_attempt`: `{"accepted": false, "curve": "canonical_p19_r13", "error": "direct81 reference parity failed: canonical_p19_r13", "expected_obstruction": true, "provider": "preaggregation_route_component_provider", "reason": "strict direct81 reference parity rejects decoded two-color preaggregation sums (79/405 mismatches)", "wall_seconds": 4.030318999954034}`
- `wren_provider_audit`: `{"all_contract": true, "rows": 9, "rss_kib": 254456, "wall_seconds": 60.069466900022235}`
- `wren_preaggregation_replay`: `{"lifted_mismatch": 6495, "p19_binary_feasible": true, "p37_binary_feasible": true, "p67_singletons": true, "preaggregation_masked_exact": false, "rss_kib": 452280, "wall_seconds": 54.191}`
- `baseline_quick`: `{"all_exact": true, "rows": ["canonical_p19_r13", "larger_p37_r31"], "wall_seconds": 4.4180449999985285}`
- `formal_results`: `{"lines": 6, "sha256": "0eb51e23e50c25f1a9d8641404046b1a5d8fea81b66a65f31c64e49bb3d6eecc"}`

## Limits

- Block rank feasibility is necessary but not sufficient: p19/p37 K2 and p67 factor2 K9 satisfy color ranks, yet pre-aggregation masking is quadratic (both endpoints must be same color), so cross-color paired columns are lost and reconstruction mismatches remain.
- p67 factors1 and 3 have 73/73 incompatible singletons, ruling out every partition any K; factor2 needs K>=9 and has dense decoder 2,158,245, sparse nnz535,718 >> r^2=5,329.
- Lifted 100538c K4 masked identity fails on p19 mask S=[0,1]: 6495/6561 entries differ; masked factor tables are not valid curve points.
- p15 conditional two-paired-only lower bound 146,875,608 =52.71% r^2, 89.17x below direct81 but > Wren 100x threshold108,676,212.51; dense 405x1458 total147,466,098; theorem/mask exactness fails so arithmetic only.
- Active direct81 baseline p19..p15 exact K/B/plane/t_hat/negatives, zero legacy; no sub-r2/100x/Lp/256 claim.

Peak RSS `452,280 KiB`; recorded script wall `122.709 s`.
