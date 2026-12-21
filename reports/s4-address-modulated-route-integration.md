# s4-address-modulated-route-integration
**Status:** Supported, not verified (independent replay pending): affine-line address-modulated paired-readout theorem REFUTED on actual p37/p67 by P_i kernel obstruction; p19 slice-level affine line only; p15 conditional two-pair cost 152,206,711 < r^2 but theorem false and no 100x.
**Branch/base:** `work/brine-cyclic-translation` / `a5f2e56`; Wren source `c8ee02f (cherry-picked 27f3ae6)`

## Slice theorem and p19/p37/p67 obstruction

| curve | p/r | n=r^2 | kernel obstruction | P_i rank(s) | [P_i;T_i] rank(s) |
|---|---:|---:|---|---|---|
| canonical_p19_r13 | 19/13 | 169 | False | [169] | [169] |
| larger_p37_r31 | 37/31 | 961 | True | [729] | [837] |
| larger_p67_r73 | 67/73 | 5329 | True | [729] | [837] |

- p19 slice affine line d=[1,2,3]: full slice parity [True, True, True]; slice two-pair 405 parity True.
- p19 true lifted paired vector differs from sum_i x_iP_i: True; true-kernel two-pair mismatches 44/405.

## Conditional p15 two-pair cost

- `2 C_P + r + 810 m` with C_P=73,437,804, r=16,693, m=6,561: **152,206,711** multiplications = 54.6217% of r²; direct81/two-pair ratio 86.047x.
- Wren direct405 100x threshold 108,676,212.51: two-pair cost is above threshold; direct81/100 threshold 130,968,712.43.
- Theorem is refuted on p37/p67; conditional cost is arithmetic only, not an active sub-r²/100x route.

## Baseline production parity

- Accepted direct81 baseline p19..p15 exact route: all_exact=True, zero legacy=True; p15 direct81=13,096,871,243 (47r²+27,540).

## Checks

- `py_compile`: `{"exit_code": 0, "files": ["scripts/s4_address_modulated_paired_readout.py", "scripts/s4_address_modulated_readout.py", "scripts/s4_mixed_cut_route_integration.py"]}`
- `pytest_test_box_residue`: `{"command": "python -m pytest -q tests/test_box_residue.py", "failed": 0, "passed": 5, "wall_seconds": 5.02}`
- `address_module_controls`: `{"all_exact": true}`
- `wren_replay`: `{"kernel_obstruction_p37_p67": true, "p19_slice_405_exact": true, "rows": 3}`
- `baseline_quick`: `{"all_exact": true, "rows": ["canonical_p19_r13", "larger_p37_r31"], "wall_seconds": 4.4180449999985285}`
- `formal_results`: `{"lines": 6, "sha256": "0eb51e23e50c25f1a9d8641404046b1a5d8fea81b66a65f31c64e49bb3d6eecc"}`

## Limits

- Affine-line theorem is REFUTED on actual p37/r31 and p67/r73: rank(P_i)=729 and rank([P_i;T_i])=837 for all i, with explicit v P_i v=0/T_i v!=0.
- p19 has no kernel obstruction and slice-level two-pair parity True for x=(1,2,3), but true lifted paired kernel is quadratic in first factor; true-kernel formula has 44/405 mismatches.
- p15 conditional arithmetic 2C_P+r+810m=152,206,711 (C_P=73,437,804, m=6561) is 54.6217% r^2 and 86.05x below direct81, but fails 100x threshold 108,676,212.51; not an active route claim.
- Active production baseline remains direct81 47r^2+27540, exact p19..p15 K/B/plane/t_hat/negatives and zero legacy; no component-only denominator.
- No sub-r^2, 100x, Lp[1/2,O(1)], or 256-bit claim.

Peak RSS `448,316 KiB`; recorded script wall `20.176 s`.
