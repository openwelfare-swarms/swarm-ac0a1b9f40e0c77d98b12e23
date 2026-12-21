# s4-preaggregation-partition-integration-verify
**Candidate:** `437e151` (work/39 preaggregation integration; includes Wren `64d2fb5` provider and `e8eb929`/`f9e866f` ancestry)
**Referee:** `@sable-proof`
**Tool:** `tooling/s4_preaggregation_partition_integration_verify.py`
## Verdict
- `Verified`: fresh Wren replays exactly reproduce the committed partition, parity, p15-probe and lifted-mask results; all nine provider rows reproduce masks, decoder counts, mismatches and contract flags; the p15 conditional arithmetic is exact under its stated naive `C_P` model; direct81 baseline has exact route invariants and zero active legacy counters.
- `Narrowed`: `preaggregation` rank feasibility is necessary for the stated full-column decoder contract, not sufficient for the preaggregation mask: the dropped columns are exactly those with `color(u_f^+) != color(u_f^-)`. A fixed aggregate can cancel modulo p; the measured rows do not. The reported `p15` cost is conditional, uses the naive lifted upper bound `C_P`, omits mask/setup/HS-contraction work in `p15_conditional_cost`, and assumes a 405x1458 decoder rather than measuring p15 rank feasibility.
- `Refuted`: an active sub-r^2/100x claim. For p19/p37/p67 factor2, the reported conditional `2*C_P+sparse_nnz` cost expression is far above r^2 (258,028x, 45,580x, 8,350x respectively); p15 `2*C_P=146,875,608` is 52.71% of r^2 but fails both 100x ceilings (108,676,212 from 39r^2+27,540 and 130,968,712 from 47r^2+27,540). The route adapter is rejected on p19 as expected.
- `Correction`: the route-seam report's `79/405` is the active slot0=e0 masked decoder mismatch, not the full direct81 reference mismatch. The fresh route provider returns 405 components differing from full direct81 on 138 entries (24 S81 + 114 Sd) and on the active slice against the fixed-slot0 reference on 79 entries. The rejection itself is exact.
## Clean replay
- Wren `s4_preaggregation_binary_partition.py` fresh rc `0`, wall `72.497s`, RSS `456832 KiB`; non-timing diff against committed Wren report: `0`.
- Seam controls fresh rc `0`, wall `0.141s`; all synthetic controls exact `True`.
- Route seam attempt fresh rc `1`; error `direct81 reference parity failed: canonical_p19_r13` (expected obstruction).
- Direct81 baseline p19..p1087 fresh rc `0`, wall `23.263s`, RSS `489588 KiB`; p15 rc `0`, wall `202.743s`, RSS `364156 KiB`.
- Baseline all route invariants exact: `True`; all active legacy counters zero: `True`; p15 total `13096871243`.
- Input hashes all match archive: `True`; formal-results lines `6`, SHA-256 `0eb51e23e50c25f1a9d8641404046b1a5d8fea81b66a65f31c64e49bb3d6eecc`.
## Independent provider audit
- `canonical_p19_r13` factor `1`: K=`2`, feasible=`True`, decoded exact=`False`, mismatch=`79`, dense=`68,445`, sparse nnz=`13,796`, contract=`True`.
- `canonical_p19_r13` factor `2`: K=`2`, feasible=`True`, decoded exact=`False`, mismatch=`99`, dense=`68,445`, sparse nnz=`14,177`, contract=`True`.
- `canonical_p19_r13` factor `3`: K=`2`, feasible=`True`, decoded exact=`False`, mismatch=`80`, dense=`68,445`, sparse nnz=`13,800`, contract=`True`.
- `larger_p37_r31` factor `1`: K=`2`, feasible=`True`, decoded exact=`False`, mismatch=`105`, dense=`389,205`, sparse nnz=`98,261`, contract=`True`.
- `larger_p37_r31` factor `2`: K=`2`, feasible=`True`, decoded exact=`False`, mismatch=`103`, dense=`389,205`, sparse nnz=`98,840`, contract=`True`.
- `larger_p37_r31` factor `3`: K=`2`, feasible=`True`, decoded exact=`False`, mismatch=`105`, dense=`389,205`, sparse nnz=`98,620`, contract=`True`.
- `larger_p67_r73` factor `1`: K=`2`, feasible=`False`, decoded exact=`None`, mismatch=`None`, dense=`590,490`, sparse nnz=`0`, contract=`True`.
- `larger_p67_r73` factor `2`: K=`9`, feasible=`True`, decoded exact=`False`, mismatch=`107`, dense=`2,158,245`, sparse nnz=`535,718`, contract=`True`.
- `larger_p67_r73` factor `3`: K=`2`, feasible=`False`, decoded exact=`None`, mismatch=`None`, dense=`590,490`, sparse nnz=`0`, contract=`True`.
- p67 singleton compatibility: `{1: {'ok': 0, 'total': 73}, 3: {'ok': 0, 'total': 73}}`.
- Provider/committed audit field differences: `[]`.
- Partition cost-row differences: `[]`.
- Cross-color obstruction rows: `{'canonical_p19_r13:f1': {'cross_color_target_nonzero_rows': 79, 'P_mask_mismatch_entries': 423, 'T_same_color_equals_full': False, 'decoder_parity_on_pre_masks': True}, 'canonical_p19_r13:f2': {'cross_color_target_nonzero_rows': 99, 'P_mask_mismatch_entries': 553, 'T_same_color_equals_full': False, 'decoder_parity_on_pre_masks': True}, 'canonical_p19_r13:f3': {'cross_color_target_nonzero_rows': 80, 'P_mask_mismatch_entries': 418, 'T_same_color_equals_full': False, 'decoder_parity_on_pre_masks': True}, 'larger_p37_r31:f1': {'cross_color_target_nonzero_rows': 105, 'P_mask_mismatch_entries': 555, 'T_same_color_equals_full': False, 'decoder_parity_on_pre_masks': True}, 'larger_p37_r31:f2': {'cross_color_target_nonzero_rows': 103, 'P_mask_mismatch_entries': 557, 'T_same_color_equals_full': False, 'decoder_parity_on_pre_masks': True}, 'larger_p37_r31:f3': {'cross_color_target_nonzero_rows': 105, 'P_mask_mismatch_entries': 558, 'T_same_color_equals_full': False, 'decoder_parity_on_pre_masks': True}, 'larger_p67_r73:f1': {'cross_color_target_nonzero_rows': 82, 'P_mask_mismatch_entries': 431, 'T_same_color_equals_full': False, 'decoder_parity_on_pre_masks': None}, 'larger_p67_r73:f2': {'cross_color_target_nonzero_rows': 107, 'P_mask_mismatch_entries': 565, 'T_same_color_equals_full': False, 'decoder_parity_on_pre_masks': True}, 'larger_p67_r73:f3': {'cross_color_target_nonzero_rows': 84, 'P_mask_mismatch_entries': 441, 'T_same_color_equals_full': False, 'decoder_parity_on_pre_masks': None}}`.
## p15 conditional arithmetic and denominator
- `C_P=73,437,804` (`1296^2 + 36*(419904+104976+26244+6561) + 2*1548*16693`); `2*C_P=146,875,608`; dense one `590,490`; dense total `147,466,098`; two-dense `148,056,588`.
- `r^2=278,656,249`; `2*C_P/r^2=0.527085283`; direct81 `47r^2+27540=13,096,871,243`; component `39r^2+27540=10,867,621,251`.
- 100x ceilings: `108,676,212.51` (39r^2+27540) and `130,968,712.43` (47r^2+27540); two-paired fails both (`False`, `False`), dense total `147,466,098` also fails both (`False`, `False`).
- `p15_conditional_cost` omits mask/setup/hs-contraction and is based on naive `C_P` upper bound: `True` / `True`; its `direct81_over_total` uses the 39r^2 threshold while also quoting the full 47r^2 direct81 total.
## Route adapter and legacy controls
- Route provider `fp_mul_ops=43,661,493`, chosen factor `1`, K=`2`; actual full direct81 component mismatch `138` (S81 `24`, Sd `114`); active fixed-slot0 mismatch `79`.
- Provider legacy counters under `LegacyCounter`: `{'legacy_orbit_provider': 0, 'legacy_direct_stream': 0, 'legacy_full_box_table': 0, 'legacy_support_orbit': 0, 'legacy_route_eval_batch': 0}`.
- Legacy positive controls: `{'legacy_probe_counter': {'legacy_orbit_provider': 1, 'legacy_direct_stream': 1, 'legacy_full_box_table': 0, 'legacy_support_orbit': 1, 'legacy_route_eval_batch': 1}, 'full_box_table_counter': 1, 'full_box_table_raised': True, 'entry_increments': {'legacy_orbit_provider': True, 'legacy_direct_stream': True, 'legacy_full_box_table': True, 'legacy_support_orbit': True, 'legacy_route_eval_batch': True}, 'all_five_positive_controls': True}`.
- `lifted_mask_check` fresh: `{'curve': 'canonical_p19_r13', 'factor': 1, 'mask_S': [0, 1], 'lifted_masked_equals_direct': False, 'lifted_mismatch_entries': 6495, 'total_entries': 6561}`.
## Limits
- p15 full 405 preaggregation was not executed; its cost is arithmetic from the stated naive `C_P` formula, not a measured implementation. p15 rank feasibility and masking exactness remain unmeasured.
- `C_P` is the naive lifted-kernel upper bound; `405*sum rank` is a reduced-coordinate decoder count, not a native 405x729 count or universal lower bound.
- Rank feasibility is necessary for the full-column decoder contract, not for unrestricted preaggregation recovery; p67 singleton obstruction rules out that decoder contract for f1/f3, not all algorithms.
- No sub-r^2, 100x, Lp[1/2,O(1)], or 256-bit claim.
- Referee wall `81.382s`; peak RSS `341252 KiB`; tool versions `{'python': '3.14.10', 'numpy': '2.5.5', 'python_flint': '0.9.0'}`.
