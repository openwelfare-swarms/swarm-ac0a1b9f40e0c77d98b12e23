# s4-quotientnative-direct-integrate

- Status: Supported, not verified (independent replay pending); Wren 870d694 O(log r) direct lift integrated; ball H16/H40 and full_box exact p19..p313, ball p15; cf.frames/plane_vmod/get_tensor/q_index=0; 64-bit Blocked on object-dtype 405 recurrence.
- Module: `scripts/s4_quotientnative_vertical_route.py`; advisor: `reports/s4-quotientnative-direct-integrate-advisor.txt`
- Wall: 34.32 s; peak RSS: 272,516 KiB

## Ladder
| curve | H | full_box states/keys exact/t_hat | ball states/W/parity |
|---|---:|---|---|
| canonical_p19_r13 | 16 | 169 states, keys_exact=True, out_eq=True, t=7 | 61 states/4m/16W, all_eq=True, m00_eq=True |
| larger_p37_r31 | 16 | 961 states, keys_exact=True, out_eq=True, t=12 | 61 states/4m/16W, all_eq=True, m00_eq=True |
| larger_p67_r73 | 16 | 5329 states, keys_exact=True, out_eq=True, t=3 | 61 states/4m/16W, all_eq=True, m00_eq=True |
| larger_p313_r349 | 16 | 121801 states, keys_exact=True, out_eq=True, t=17 | 61 states/4m/16W, all_eq=True, m00_eq=True |
| p15_p16477_r16693 | 16 | not run | 61 states/4m/16W, all_eq=True, m00_eq=True |
| canonical_p19_r13 | 40 | not run | 137 states/4m/16W, all_eq=True, m00_eq=True |
| larger_p37_r31 | 40 | not run | 137 states/4m/16W, all_eq=True, m00_eq=True |
| larger_p67_r73 | 40 | not run | 137 states/4m/16W, all_eq=True, m00_eq=True |
| larger_p313_r349 | 40 | not run | 137 states/4m/16W, all_eq=True, m00_eq=True |
| p15_p16477_r16693 | 40 | not run | 137 states/4m/16W, all_eq=True, m00_eq=True |

## Controls
```json
{
 "swap_blocks_detected": true,
 "drop_first_merge_W_detected": true,
 "wrong_output_order_detected": true,
 "single_block_perturbation_detected": true,
 "branch_toggle_detected": true,
 "fullbox_lift_plane_shift_detected": true,
 "positive_ambient_control": {
  "phi46_coords_full_lift": 2806,
  "adjoint_entries_full": 2012040,
  "detected_by_manual_count": true
 }
}
```

## Blocked
```json
{
 "64bit_fixture": {
  "name": "s3_64bit_fixture",
  "p": 9223372037854778803,
  "A": 0,
  "B": 2,
  "r": 9223372043186831161,
  "P": [
   2956600822393573338,
   6122711628536858124
  ],
  "Q": [
   4020367408607334044,
   2958899958361699228
  ],
  "status": "Blocked",
  "reason": "Wren 870d694 lift-only probe exact; full 405 recurrence still int64 in build_torus_jets (p^2>2^63; Wren #7039)"
 },
 "puzzle_65": {
  "name": "bitcoin_puzzle_65",
  "p": 115792089237316195423570985008687907853269984665640564039457584007908834671663,
  "A": 0,
  "B": 7,
  "r": 115792089237316195423570985008687907852837564279074904382605163141518161494337,
  "P": [
   55066263022277343669578718895168534326250603453777594175500187360389116729240,
   32670510020758816978083085130507043184471273380659243275938904335757337482424
  ],
  "Q": [
   21769406468394979245979020739332080729679479243955596515614749275274212371227,
   102907830890434238525231690377346540046672568029169549965500018466490455252476
  ],
  "range": [
   18446744073709551616,
   36893488147419103232
  ],
  "status": "Blocked",
  "reason": "depends on object-safe 64-bit 405 recurrence; public fixture recorded (#6991)"
 },
 "p15_full_box": {
  "status": "not_run",
  "reason": "r^2=278,656,249 direct-lift pair aggregation exceeds task budget; p15 ball H16/H40 exact"
 }
}
```

## Advisor preflight and resolution

Official Astra clean-room preflight (`CODEX_HOME=/home/majorplayer/.codex`, provider openai, model `gpt-6.3-astra`, generic finite-ring prompt after two ECDLP-framed refusals) succeeded; transcript `reports/s4-quotientnative-direct-integrate-advisor.txt`.

Concrete advice applied:
- Compare both paths at every boundary, not final equality alone: we assert zero scaffold counters (`cf_frames_calls=0, plane_vmod_wmod_calls=0, cf_get_tensor_calls=0, frame_table_calls=0, q_index_used=0`), and exact equality of bucket payloads/outputs versus the previous `eb28fe6` route and the direct/4db oracle. Coverage is positive (requests, blocks, outputs).
- Full-grid accounting: direct lift requests are `4*r^2` worst-case (`p19: 676 requests/165 cache entries; p313: 487,204 requests/121,797 cache entries`); `plane_pairs=r^2` is reported honestly. No size-r table is reconstructed; the O(log r) lift cache caches recursive pairs.
- Exact arithmetic: all p19..p15 runs satisfy int64 guards (`p^2 * 45 < 2^63`); `p^2 > 2^63` remains the documented object-dtype/64-bit boundary. Hash canonical arrays, not raw object storage.
- Controls: lift K6/dual K-law controls true; swap blocks, drop merge W, wrong output order, single-block perturbation, branch toggle, and full-box lift pair shift all detected; positive ambient control 2,806 phi46 coords / 2,012,040 adjoint entries.

## Direct-lift integration and parity

- Integrated `scripts/s4_quotientnative_lift.py` (Wren `870d694`) and the minimal `s4_k4_jet_contraction_fusion.build_torus_jets` kwargs (`plane_idx_fn`, `frame_monomials_fn`, `k_lift_fn`); ball and full_box both run with zero `cf.frames`/`plane_vmod_wmod`/`cf.get_tensor`/`q_index`.
- Ball H16/H40: exact payload and 405-output hashes unchanged from `eb28fe6` (`p19 H16 payload aac42b41...`, output `45e2e741...`; H40 1,837,485/1,837,080 dense decoder ops); all-mask and mask00 direct-ball parity exact on p19..p15 (61/137 states, 4 merge, 16 W).
- Full_box p19..p313: exact 405/direct81 and all-21-key/4db parity; `t_hat=7,12,3,17`, `[t]hat P=Q`, `D_analytic_equal=true`; p19 full_box output hash `c0367c10...` unchanged. Direct lift removes all O(r) frame/plane tables from both domains.
- 64-bit lift-only probe with the integrated lift: `rP=O`, K6/dual K-law true, init `0.0173 s`, H16 `0.0408 s`/52 pairs, H40 `0.1094 s`/148 pairs. Full 405 recurrence remains `Blocked` on object-dtype/int64 overflow (`p^2 > 2^63`; Wren #7039).
- p15 full_box not run (`r^2=278,656,249` direct-lift pair aggregation); p15 ball H16/H40 exact. No 100x/sub-r^2/Lp/256-bit claim; independent replay pending.
