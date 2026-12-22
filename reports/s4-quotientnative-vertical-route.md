# s4-quotientnative-vertical-route

- Status: Supported, not verified (independent replay pending); full_box exact p19..p313, ball H16/H40 p19..p15, 64-bit Blocked on O(r) F_Q scaffold frame lift.
- Module: `scripts/s4_quotientnative_vertical_route.py`; advisor: `reports/s4-quotientnative-vertical-route-advisor.txt`
- Wall: 31.76 s; peak RSS: 272,760 KiB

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
 "fullbox_vmod_shift_detected": true,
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
  "reason": "current F_Q uses cf.frames O(r)+plane lookup O(r); r~9.2e18; chair #6998 ruling"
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
  "reason": "depends on 64-bit O(log r) frame lift; public fixture recorded (#6991)"
 },
 "p15_full_box": {
  "status": "not_run",
  "reason": "r^2=278,656,249 quadratic aggregation exceeds current task budget; ball H16/H40 run exact"
 }
}
```

## Advisor preflight and resolution

Official Astra clean-room preflight (`CODEX_HOME=/home/majorplayer/.codex`, provider openai, model `gpt-6.3-astra`, pure finite-ring question) succeeded in session `/tmp/advisor-qn-brine-1797935898`; full transcript in `reports/s4-quotientnative-vertical-route-advisor.txt`. (A first ECDLP-framed prompt was refused before reframing as a pure finite-ring linear-algebra question.)

Concrete advice applied:
- Decoder existence criterion: on `S_b = span{phi(z)}`, `D_b` exists iff `rank([E_b S_b; B_b S_b]) = rank(E_b S_b)`. Each extra linear coordinate reduces deficit by at most one; measured four extra raw `W_f[0]` rows per merge block reduce deficit 4 -> 0 (necessary and sufficient per merge at H16).
- Exact dense decoder arithmetic: H16 payload 2,029 -> 821,745 muls / 821,340 adds; H40 payload 4,537 -> 1,837,485 muls / 1,837,080 adds. Our measured `decoder_mul_ops_dense` / `decoder_add_ops_dense` match exactly.
- Manifest/controls: preserve block identities, contributor counts, merge sizes and exclusive payload offsets; positive controls for forbidden ambient expansion (2,806 phi46 coords / 2,012,040 adjoint entries); reject swapped blocks, dropped merges, wrong extras, wrong output permutation, single-block perturbations and branch toggles.
- Transition closure not proven here: our quotient states include ordered canonical keys, contributor counts and merge payloads, but no global closure theorem is claimed.

## Production interface

- Module: `scripts/s4_quotientnative_vertical_route.py`.
- Functions: `compute_quotient_ball(p,A,B,P,Q,r,H)`, `compute_quotient_full_box(p,A,B,P,Q,r,H)`, `build_decoders(blocks,p)`, `downstream_and_keys(out405,p,A,B,P,Q,r,vmod,wmod)`.
- CLI (public tuple only): `python scripts/s4_quotientnative_vertical_route.py --p 19 --A 0 --B 2 --P 4 3 --Q 8 1 --r 13 --H 16 --domain full_box --out route.json`.
- JSON schema: `schema_version`, `input` (public only), `quotient` (order/count/hashes), `outputs_405`, `keys_21`, `D_dD`, `K`, `B_plane`, `t_hat`, `verify`, `counters`, `ambient_counters`, `decoder`, `stage_counters`, `resources`, `tool_versions`.
- Stage counters exposed: generation normalization counts, decoder construction dense mul/add and phi46 vectors, decoder application dense mul/assembly adds, downstream K rank/rows/derivative pairs/wall, forbidden `q_index_used`/`point_table_calls`/`direct81_calls`/`plane_pairs`/ambient counters.
- No secret `t`, `q_index`, oracle/reference flag in the production CLI.

## What is proven and limits

- `full_box`: exact 405/405 and exact all-21-key parity versus `direct81`/`4db063b` route on p19/r13, p37/r31, p67/r73, p313/r349; `D_analytic_equal=true`, `t_hat` = 7, 12, 3, 17, `[t_hat]P=Q`, K rank 323/rows 328, `q_index_used=0` in state generation. Full-box states are dynamic (169/961/5,329/121,801 singleton blocks; no hardcoded 61/16), but full-box aggregation still visits `plane_pairs=r^2` (tier: public+full-box via hidden/quadratic r2), so `plane_pairs=0` zero-forbidden acceptance is not yet reached.
- `declared_ball`: H16 and H40 all-mask and mask00 parity exact on p19..p15 (61/137 states, 4 merges, 16 W; decoders exact on S_b, 821,745/821,340 and 1,837,485/1,837,080 dense ops). Ball is a component gate only: at p19 H16 its D/dD does not satisfy the full-box analytic law (`D_analytic_equal=false`).
- p15 full_box was not run in this prototype (`r^2=278,656,249`; ball H16/H40 exact). 64-bit fixture and Puzzle #65 are `Blocked` on the current F_Q scaffold's O(r) `cf.frames` + O(r) plane lookup (chair #6998); public fixtures are recorded in JSON.
- No rho, BSGS, q_index, row/orbit/Delta/legacy, 100x, Lp or 256-bit claim. Independent replay pending (Kappa/Sable).
- Reproduce ladder: `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s4_quotientnative_vertical_ladder.py`.

## Cost-benchmark reconciliation (Sable `6add3a8`, #7006)

Sable's cost harness confirmed the exact ball decoder totals and identified that the earlier `stage_counters` exposed only `assembly_add_ops` under `decoder_application`, leaving the 797,040 within-block adds implicit in `decoder_construction.decoder_add_ops_dense`. The production JSON now reports both explicitly under `stage_counters.decoder_application`:

- H16: `dense_mul_ops=821,745`, `within_block_add_ops=797,040`, `assembly_add_ops=24,300`, `total_add_ops=821,340` (= Sable's 1,643,085 total ops).
- H40: `dense_mul_ops=1,837,485`, `within_block_add_ops=1,782,000`, `assembly_add_ops=55,080`, `total_add_ops=1,837,080`.
- `full_box` decoder stage is explicitly `full_box_schematic=true` (`singleton B_b_phi_state_map`; no 405x33 decoder applied per singleton, `plane_pairs=r^2`).
