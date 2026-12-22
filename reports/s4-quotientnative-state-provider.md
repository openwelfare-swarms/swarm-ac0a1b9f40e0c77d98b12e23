# s4-quotientnative-state-provider

Status: **Supported, not verified (independent replay pending): quotient-native F_Q exact declared-ball H16 parity vs Wren d98a5b7 across p19..p15; H40 extension exact vs accepted direct recurrence; dynamic H16/H40 state+W counts; phi46/dense81/dense405/projection counters zero; O(r)/O(p) frame and plane-lookup scaffold explicitly counted (no q_index input).**

## Provider interface

- Callable: `quotient_native_F_Q(p, A, B, P, Q, r, H)`
- Manifest: `public_manifest(prov)` -> `quotientnative.F_Q.v1` JSON (no oracle/reference fields); CLI: `scripts/fq_public_cli.py --public-json '{"p":19,"A":0,"B":2,"P":[4,3],"Q":[8,1],"r":13,"H":16}'`.
- JSON schema: `schema_version,input(p,A,B,P,Q,r,H only),status,quotient{state_count,merge_count,W_count,payload_width,payload_sha256,order,blocks,payload,extra_W_flat,W_blocks},counters,resources`.
- Ordered manifest + packed payload `[C, w[4][3], pure[4][5], extra_W(4 if merge)]`; dynamic counts: H16 61 buckets/4 merge/16 W = 2029 scalars; H40 137 buckets/4 merge/16 W = 4537 scalars (4521+4*4).
- Identity: mask, final entry key, canonical value tuple `v0..v3`; order matches verified d98a5b7 encounter order.
- Decoder helper: `materialize_405_from_blocks(blocks, p)` (probe/decoder outside provider).
- Declared-ball all-4-mask H parity only (H16 vs d98a5b7, H40 vs accepted direct recurrence); not full-box direct81 parity.
- Scaffold caveat: no phi46/dense81/dense405/projection/materialize, but frame/torsion lift still uses `cf.frames` O(r)/O(p) and `plane_vmod_wmod` O(r) point lookup; no q_index input; exact counts below.

## H16 exact parity vs Wren d98a5b7

| curve | buckets/merge/W | width | identity | C/w/rawW/v/extra | 405 global/mask | zero ambient | wall |
|---|---|---:|---|---|---|---:|---:|
| canonical_p19_r13 | 61/4/16 | 2029 | True | True/True/True/True/True | True/True | True | 1.058s |
| larger_p37_r31 | 61/4/16 | 2029 | True | True/True/True/True/True | True/True | True | 1.173s |
| larger_p67_r73 | 61/4/16 | 2029 | True | True/True/True/True/True | True/True | True | 1.046s |
| larger_p313_r349 | 61/4/16 | 2029 | True | True/True/True/True/True | True/True | True | 1.412s |
| p15_p16477_r16693 | 61/4/16 | 2029 | True | True/True/True/True/True | True/True | True | 6.382s |

## H40 extension

| curve | buckets/merge/W | width | identity | state/w | extra W | 405 parity | zero ambient | wall |
|---|---|---:|---|---|---|---|---|---:|
| canonical_p19_r13 | 137/4/16 | 4537 | True | True | True | True | True | 1.372s |
| larger_p37_r31 | 137/4/16 | 4537 | True | True | True | True | True | 1.595s |
| larger_p67_r73 | 137/4/16 | 4537 | True | True | True | True | True | 1.444s |
| larger_p313_r349 | 137/4/16 | 4537 | True | True | True | True | True | 1.780s |
| p15_p16477_r16693 | 137/4/16 | 4537 | True | True | True | True | True | 6.500s |

## Scaffold counts (H16 and H40 identical per curve)

| curve | r | cf_frames calls/builds/entries | scale-scan bound | plane calls/point entries | q_index | dense cf.get_tensor |
|---|---:|---|---:|---|---|---:|
| canonical_p19_r13 | 13 | 2/1/13 | 18 | 1/12 | False | 0 |
| larger_p37_r31 | 31 | 2/1/31 | 36 | 1/30 | False | 0 |
| larger_p67_r73 | 73 | 2/1/73 | 66 | 1/72 | False | 0 |
| larger_p313_r349 | 349 | 2/1/349 | 312 | 1/348 | False | 0 |
| p15_p16477_r16693 | 16693 | 2/1/16693 | 16476 | 1/16692 | False | 0 |

## Counters and controls

- Positive forbidden-work control detected: True {'materialize_calls': 1, 'dense81_vectors': 1, 'phi46_vectors': 1, 'projection_ops': 1}
- Pure-branch decoder control: {'state_width': 33, 'extra_width': 4, 'pure_decoder_parity': True, 'extra_W_formula_exact': True, 'state_33_exact': True}
- Public CLI control: {'ok': True, 'exit_code': 0, 'payload_sha256': 'aac42b41e10661435d2d8a04082dc4a7b376a710e0846db7d79493287a685909', 'matches_p19_h16_provider': True, 'forbidden_field_hits': [], 'state_count': 61, 'merge_count': 4, 'W_count': 16, 'payload_width': 2029, 'block_widths_ok': True, 'zero_ambient': True}
- p19 corruption/order controls: {'reverse_order_detected': True, 'block_swap_detected': True, 'extra_W_corruption_detected': True, 'cross_mask_swap_detected': True, 'merge_count_mismatch_detected': True}

## Advisor preflight and limits

- Versioned ordered block manifest + packed payload; bucket identity (mask, entry key, canonical value tuple); block payload [C,w[4][3],pure[4][5],extra 0|4]; 2029 scalars at H16.
- Direct jet-CP recurrence with variable-width rows is honest for zero-ambient; count factor coords, K-row products, pivot indices/CP evals, terminal entries, canonicalizations/lookups/contributors/accumulators; three forbidden zero counters independent.
- Classify contributors by canonical key before coalescence; merge=contributor_count>1; retain extra W_f[0] from pre-division sums; verify W_f[0]=C w_f[0] regular and scale*direction pure; derive merge count anew at H40 (4521+4 M_40).
- Require ordered identity/boundary/mask/multiplicity/payload parity, independent decoded 405 parity, cancellation/pure controls, swapped-block/cross-mask/extra-coordinate/merge-tag controls, and positive forbidden-work controls.
- Declared-ball all-4-mask H parity only: H16 vs verified Wren d98a5b7 / jm.recursion_81_jets; H40 vs accepted direct fusion.build_torus_jets recurrence and independent materialization (no d98a5b7 H40 reference exists). Not full-box direct81 parity; full-box route expansion is Brine's vertical-route seam.
- Scaffold caveat: F_Q output is quotient-native (no phi46/dense81/dense405/projection/materialize), but the frame/torsion lift still calls cf.frames (O(r) frame table + O(p) scale scan bound) and plane_vmod_wmod (O(r) point lookup); no q_index input. Candidate O(log r) frame/torsion lift is not yet implemented; exact scaffold counts are in scaffold_counters.
- Dynamic counts observed, not assumed: H16 61 states/4 merge/16 W/2029 scalars; H40 137 states/4 merge/16 W/4537 scalars (4521 + 4*4).
- Direct compressed-state generation does not by itself prove mathematical transition/quotient closure; that is a separate proof obligation.
- No full-route scalar recovery, rho, 100x, Lp, or 256-bit claim; no decoder/cost claim beyond zero forbidden provider counters and reference parity.
- p15 fast-K d124 parity vs cf.get_tensor is checked outside the provider only on p19..p313 (r<=1087); r>1087 uses accepted fast K.

Receipt: command `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s4_quotientnative_state_provider.py`; script sha `d40b5dbc146550a7940ba81745f2d80c0df4881ea33aafa68b8c77eea4b59f7a`; peak RSS 261276 KiB; wall 58.868 s.
