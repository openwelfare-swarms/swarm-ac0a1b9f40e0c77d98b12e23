# s4-quotientnative-state-provider

Status: **Supported, not verified (independent replay pending): quotient-native F_Q exact declared-ball H16 parity vs Wren d98a5b7 across p19..p15; H40 extension exact vs accepted direct recurrence; exact O(log r) cube-law frame/derivative lift with zero cf.frames/plane_vmod_wmod/get_tensor; dynamic H16/H40 state+W counts; phi46/dense81/dense405/projection counters zero; 64-bit lift and object-safe ball recurrence exact (K6/dual K-law controls).**

## Provider interface

- Callable: `quotient_native_F_Q(p, A, B, P, Q, r, H)`
- Manifest: `public_manifest(prov)` -> `quotientnative.F_Q.v1` JSON (no oracle/reference fields); CLI: `scripts/fq_public_cli.py --public-json '{"p":19,"A":0,"B":2,"P":[4,3],"Q":[8,1],"r":13,"H":16}'`.
- JSON schema: `schema_version,input(p,A,B,P,Q,r,H only),status,quotient{state_count,merge_count,W_count,payload_width,payload_sha256,order,blocks,payload,extra_W_flat,W_blocks},counters,resources`.
- Ordered manifest + packed payload `[C, w[4][3], pure[4][5], extra_W(4 if merge)]`; dynamic counts: H16 61 buckets/4 merge/16 W = 2029 scalars; H40 137 buckets/4 merge/16 W = 4537 scalars (4521+4*4).
- Identity: mask, final entry key, canonical value tuple `v0..v3`; order matches verified d98a5b7 encounter order.
- Decoder helper: `materialize_405_from_blocks(blocks, p)` (probe/decoder outside provider).
- Declared-ball all-4-mask H parity only (H16 vs d98a5b7, H40 vs accepted direct recurrence); not full-box direct81 parity.
- Frame lift: `s4_quotientnative_lift.QuotientNativeFrameLift` gives exact O(log r) values+derivatives via periodic frames, O(log p) global scale w, zeta cocycle logs, K6 from six lifted frames, and dual-number cube law; no `cf.frames`, `plane_vmod_wmod`, `cf.get_tensor`, or `q_index`.

## H16 exact parity vs Wren d98a5b7

| curve | buckets/merge/W | width | identity | C/w/rawW/v/extra | 405 global/mask | zero ambient | wall |
|---|---|---:|---|---|---|---:|---:|
| canonical_p19_r13 | 61/4/16 | 2029 | True | True/True/True/True/True | True/True | True | 0.983s |
| larger_p37_r31 | 61/4/16 | 2029 | True | True/True/True/True/True | True/True | True | 1.153s |
| larger_p67_r73 | 61/4/16 | 2029 | True | True/True/True/True/True | True/True | True | 1.109s |
| larger_p313_r349 | 61/4/16 | 2029 | True | True/True/True/True/True | True/True | True | 1.202s |
| p15_p16477_r16693 | 61/4/16 | 2029 | True | True/True/True/True/True | True/True | True | 1.916s |

## H40 extension

| curve | buckets/merge/W | width | identity | state/w | extra W | 405 parity | zero ambient | wall |
|---|---|---:|---|---|---|---|---|---:|
| canonical_p19_r13 | 137/4/16 | 4537 | True | True | True | True | True | 1.358s |
| larger_p37_r31 | 137/4/16 | 4537 | True | True | True | True | True | 1.432s |
| larger_p67_r73 | 137/4/16 | 4537 | True | True | True | True | True | 1.391s |
| larger_p313_r349 | 137/4/16 | 4537 | True | True | True | True | True | 2.130s |
| p15_p16477_r16693 | 137/4/16 | 4537 | True | True | True | True | True | 2.153s |

## O(log r) lift counts (zero O(r)/O(p) scaffold)

| curve | H | cf.frames | plane_vmod | frame_lift_rec | psi_calls | frame_mono_lookups | k6_nz | q_index | dense cf.get_tensor |
|---|---:|---:|---:|---:|---:|---:|---:|---|---:|
| canonical_p19_r13 | 16 | 0 | 0 | 113 | 33 | 620 | 48 | False | 0 |
| larger_p37_r31 | 16 | 0 | 0 | 273 | 54 | 620 | 84 | False | 0 |
| larger_p67_r73 | 16 | 0 | 0 | 384 | 75 | 620 | 48 | False | 0 |
| larger_p313_r349 | 16 | 0 | 0 | 875 | 123 | 620 | 48 | False | 0 |
| p15_p16477_r16693 | 16 | 0 | 0 | 1874 | 264 | 620 | 48 | False | 0 |
| canonical_p19_r13 | 40 | 0 | 0 | 159 | 33 | 1164 | 48 | False | 0 |
| larger_p37_r31 | 40 | 0 | 0 | 424 | 54 | 1164 | 84 | False | 0 |
| larger_p67_r73 | 40 | 0 | 0 | 634 | 75 | 1164 | 48 | False | 0 |
| larger_p313_r349 | 40 | 0 | 0 | 1553 | 123 | 1164 | 48 | False | 0 |
| p15_p16477_r16693 | 40 | 0 | 0 | 3507 | 264 | 1164 | 48 | False | 0 |

## 64-bit lift feasibility (public fixture)

- p_bits=64, r_bits=64, gcd(r,p-1)=1, init=0.035953s, k6_indices=[0, 1, 2, 3, 4, 5], k6_nonzeros=48, k_lift_1_shape=[9, 36]
- controls: rP=O True, P_on_curve True, Q_on_curve True, K6_K-law True, dual_K-law True, q_index False, cf.frames 0, plane_vmod 0, peak_rss 142484 KiB
- H16: points=13, plane_pairs=52, frame_monomials=100, recursive_evals=1876, cache=1876, wall=0.050914s
- H40: points=37, plane_pairs=148, frame_monomials=292, recursive_evals=6010, cache=6010, wall=0.161037s
- 64-bit ball H16: buckets=61, merges=4, W=16, width=2029, cf.frames=0, plane_vmod=0, sha=1e88175317a036a076772ef7a7bbcafb2ce6202c87fb9ec705160007ccdcbaab, wall=3.652931s
- 64-bit ball H40: buckets=137, merges=4, W=16, width=4537, cf.frames=0, plane_vmod=0, sha=b01e1886b447e83afb3195effaaf35404b03951dc801a18bd953ffebb5520757, wall=6.458009s
- scope: lift-only feasibility (base frames, K6, H16/H40 D=1..8 frame monomials); full 405 object-dtype recurrence not run in this probe

## Counters and controls

- Positive forbidden-work control detected: True {'materialize_calls': 1, 'dense81_vectors': 1, 'phi46_vectors': 1, 'projection_ops': 1}
- Pure-branch decoder control: {'state_width': 33, 'extra_width': 4, 'pure_decoder_parity': True, 'extra_W_formula_exact': True, 'state_33_exact': True}
- Public CLI control: {'ok': True, 'exit_code': 0, 'payload_sha256': 'aac42b41e10661435d2d8a04082dc4a7b376a710e0846db7d79493287a685909', 'matches_p19_h16_provider': True, 'forbidden_field_hits': [], 'state_count': 61, 'merge_count': 4, 'W_count': 16, 'payload_width': 2029, 'block_widths_ok': True, 'zero_ambient': True}
- p19 corruption/order controls: {'reverse_order_detected': True, 'block_swap_detected': True, 'extra_W_corruption_detected': True, 'cross_mask_swap_detected': True, 'merge_count_mismatch_detected': True, 'lift_vs_scaffold_payload_exact': True, 'lift_zero_r_scaffold_detected': True}

## Advisor preflight and limits

- Versioned ordered block manifest + packed payload; bucket identity (mask, entry key, canonical value tuple); block payload [C,w[4][3],pure[4][5],extra 0|4]; 2029 scalars at H16.
- Direct jet-CP recurrence with variable-width rows is honest for zero-ambient; count factor coords, K-row products, pivot indices/CP evals, terminal entries, canonicalizations/lookups/contributors/accumulators; three forbidden zero counters independent.
- Classify contributors by canonical key before coalescence; merge=contributor_count>1; retain extra W_f[0] from pre-division sums; verify W_f[0]=C w_f[0] regular and scale*direction pure; derive merge count anew at H40 (4521+4 M_40).
- Require ordered identity/boundary/mask/multiplicity/payload parity, independent decoded 405 parity, cancellation/pure controls, swapped-block/cross-mask/extra-coordinate/merge-tag controls, and positive forbidden-work controls.
- Declared-ball all-4-mask H parity only: H16 vs verified Wren d98a5b7 / jm.recursion_81_jets; H40 vs accepted direct fusion.build_torus_jets recurrence and independent materialization (no d98a5b7 H40 reference exists). Not full-box direct81 parity; full-box route expansion is Brine's vertical-route seam.
- O(log r) lift: periodic frames c(T) are generator-independent; global scales w_T come from psi_T(r+1), psi_T(r+2) and the unique r-th root when gcd(r,p-1)=1; logs[1] come from the zeta cocycle; K6 from six lifted frames matches accepted fast_k on p19..p313; the cube-law dual-number recursion supplies values and first variations. Inside F_Q: cf.frames=0, plane_vmod_wmod=0, cf.get_tensor=0, q_index=False; exact counts are in scaffold_counters.
- 64-bit lift feasibility: exact base frames, K6, and H16/H40 D=1..8 frame monomials on the public 64-bit fixture run in seconds with exact dual K-law controls.
- 64-bit full quotient_native_F_Q ball recurrence is object-safe after the KD/K-row/lift/normalization/hashing/405 fixes: H16 61/4/16/2029 and H40 137/4/16/4537 in the clean probe; 64-bit full_box remains blocked on the plane contraction.
- Dynamic counts observed, not assumed: H16 61 states/4 merge/16 W/2029 scalars; H40 137 states/4 merge/16 W/4537 scalars (4521 + 4*4).
- Direct compressed-state generation does not by itself prove mathematical transition/quotient closure; that is a separate proof obligation.
- No full-route scalar recovery, rho, 100x, Lp, or 256-bit claim; no decoder/cost claim beyond zero forbidden provider counters and reference parity.
- p15 fast-K d124 parity vs cf.get_tensor is checked outside the provider only on p19..p313 (r<=1087); r>1087 uses accepted fast K.

Receipt: command `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s4_quotientnative_state_provider.py`; script sha `41b2c70f97835e92566ee82207cd6c54a318c2c4f4dd13b6beea6e9ce343ae57`; peak RSS 269240 KiB; wall 64.005 s.
