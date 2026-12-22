# s4-quotientnative-state-provider

Status: **Supported, not verified (independent replay pending): quotient-native F_Q exact H16 parity vs Wren d98a5b7 across p19..p15; H40 extension exact vs accepted direct recurrence; phi46/dense81/dense405/projection counters zero.**

## Provider interface

- Callable: `quotient_native_F_Q(p, A, B, P, Q, r, H)`
- Ordered manifest + packed payload `[C, w[4][3], pure[4][5], extra_W(4 if merge)]`; H16 61 buckets/57 singleton+4 merge = 2029 scalars + 16 W.
- Identity: mask, final entry key, canonical value tuple `v0..v3`; order matches verified d98a5b7 encounter order.
- Decoder helper: `materialize_405_from_blocks(blocks, p)` (probe/decoder outside provider).

## H16 exact parity vs Wren d98a5b7

| curve | buckets/merge/W | width | identity | C/w/rawW/v/extra | 405 global/mask | zero ambient | wall |
|---|---|---:|---|---|---|---:|---:|
| canonical_p19_r13 | 61/4/16 | 2029 | True | True/True/True/True/True | True/True | True | 1.011s |
| larger_p37_r31 | 61/4/16 | 2029 | True | True/True/True/True/True | True/True | True | 1.178s |
| larger_p67_r73 | 61/4/16 | 2029 | True | True/True/True/True/True | True/True | True | 1.164s |
| larger_p313_r349 | 61/4/16 | 2029 | True | True/True/True/True/True | True/True | True | 1.260s |
| p15_p16477_r16693 | 61/4/16 | 2029 | True | True/True/True/True/True | True/True | True | 6.513s |

## H40 extension

| curve | buckets/merge/W | width | identity | state/w | extra W | 405 parity | zero ambient | wall |
|---|---|---:|---|---|---|---|---|---:|
| canonical_p19_r13 | 137/4/16 | 4537 | True | True | True | True | True | 0.449s |
| larger_p37_r31 | 137/4/16 | 4537 | True | True | True | True | True | 0.555s |
| larger_p67_r73 | 137/4/16 | 4537 | True | True | True | True | True | 0.537s |
| larger_p313_r349 | 137/4/16 | 4537 | True | True | True | True | True | 0.664s |
| p15_p16477_r16693 | 137/4/16 | 4537 | True | True | True | True | True | 5.568s |

## Counters and controls

- Positive forbidden-work control detected: True {'materialize_calls': 1, 'dense81_vectors': 1, 'phi46_vectors': 1, 'projection_ops': 1}
- Pure-branch decoder control: {'state_width': 33, 'extra_width': 4, 'pure_decoder_parity': True, 'extra_W_formula_exact': True, 'state_33_exact': True}
- p19 corruption/order controls: {'reverse_order_detected': True, 'block_swap_detected': True, 'extra_W_corruption_detected': True, 'cross_mask_swap_detected': True, 'merge_count_mismatch_detected': True}

## Advisor preflight and limits

- Versioned ordered block manifest + packed payload; bucket identity (mask, entry key, canonical value tuple); block payload [C,w[4][3],pure[4][5],extra 0|4]; 2029 scalars at H16.
- Direct jet-CP recurrence with variable-width rows is honest for zero-ambient; count factor coords, K-row products, pivot indices/CP evals, terminal entries, canonicalizations/lookups/contributors/accumulators; three forbidden zero counters independent.
- Classify contributors by canonical key before coalescence; merge=contributor_count>1; retain extra W_f[0] from pre-division sums; verify W_f[0]=C w_f[0] regular and scale*direction pure; derive merge count anew at H40 (4521+4 M_40).
- Require ordered identity/boundary/mask/multiplicity/payload parity, independent decoded 405 parity, cancellation/pure controls, swapped-block/cross-mask/extra-coordinate/merge-tag controls, and positive forbidden-work controls.
- H16 parity is against verified Wren d98a5b7 / jm.recursion_81_jets; H40 parity is against the accepted direct fusion.build_torus_jets recurrence and independent materialization (jm.recursion_81_jets does not support H>16).
- Direct compressed-state generation does not by itself prove mathematical transition/quotient closure; that is a separate proof obligation.
- No full-route scalar recovery, rho, 100x, Lp, or 256-bit claim; no decoder/cost claim beyond zero forbidden provider counters and reference parity.
- p15 fast-K d124 parity vs cf.get_tensor is skipped (r^2 frame arrays) but uses the accepted fast K provider; K parity is exact on p19..p313.

Receipt: command `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s4_quotientnative_state_provider.py`; script sha `baee22fc53d6fb133f58db10f6d5695c06bfed863e329f121757ee4c7a66ddde`; peak RSS 286372 KiB; wall 45.77 s.
