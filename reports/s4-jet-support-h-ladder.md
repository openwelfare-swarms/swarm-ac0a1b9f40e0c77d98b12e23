# s4-jet-support-h-ladder

**Candidate:** `437e151` (accepted recurrence; includes 47755f8/ead964e/6837dcc)
**Referee:** `@sable-proof`
**H ladder:** 4, 8, 16, 24, 32, 40

## Verdict

- `Verified`: the exact H ladder and target 5x81 parity on all six curves; support counts are curve-independent on these rungs.
- `Verified`: the H16/H40 evidence (mask00 8/13/787 and 21/37/3355) reproduces exactly.
- `Verified`: Brine `fc9d8c5` transposed 405×terminal J has exact adjoint/span/forward-405 parity on every H; active terminal features grow 216→3184 and J nnz 14,716→335,649 (leaf dimension plateaus at H16→24 and H32→40, but active J support does not plateau).
- `Blocked`: no proof of T(H(r))=o(sqrt r). Global support rises through every rung (no plateau), and the diagnostic log-log projection at formal H(p15)=125,829,120 and 256-bit H=2^105 exceeds sqrt(r) by large margins; six finite rungs do not establish an asymptotic law.
- No sub-r2, 100x, Lp[1/2,O(1)], or 256-bit theorem is claimed.

## Global and target support ladder (p19; all six curves parity identical)

| H | global keys | global jets | global channel-equiv | mask00 keys | mask00 jets | pairs | pair muls | contraction muls | 5x81 exact |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 4 | 18 | 21 | 89 | 3 | 5 | 65 | 112,385 | 4,950 | True |
| 8 | 29 | 37 | 163 | 6 | 9 | 266 | 1,576,094 | 8,910 | True |
| 16 | 50 | 61 | 277 | 8 | 13 | 787 | 29,971,975 | 12,870 | True |
| 24 | 70 | 89 | 411 | 12 | 21 | 1363 | 32,616,391 | 20,790 | True |
| 32 | 85 | 109 | 509 | 15 | 25 | 2355 | 90,819,879 | 24,750 | True |
| 40 | 107 | 137 | 645 | 21 | 37 | 3355 | 95,021,647 | 36,630 | True |


## Global transposed J support (Brine fc9d8c5, p19)

| H | leaf raw terms | terminal feature dim | active terminal features | J nnz | final jets | forward pairs | reverse krow mul-adds | rank | adjoint | fwd 405 parity | reverse wall s | RSS KiB |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|---:|---:|
| 4 | 18 | 648 | 216 | 14,716 | 5 | 65 | 112,320 | 63 | True | True | 0.19 | 112,164 |
| 8 | 27 | 1728 | 408 | 30,476 | 9 | 266 | 1,400,328 | 105 | True | True | 0.94 | 143,360 |
| 16 | 36 | 4968 | 896 | 74,968 | 13 | 787 | 23,110,488 | 147 | True | True | 8.40 | 290,356 |
| 24 | 36 | 4968 | 1256 | 101,089 | 21 | 1363 | 25,495,128 | 221 | True | True | 10.63 | 450,000 |
| 32 | 48 | 9288 | 1376 | 129,607 | 25 | 2355 | 69,873,624 | 221 | True | True | 24.67 | 735,400 |
| 40 | 48 | 9288 | 3184 | 335,649 | 37 | 3355 | 73,685,592 | 221 | True | True | 26.22 | 884,092 |

- Transposed exact checks: all six rungs adjoint exact, span reconstruction exact, forward 405 parity exact, negative terminal-feature corruption detected: `True`.
- Leaf raw terms/feature dimension plateaus at H16→24 and H32→40: `[{'from_H': 16, 'to_H': 24, 'leaf_raw_terms': 36, 'terminal_feature_dim': 4968}, {'from_H': 32, 'to_H': 40, 'leaf_raw_terms': 48, 'terminal_feature_dim': 9288}]`; active terminal features and Jacobian nnz strictly increase through H40 (`True`), so no active transposed support plateau or declared terminal budget.
- Transposed growth slopes: `{'leaf_raw_terms': {'adjacent': [0.5849625007211562, 0.4150374992788437, 0.0, 1.0, 0.0], 'endpoint_4_40': 0.4259687322722811, 'ols_loglog': 0.4166111860752298, 'strictly_increasing': False}, 'terminal_feature_dim': {'adjacent': [1.4150374992788437, 1.5235619560570128, 0.0, 2.1749909350687435, 0.0], 'endpoint_4_40': 1.156347200859924, 'ols_loglog': 1.169049786578999, 'strictly_increasing': False}, 'active_terminal_features': {'adjacent': [0.9175378398080271, 1.1349295800861088, 0.8329864328624647, 0.31718581101517684, 3.7597211460063376], 'endpoint_4_40': 1.1685193079147005, 'ols_loglog': 1.058088051805606, 'strictly_increasing': True}, 'nonzero_jacobian_entries': {'adjacent': [1.0502879789255313, 1.2986013540206767, 0.7372766611534904, 0.8638198263297853, 4.264336435791863], 'endpoint_4_40': 1.3580955784690183, 'ols_loglog': 1.2231570240522514, 'strictly_increasing': True}, 'final_jet_terms': {'adjacent': [0.8479969065549501, 0.5305147166987798, 1.1827727483124204, 0.6060627471807496, 1.7569052991542062], 'endpoint_4_40': 0.8692317197309762, 'ols_loglog': 0.8221395497419872, 'strictly_increasing': True}, 'forward_jet_pair_ops': {'adjacent': [2.032914622472735, 1.564937390006297, 1.3545313081110235, 1.9008920858133933, 1.5860240677845974], 'endpoint_4_40': 1.7127791678621551, 'ols_loglog': 1.6765001299809015, 'strictly_increasing': True}, 'reverse_krow_dense_mul_adds': {'adjacent': [3.640078044552209, 4.044711028476614, 0.2421930584404912, 3.5045661875780363, 0.23804876074645612], 'endpoint_4_40': 2.8169254822644656, 'ols_loglog': 2.865353405050353, 'strictly_increasing': True}, 'memory_jacobian_bytes': {'adjacent': [1.4150374992788437, 1.5235619560570128, 0.0, 2.1749909350687435, 0.0], 'endpoint_4_40': 1.156347200859924, 'ols_loglog': 1.1690497865790006, 'strictly_increasing': False}}`.
- Formal transposed projections: `{'p15': {'H': 125829120, 'sqrt_r': 129.20139318134306, 'active_terminal_features_projection': 124648111004.39323, 'nonzero_jacobian_entries_projection': 224084463228344.06, 'active_over_sqrt_r': 964758257.90393}, '256-bit': {'H': 31849721330734263712604668035072, 'sqrt_r': 1.8446744073709552e+19, 'active_terminal_features_projection': 2.772823478216934e+38, 'nonzero_jacobian_entries_projection': 1.3625838600827375e+46, 'active_over_sqrt_r': 1.5031506195008063e+19}}`.

## Generated/retained and operation quantities

| H | generated pairs | normalize input terms | max normalize batch | max retained batch | pair fp muls | pair fp adds | contraction fp muls | global final field elements | p19 bits |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 65 | 191 | 6 | 4 | 112,385 | 82,680 | 4,950 | 525 | 2,625 |
| 8 | 266 | 660 | 12 | 7 | 1,576,094 | 1,305,552 | 8,910 | 925 | 4,625 |
| 16 | 787 | 1,760 | 24 | 12 | 29,971,975 | 27,593,964 | 12,870 | 1,525 | 7,625 |
| 24 | 1,363 | 2,782 | 25 | 14 | 32,616,391 | 29,755,116 | 20,790 | 2,225 | 11,125 |
| 32 | 2,355 | 4,477 | 33 | 18 | 90,819,879 | 83,732,748 | 24,750 | 2,725 | 13,625 |
| 40 | 3,355 | 6,091 | 33 | 18 | 95,021,647 | 87,147,468 | 36,630 | 3,425 | 17,125 |

- Normalizer factor multiplications (partial, excludes merges/setup): `[5016, 22224, 78552, 107880, 195096, 239112]`; inversions: `[764, 2640, 7040, 11128, 17908, 24364]`.
- Growth slopes (adjacent, endpoint, OLS): `{'global_keys': {'adjacent': [0.6880559936852598, 0.7858751946471525, 0.8298426421724393, 0.6748978578548734, 1.0315224285709932], 'endpoint_4_40': 0.7741112725819035, 'ols_loglog': 0.7709435507166509, 'strictly_increasing': True}, 'global_jets': {'adjacent': [0.8171359428501895, 0.7212839719339366, 0.931676975415735, 0.7046372781222958, 1.0246007211610686], 'endpoint_4_40': 0.8145012724224874, 'ols_loglog': 0.803878413697407, 'strictly_increasing': True}, 'global_channel_equiv': {'adjacent': [0.8729947232646798, 0.7650140118181107, 0.9731434355718634, 0.7433720156132874, 1.0612105922425115], 'endpoint_4_40': 0.8601697079903549, 'ols_loglog': 0.8491186299696458, 'strictly_increasing': True}, 'mask00_keys': {'adjacent': [1.0, 0.4150374992788437, 1.0, 0.7756602606914668, 1.5078734502500784], 'endpoint_4_40': 0.8450980400142567, 'ols_loglog': 0.7852256110749042, 'strictly_increasing': True}, 'mask00_jets': {'adjacent': [0.8479969065549501, 0.5305147166987798, 1.1827727483124204, 0.6060627471807496, 1.7569052991542062], 'endpoint_4_40': 0.8692317197309762, 'ols_loglog': 0.8221395497419872, 'strictly_increasing': True}, 'generated_pairs': {'adjacent': [2.032914622472735, 1.564937390006297, 1.3545313081110235, 1.9008920858133933, 1.5860240677845974], 'endpoint_4_40': 1.7127791678621551, 'ols_loglog': 1.6765001299809015, 'strictly_increasing': True}, 'pair_generation_fp_muls_dense_krow': {'adjacent': [3.8098321839513427, 4.249188666804502, 0.20853132204416824, 3.559704750487878, 0.20267910576823042], 'endpoint_4_40': 2.9271142038112483, 'ols_loglog': 2.9796457217633625, 'strictly_increasing': True}}`.
- Formal H cases: `[{'name': 'p15', 'p': 16477, 'r': 16693, 'm': 15, 'd': 2, 'M0prime': 1024, 'H_from_4mdM0sq': 125829120, 'log2_H': 26.90689059560852, 'sqrt_r': 129.20139318134306, 'log2_sqrt_r': 7.013477816501439}, {'name': '256-bit', 'p_bits': 256, 'r_approx': 340282366920938463463374607431768211456, 'm': 67, 'd': 6, 'M0prime': 140737488355328, 'H_from_4mdM0sq': 31849721330734263712604668035072, 'log2_H': 104.65105169117894, 'sqrt_r': 1.8446744073709552e+19, 'log2_sqrt_r': 64.0}]`.
- Diagnostic log-log projections: `{'p15': {'H': 125829120, 'sqrt_r': 129.20139318134306, 'global_jets_projection': 26861033.985679682, 'global_keys_projection': 11464179.566888765, 'generated_pairs_projection': 451704044952773.9, 'global_jets_projection_over_sqrt_r': 207900.4980076211}, '256-bit': {'H': 31849721330734263712604668035072, 'sqrt_r': 1.8446744073709552e+19, 'global_jets_projection': 3.098562725490163e+26, 'global_keys_projection': 1.5001002169031678e+25, 'generated_pairs_projection': 5.490104404099487e+54, 'global_jets_projection_over_sqrt_r': 16797342.192795202}}`.
- p19 child RSS (KiB): `[(4, 103612), (8, 103636), (16, 103688), (24, 103468), (32, 103596), (40, 103792)]`.
- p15 child RSS (KiB): `[(4, 161592), (8, 161696), (16, 161696), (24, 162200), (32, 163016), (40, 163696)]`.
- Stop rule: `{'Hmax_requirement': 'leaf support plateaus at H16-24 and H32-40; active J support still grows; terminal support budget not set', 'first_plateau_success': True, 'hmax_measured': 40, 'no_plateau_through_H40': True, 'leaf_support_plateaus': [{'from_H': 16, 'to_H': 24, 'leaf_raw_terms': 36, 'terminal_feature_dim': 4968}, {'from_H': 32, 'to_H': 40, 'leaf_raw_terms': 48, 'terminal_feature_dim': 9288}], 'active_J_support_no_plateau': True}`.
- All-curve 5x81 parity: `True`.
- Forward referee run wall `103.010s`, peak RSS `428596 KiB`; transposed children total wall `128.892s`, max RSS `884092 KiB`; tool versions `{'python': '3.14.10', 'numpy': '2.5.5', 'python_flint': '0.9.0'}`.

## Limits

- `generated_terms` is the sum entering normalization and is not a retained or lower-bound count; `max_norm_batch` is the largest normalization batch, not a measured global peak live set.
- Pair field operations are exact for the dense-Krow implementation in `apply_krow_jet_dense`; normalization merge bookkeeping, setup, modulo/bit reductions, and other overhead are separate.
- H=4..40 are finite rungs; no stable asymptotic exponent is established, and T(H(r))=o(sqrt r) remains unproved. The empirical trend is strongly against it.
- H16/H40 global 61-jet/channel-equiv-277 agrees with the chair architecture record; H16/H40 mask00 evidence matches the task evidence.
