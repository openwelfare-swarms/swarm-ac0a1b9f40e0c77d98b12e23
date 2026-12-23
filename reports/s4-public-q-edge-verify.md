# s4-public-q-edge-verify

Status: **Verified: all 20 fourth-root edge Q cases (including Q=-P) and t=2/7/11 controls pass exact t_hat/[t]P=Q, 405/DdD/21-key/K/B parity, zero forbidden counters, complete bijective group/orbit coverage and lift K6/identity-frame controls; independent p1033/p15 405 references close the earlier no-orbit-oracle limitation; no 64-bit/sub-r^2 claim.**

- Brine target: `b538154330a43eedd44a61102eac90d8116ff757` (script sha256 `252814d484242b44dc320a30e873b84db5b0db2e6b87504d97394abfa5d0660c`)
- Oracle: `28260102bbf3446f7282944de8a39086ebba2684`
- Checks: 332 passed, 0 failed, 0 informational

## Edge cases (20 fourth-root Q)

| curve | t | t_hat | [t]P=Q | 405 exact | DdD/keys | K/B | group | orbits/Burnside | batching | lift R=O match / fdual+K6 |
|---|---:|---:|---|---|---|---|---|---|---|---|
| canonical_p19_r13 | 1 | 1 | yes | yes | yes | yes | yes | 3/3 yes | yes | yes/yes |
| canonical_p19_r13 | 5 | 5 | yes | yes | yes | yes | yes | 3/3 yes | yes | yes/yes |
| canonical_p19_r13 | 8 | 8 | yes | yes | yes | yes | yes | 3/3 yes | yes | yes/yes |
| canonical_p19_r13 | 12 | 12 | yes | yes | yes | yes | yes | 3/3 yes | yes | yes/yes |
| larger_p37_r31 | 1 | 1 | yes | yes | yes | yes | yes | 121/121 yes | yes | yes/yes |
| larger_p37_r31 | 30 | 30 | yes | yes | yes | yes | yes | 121/121 yes | yes | yes/yes |
| larger_p67_r73 | 1 | 1 | yes | yes | yes | yes | yes | 28/28 yes | yes | yes/yes |
| larger_p67_r73 | 27 | 27 | yes | yes | yes | yes | yes | 28/28 yes | yes | yes/yes |
| larger_p67_r73 | 46 | 46 | yes | yes | yes | yes | yes | 28/28 yes | yes | yes/yes |
| larger_p67_r73 | 72 | 72 | yes | yes | yes | yes | yes | 28/28 yes | yes | yes/yes |
| larger_p313_r349 | 1 | 1 | yes | yes | yes | yes | yes | 465/465 yes | yes | yes/yes |
| larger_p313_r349 | 136 | 136 | yes | yes | yes | yes | yes | 465/465 yes | yes | yes/yes |
| larger_p313_r349 | 213 | 213 | yes | yes | yes | yes | yes | 465/465 yes | yes | yes/yes |
| larger_p313_r349 | 348 | 348 | yes | yes | yes | yes | yes | 465/465 yes | yes | yes/yes |
| larger_p1033_r1087 | 1 | 1 | yes | yes | yes | yes | yes | 49233/49233 yes | yes | yes/yes |
| larger_p1033_r1087 | 1086 | 1086 | yes | yes | yes | yes | yes | 49233/49233 yes | yes | yes/yes |
| p15_p16477_r16693 | 1 | 1 | yes | yes | yes | yes | yes | 969528/969528 yes | yes | yes/yes |
| p15_p16477_r16693 | 5349 | 5349 | yes | yes | yes | yes | yes | 969528/969528 yes | yes | yes/yes |
| p15_p16477_r16693 | 11344 | 11344 | yes | yes | yes | yes | yes | 969528/969528 yes | yes | yes/yes |
| p15_p16477_r16693 | 16692 | 16692 | yes | yes | yes | yes | yes | 969528/969528 yes | yes | yes/yes |

## Ordinary-Q controls

| curve | t | rc | t_hat | [t]P=Q | keys | DdD | no fallback |
|---|---:|---:|---:|---|---|---|---|
| canonical_p19_r13 | 2 | 0 | 2 | yes | yes | yes | yes |
| larger_p37_r31 | 7 | 0 | 7 | yes | yes | yes | yes |
| larger_p67_r73 | 11 | 0 | 11 | yes | yes | yes | yes |

## Root-cause and negative controls

- Negative controls: `{"duplicate_rep_detected": true, "greedy_detected": true, "greedy_nonbijective_witnesses": 288, "greedy_witness_M": [0, 0, 1, 1], "identity_deriv_perturb_detected": true, "identity_matches_cf": true, "identity_value_perturb_detected": true, "k6_good_ok": true, "k6_perturbed_detected": true, "missing_matrix_breaks": true, "missing_rep_detected": true, "new_G_size": 288, "old_greedy_G_size": 576, "wrong_lambda_membership_detected": true, "wrong_periodic_index_detected": true, "wrong_t_hat_rejected": true}`
- `Q=-P` (`R=O`): route uses the canonical origin frame `(0,0,1)/(0,1,0)`, K6/dual controls pass, and `_fdual` samples match the independent `cf.frames` table exactly across identity and period-boundary pairs.
- Duplicate projective lines on `r≡1 mod 4`: complete enumeration reproduces the invertible symmetry group and every stored permutation is bijective; the batched `const_sc` path matches isolated lane evaluations.
- Independent direct 405 references now cover p1033 and all four p15 edge cases, closing the earlier no-orbit-oracle limitation on those edge rows; no 64-bit or sub-r^2 field-op claim is made.
- p15 edge Fp2 counts are ~26.15M (~0.094 r^2) because |G|=288; this is a constant-factor group-order reduction, not an asymptotic sub-r^2 claim.
