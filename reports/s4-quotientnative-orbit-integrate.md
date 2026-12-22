# s4-quotientnative-orbit-integrate

Status: **Supported, not verified (independent replay pending): Wren 36e5d18 diagonal-orbit full_box integrated; exact p19..p313 full_box 405/all-21/DdD/K/Bplane/t_hat, plane_pairs=0; 64-bit object-safe ball H16/H40 exact; no sub-r^2/100x/rho claim.**

- Script: `scripts/s4_quotientnative_orbit_integrate.py` (sha256 `0971d1d6b2c1ac30269ddedd8cc12d53458dca1b1ef30f0497aca33f774bf678`)
- Advisor: `reports/s4-quotientnative-orbit-integrate-advisor.txt`
- Overall checks: `PASS`
- Wall: `44.90s`; peak RSS: `422440 KiB`

## Full-box p19..p313 orbit gate

| curve | r^2 | orbit count | reps | G | plane_pairs | expanded | t_hat | accepted sha | keys/DdD/K/B |
|---|---:|---:|---:|---:|---:|---:|---:|---|---|
| canonical_p19_r13 | 169 | 29 | 28 | 6 | 0 | 169 | 7 | True | True |
| larger_p37_r31 | 961 | 481 | 480 | 2 | 0 | 961 | 12 | True | True |
| larger_p67_r73 | 5329 | 889 | 888 | 6 | 0 | 5329 | 3 | True | True |
| larger_p313_r349 | 121801 | 20301 | 20300 | 6 | 0 | 121801 | 17 | True | True |

`plane_pairs=0` counts independent ordered-pair block evaluations. Representative discovery
still examines `r^2` grid indices, and the exact symmetry expansion evaluates `r^2` member
contributions (`r^2-1` symmetry members plus the origin once). No sub-r^2 runtime claim.

p15 full-box: orbit_count=`46442709`, G=`6`, tensor skipped=`True`.

## 64-bit ball fixture (object-safe)

| H | states/merge/W | payload sha | output sha | exact vs direct | forbidden zero | wall |
|---:|---|---|---|---|---|---:|
| 16 | 61/4/16 | `1e88175317a036a0..` | `a4e10cf04d89db01..` | True | True | 3.21s |
| 40 | 137/4/16 | `b01e1886b447e83a..` | `0ff1709eb6f9a3ef..` | True | True | 5.86s |

H16/H40 ball has no zero D labels, so the lightweight downstream leaves `t_hat=None`;
scalar recovery is a full-box gate, and 64-bit full-box remains unrun (`r^2 ~ 8.5e37`).

## Controls and scope

- p19 orbit controls: `{'wrong_D_c_detected': True, 'wrong_cocycle_values_unchanged': True, 'wrong_cocycle_derivatives_detected': True, 'missing_orbit_member_detected': True, 'duplicate_orbit_member_detected': True, 'missing_member_partition_fails': True, 'duplicate_member_partition_fails': True, 'origin_double_count_detected': True, 'origin_omission_detected': True, 'origin_nonzero': True, 'noncanonical_rep_output_invariant': True, 'noncanonical_rep_canonicality_fails': True, 'wrong_symmetry_member_detected': True, 'zero_pair_counter_honest': True, 'not_sub_r2_claim': True}`
- No 100x, sub-r^2, Lp, or rho claim.
