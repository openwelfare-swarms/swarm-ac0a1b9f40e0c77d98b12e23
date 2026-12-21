# s4-direct-frontier-100x-256

**Baseline:** `4db063b8dc1576adcc02ea3759137819d7f728f1` (`solve_public`)
**Direct frontier:** `6837dcc553a4be34ebd7e31cdd59cbc067cc37a8` direct provider + `scripts/s4_downstream_route.py` (exact downstream optimization)
**Referee:** `@sable-proof`

## Verdict

- Same-runner full-route 100x passes: `[('p67_r73', 'direct_batch', 140.5941371863075)]` (median wall, identical public inputs and all stages; no component-only denominator).
- The direct r² vectorized provider + downstream optimization is the fastest measured full route; the 39*r² invariant direct-box provider is exact but slower in wall time at small r due to action-matrix/nullspace setup overhead.
- p15 baseline is blocked/failed under the 3 GiB-class wall budget; candidate p15 is measured separately with no ratio claim.
- 256-bit feasibility: current direct r² route is far above the sqrt(r) reference (explicit ledger below); no 256-bit crossover and no sub-r²/Lp/256-bit claim.

## Same-runner full-route results

| fixture | baseline wall (s) | direct_batch wall (s) | batch ratio | batch 100x | direct_box wall (s) | box ratio | baseline RSS (KiB) |
|---|---:|---:|---:|---|---:|---:|---:|
| canonical_p19_r13 | 0.416624 | 0.029069 | 14.332276084421075 | False | 0.812515 | 0.5127578552101834 | 86864 |
| p37_r31 | 1.568587 | 0.037778 | 41.521382932719014 | False | 0.383907 | 4.085850219474465 | 86800 |
| p67_r73 | 6.429820 | 0.045733 | 140.5941371863075 | True | 0.345199 | 18.62640411801823 | 87612 |
| p15_p16477_r16693 | blocked (failed rc=-9) | 205.195039 | n/a | None | 114.218073 | n/a | None |

For rows where the baseline is blocked, `direct_batch_vs_direct_box` key agreement is recorded in JSON: [('p15_p16477_r16693', {'keys_match': True, 't_hat_match': True})].

## Exact checks and stage attribution

| fixture | keys match baseline | D/dD/K match baseline ref | t_hat | [t_hat]P=Q | no_q_index | negative controls |
|---|---|---|---:|---|---|---|
| canonical_p19_r13 direct_batch | True | True | 7 | True | True | True |
| canonical_p19_r13 direct_box | True | True | 7 | True | True | True |
| p37_r31 direct_batch | True | True | 12 | True | True | True |
| p37_r31 direct_box | True | True | 12 | True | True | True |
| p67_r73 direct_batch | True | True | 3 | True | True | True |
| p67_r73 direct_box | True | True | 3 | True | True | True |
| p15_p16477_r16693 direct_batch | None | None | 7 | True | True | True |
| p15_p16477_r16693 direct_box | None | None | 7 | True | True | True |

### Candidate stage profile (counted pass, seconds / share of wall)

| fixture | mode | provider s/share | fast_k | k_check | extract_B | origin/rank | largest stage |
|---|---|---:|---:|---:|---:|---:|---|
| canonical_p19_r13 | direct_batch | 0.00037/0.012 | 0.01945 | 0.00117 | 0.00301 | 0.00330 | fast_k |
| canonical_p19_r13 | direct_box | 0.84284/0.975 | 0.01212 | 0.00081 | 0.00164 | 0.00456 | provider |
| p37_r31 | direct_batch | 0.00060/0.014 | 0.02255 | 0.00287 | 0.00562 | 0.00475 | fast_k |
| p37_r31 | direct_box | 0.26711/0.876 | 0.02052 | 0.00290 | 0.00448 | 0.00453 | provider |
| p67_r73 | direct_batch | 0.00186/0.041 | 0.02142 | 0.00785 | 0.00616 | 0.00435 | fast_k |
| p67_r73 | direct_box | 0.30591/0.871 | 0.02224 | 0.00886 | 0.00581 | 0.00406 | provider |
| p15_p16477_r16693 | direct_batch | 161.47534/0.990 | 0.05206 | 1.47500 | 0.02687 | 0.14890 | provider |
| p15_p16477_r16693 | direct_box | 103.65533/0.983 | 0.05389 | 1.47061 | 0.08722 | 0.15278 | provider |

## Operation accounting

Advisor formula: `M = P(r)+B(r)+(k+8)r^2+F81+D+(c+i)r^2` `+(d+j)(r+1)^2/4+L`; three indexed scans are `32r^2,50r^2,47r^2` before shared downstream. The gate charges all provider, index, setup, K-check, extraction, precompute, origin/rank and recovery terms.

| fixture | mode | provider/index Fp muls | K-check / downstream note |
|---|---|---:|---|
| canonical_p19_r13 | direct_batch | 8450 (42r2 provider + 8r2 index) | 81*r^2 + 210*((r+1)^2/4); pairs=49 |
| canonical_p19_r13 | direct_box | 117456 + 1352 index | box=4056, contract81=113400, dims=3/6, pivot/pt=9 |
| p37_r31 | direct_batch | 48050 (42r2 provider + 8r2 index) | 81*r^2 + 210*((r+1)^2/4); pairs=256 |
| p37_r31 | direct_box | 67902 + 7688 index | box=40362, contract81=27540, dims=7/16, pivot/pt=23 |
| p67_r73 | direct_batch | 266450 (42r2 provider + 8r2 index) | 81*r^2 + 210*((r+1)^2/4); pairs=1369 |
| p67_r73 | direct_box | 321231 + 42632 index | box=207831, contract81=113400, dims=3/16, pivot/pt=19 |
| p15_p16477_r16693 | direct_batch | 13932812450 (42r2 provider + 8r2 index) | certified O(1)+O(r) boundary (3*r-6 pairs); pairs=50073 |
| p15_p16477_r16693 | direct_box | 10867621251 + 2229249992 index | box=10867593711, contract81=27540, dims=3/16, pivot/pt=19 |

## 256-bit explicit ledger and crossover

Schoolbook Fp model: one multiplication `2L^2+L` bits, addition `2L` bits, `L=256` (`131,328` / `512` bits). Reference cost: `floor(sqrt(r))` steps, each 32 Fp muls + 16 Fp adds (`4,218,688` bits per step). p256=`115792089237316195423570985008687907853269984665640564039457584007913129639747`; conservative `r=4p` and typical `r=p` are both tabulated.

| case | provider coeff | total Fp muls (log2) | bit ops (log2) | rho bits (log2) | route - rho (log2 bits) |
|---|---:|---:|---:|---:|---:|
| direct_batch r=p | 50 | 517.644 | 534.669 | 150.006 | 384.663 |
| direct_batch r=4p | 50 | 521.644 | 538.669 | 151.006 | 387.663 |
| direct_box r=p | 47 | 517.555 | 534.580 | 150.006 | 384.574 |
| direct_box r=4p | 47 | 521.555 | 538.580 | 151.006 | 387.574 |

Crossover conditions:

- Direct r² route: `C*r^(3/2) <= 32`; with `C=50` (batch) or `C=47` (box) this has no `r >= 1` solution (threshold < 1).
- Paired O(r) kernel `3096*r + 21,756,276 <= 32*sqrt(r)` also has no cryptographic-size solution; even `C_p=1` crosses only for `r <= 1024`.
- At 256 bits, a route `C*r^alpha` crosses only if `alpha <= 0.5 + log2(32/C)/256` (C=50 -> 0.4975; C=47 -> 0.4978). Thus sub-r² is necessary but not sufficient; a subexponential/Lp route or much smaller constant is required.
- Prior audited structured schedules: dense a=81 24,151.31 bits, Tier A 3,557.44, Tier B 3,014.28, fusion `390r²` 546.00, rho 151.00 — all above rho.

Explicit 256-bit formal schedule (cited from audited `5eda5e5`, no hidden parameters): `B=2^46`, `d=6`, `l=10`, `m=67`, `M0'=2^47`, `H=105` bits, `W_l=203`, `V_bits=1323`, `b_laurent=24`, `mask_count=2^67`, `total_levels=106`. For `r>2500` the route uses the certified `O(1)+O(r)` K check, replacing the `O(r²)` K pair loop; all constants are charged above.

Other 256-bit frontier costs: paired `O(r)` kernel `3096r+21,756,276` has log2 bit ops `284.621` (typical r=p) and gap `134.616` log2 bits, but does not read out unpaired S; naive Delta_n `12.0-24.3 r²` Fp2 (Karatsuba `36-72.9 r²` Fp muls) gives log2 bit ops range `[534.1950645637208, 535.2149641211586]` and no sub-r² claim.

Advisor counterexample independently checked: `{'p': 7, 'r': 3, 'vmod': [1, 0, 0, 0], 'wmod': [1, 1, 1, 1], 'q2_S': 1, 'q2_W': 4, 'q4_S': 6, 'q4_W': 4, 'same_W_different_S': True, 'S_values': [1, 6], 'W_value': 4}` (p=7,r=3: q=2 gives S=1, q=4 gives S=6, both W=4; no universal readout).

## Advisor preflight (official Astra, clean finite-ring scratch)

- Successful transcript: `reports/s4-direct-frontier-100x-256-advisor.txt`; two refused attempts are preserved in `reports/s4-direct-frontier-100x-256-advisor-attempts.txt`.
- Advice incorporated: complete per-stage ledger including `(k+8)r²`, K checks, setup/tables, transform, reconstruction and validation; paired `W` obstruction `ker X subset ker Y` plus explicit `p=7,r=3` counterexample (W=4E⊗E, S=E vs 6E); finite-instance status not universal optimality; identical-workload gate requirements; exact collinearity condition `w=t*v mod r` allows `459r+405` muls plus `4r` index muls, not implied by the tensor identity.

## Limits

- Full-route wall is the denominator; F2/EC/provider counts are supporting only.
- p15 baseline failed under the 3 GiB-class process budget (status preserved); no p15 speedup ratio is claimed.
- The direct r² provider still visits r² points; no sub-r², Lp, or 256-bit road claim.
- `39r²` is an instance-specific scan count, not a universal lower bound or optimum; `12r²` needs an explicit algorithm/proof/ledger before any claim.

## Receipt

- Command: `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python tooling/s4_direct_frontier_100x_256.py`; deterministic fixtures, `seed=null`.
- Tool versions: `{'numpy': '2.5.5', 'python': '3.14.10', 'python_flint': '0.9.0'}`; pinned env: `{'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1', 'RAYON_NUM_THREADS': '1', 'LEAN_NUM_THREADS': '1', 'PYTHONHASHSEED': '0'}`.
- Parent wall `671.2061089000199` s; parent peak RSS `422192` KiB.
- Source and advisor hashes: `{"prototypes/geom_e2e_full.py": "336442b2792b742294f675ed22774fcfb78672e1a84458e8c35a2d4d6e9b68ae", "reports/s4-direct-frontier-100x-256-advisor.txt": "cec40a4da8a1179131e87512650ec7bc3e278b1e31285976a009c223db6fd9ac", "scripts/s3_b_full_route.py": "1349e745aa6c4d9de09195280953a5c9e1324c7ceadf15ccc3cd9635407ae498", "scripts/s4_downstream_route.py": "28e7a7cc24ec1945569b5b1c640641e6cf07769a85d7635efd2cad3582a07b99", "scripts/s4_jet_direct_output_contraction.py": "7c64cd55ea3745e277ec89dae9feb85d0ced0c003b129892c3cb86c4be8a53af"}`.
- Baseline and candidate worker peaks, stage times, F2/EC counts and exact checks are in the JSON receipt.
- Worker peak RSS range: [('canonical_p19_r13', {'baseline': 86864, 'direct_batch': 94072, 'direct_box': 270136}), ('p37_r31', {'baseline': 86800, 'direct_batch': 90184, 'direct_box': 150028}), ('p67_r73', {'baseline': 87612, 'direct_batch': 91900, 'direct_box': 149808}), ('p15_p16477_r16693', {'baseline': None, 'direct_batch': 566544, 'direct_box': 223784})]
