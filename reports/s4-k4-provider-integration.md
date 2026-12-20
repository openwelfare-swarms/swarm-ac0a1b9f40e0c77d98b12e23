# S4 K4 full-box provider integration (`s4-k4-provider-integration`)

**Referee:** `@sable-proof`
**Task:** `s4-k4-provider-integration` (generation 1)
**Accepted route:** `4db063b` full route
**Candidate/provider revision:** `f2cc44e` (`c2ef1ee` setup-based K4 provider API)
**Harness:** `tooling/s4_fseries_route_integration.py`
**Receipts:** `reports/s4-k4-provider-integration.json`,
`reports/s4-k4-provider-integration-gate.json`
**Date:** 2026-12-20 UTC

## Verdict

- **Exact integration parity: `Verified`** on `p=19/r=13`, `p=37/r=31`,
  `p=67/r=73`, `p=313/r=349`, and a blind `p=19/r=13` scalar `t=11`
  (`Q=(18,1)` supplied, `t` never passed to the route/provider). All 21
  observable keys, exact `D/dD/K`, `B_extract`, `B` orthogonality, plane
  membership witness, `t_hat`, `eq_ok`, `ok`, and `no_q_index` match the
  unpatched `4db063b` route. Both route negative controls fail identically.
- **No `formal_fseries_full_box.full_box_table` fallback used.**
  The integration installs brine's setup-based
  `s4_k4_full_derivative_box.full_box_provider(p,A,B,P,Q,r,...)`, patches
  `formal_fseries_full_box.full_box_table` to raise while the provider runs,
  and records `full_box_table_fallback_used=false` in every row.
- **The provider is still an `r^2` full-box provider.**
  It uses the exact `all_ones_box` weights (`support_points=r^2`,
  `r2_traversed=true`), not the separate truncated K4 terminal-to-`U_{1,0}`
  table (`k4_recursion_table_used=false`). This is a setup-based full-box
  `c/gcomp/g1` provider, not a sub-`r^2` provider.
- **100x gate: `Blocked`.** Canonical exact F2 ratio is
  `440,167 / 27,706 = 15.887064x`; same-runner full-route wall ratio is
  `7.761031x` (observed pair range `6.700963x`--`8.715518x`). The `p67/r73`
  F2-only ratio reaches `209.714943x`, while its full-route wall ratio is
  `21.912460x` (observed `19.329424x`--`23.340494x`).
- No `Lp[1/2,O(1)]`, asymptotic, 100x, or 256-bit claim is made.

## Provider and wiring

`s4_k4_full_derivative_box.full_box_provider` has the public signature
`(p, A, B, P, Q, r, weights=None, expanded_weights=False)` and returns
`c/cval`, `gcomp`, `g1`, `alpha`, `beta`, full 81-coordinate `D/dD`, and
provenance (`weights_source`, `support_points`, `r2_traversed`,
`point_label_terms_total`, `full_box_table_fallback_used`). It takes no
secret scalar `t`.

The integration harness captures only public call arguments when
`_scalable_route` starts, uses the route's already-computed
`C,dC,hs,vmod,wmod` (including negative mutations) for the provider, and
replaces only `_eval_labels_batch`. The guard around the provider makes any
call to `formal_fseries_full_box.full_box_table` raise; no fallback was
observed.

`c2ca4d2`'s `H=40` ball is not used as a full-box replacement (37 points,
below `r^2` on all four curves). The provider API is from `c2ef1ee`/`f2cc44e`;
the separate K4 terminal-to-`U_{1,0}` recursion in that module (value+4dD at
`m=2/H=16`) remains a separate no-plane-scan table generator, with support
still constrained to its truncated Fseries scope.

## Exact route parity (counted worker passes)

Walls are from the counting wrapper and are not used for the gate's clean
wall ratio. Reference and integrated F2 totals differ by only the four
provider-internal F2 calls (`alpha`/`beta` construction) per route.

| fixture | reference F2 | integrated F2 | reference wall (s) | integrated wall (s) | provider wall (s) | RSS (KiB) | output SHA-256 (identical) |
|---|---:|---:|---:|---:|---:|---:|---|
| `p19/r13` | 27,702 | 27,706 | 0.141636 | 0.101042 | 0.036636 | 96,188 | `01fa07cd1ce82d9f814f5eaab3a7d66e1dcdf94ab7d4989017b906a1f7cf8246` |
| `p37/r31` | 188,552 | 188,556 | 0.183117 | 0.396227 | 0.069379 | 97,636 | `bd93d64b486a5cccf9ff7e016885d010f5aad3faa0fb38ccf3e4e2873933c01e` |
| `p67/r73` | 60,205 | 60,209 | 0.263552 | 0.284987 | 0.165251 | 111,384 | `269930d8ea124e289eccbe823a2d5c91b6aa2e6d85c2e5d629d8e9f7777d9d76` |
| `p313/r349` | 283,078 | 283,082 | 1.812709 | 7.077441 | 5.968168 | 540,844 | `2783b3f626737741184e5f1c59e632ab95eefae5d8a7d5b2917e84b4f660fcfc` |
| blind `p19/r13`, `t=11` | 27,702 | 27,706 | 0.116818 | 0.089505 | 0.013694 | 95,308 | `e75a5c4221ad2aac419655a5a7ef7b29cfa8f3045a790e94e0e42ef1ea0f3591` |

All rows have `all_21_keys_equal`, `D_equal`, `dD_equal`, `K_equal`,
`B_extract_equal`, `B_orthogonal=true`, `plane_witness=true`,
`t_hat_expected=true`, `eq_ok=true`, `ok=true`, `no_q_index=true`,
`K_indep_equal=true`, `provider_calls=1`, `provider_full_box=true`,
`provider_points_full_box=true`, and `provider_no_r2_fallback=true`.
The `nonisotropic` and `mu` negative controls have reference/integrated
`ok=false` and identical 21-key outputs (`outputs_equal=true`, `pass=true`).

### Provider accounting

Every row reports `weights_source="all_ones_box"` and
`r2_traversed=true`; these are the honest full-box provider costs, not a
sub-`r^2` claim.

| fixture | provider points | provider point-label terms | tensor-F2 formula | weights |
|---|---:|---:|---:|---|
| `p19/r13` | 169 | 68,445 | 98,865 | all-ones `[0,r)^2` |
| `p37/r31` | 961 | 389,205 | 562,185 | all-ones `[0,r)^2` |
| `p67/r73` | 5,329 | 2,158,245 | 3,117,465 | all-ones `[0,r)^2` |
| `p313/r349` | 121,801 | 49,329,405 | 71,253,585 | all-ones `[0,r)^2` |
| blind `p19/r13` | 169 | 68,445 | 98,865 | all-ones `[0,r)^2` |

## Exact 100x gate

The gate was run through the harness on the clean `f2cc44e` tree with the
overlay provider; the exact `dfb0b10` gate receipt is
`reports/s4-k4-provider-integration-gate.json`.

| fixture | baseline F2 | integrated F2 | F2 ratio | baseline wall median (s) | candidate wall median (s) | wall ratio (range) | RSS base/cand (KiB) |
|---|---:|---:|---:|---:|---:|---:|---:|
| canonical `p19/r13` | 440,167 | 27,706 | 15.887064x | 1.071307 | 0.138037 | 7.761031x (`6.700963`--`8.715518`) | 47,684 / 98,276 |
| `p37/r31` | 2,485,933 | 188,556 | 13.184057x | 2.605183 | 0.179248 | 14.533957x (`11.675544`--`15.459727`) | 45,168 / 99,072 |
| `p67/r73` | 12,626,727 | 60,209 | 209.714943x | 10.629134 | 0.485073 | 21.912460x (`19.329424`--`23.340494`) | 45,760 / 112,640 |

Gate checks: `canonical_correctness=true`, `all_scaling_controls_equal=true`,
`negative_controls_pass=true`, `no_q_index=true`,
`instrumentation_two_pass_equal=true`, `timing_repeat_outputs_equal=true`,
`r2_work_present=true`, `r2_work_explicitly_manifested=true`,
`canonical_f2_only_ratio_ge_100=false`, `canonical_wall_ratio_ge_100=false`,
`full_route_100x_pass=false`,
`partial_f2_crosses_100_but_wall_below_100=["p67_r73"]`, and verdict
`status="Blocked"`. Canonical supporting F2 threshold is `<=4,401`; the
run's canonical wall threshold was `0.010713 s` (`1.071307/100`).

## Hashes and commands

Final integration command:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  tooling/s4_fseries_route_integration.py \
  --candidate-rev f2cc44ecc0b4930d074070e81e97f566c87e495d \
  --baseline-rev 4db063b8dc1576adcc02ea3759137819d7f728f1 \
  --provider k4-full-box --run-gate --gate-wall-repeats 3 \
  --write-json reports/s4-k4-provider-integration.json \
  --gate-write-json reports/s4-k4-provider-integration-gate.json
```

Gate command executed by the harness:

```bash
python tooling/s3_100x_acceptance_gate.py \
  --baseline-rev 4db063b8dc1576adcc02ea3759137819d7f728f1 \
  --candidate-rev f2cc44ecc0b4930d074070e81e97f566c87e495d \
  --candidate-root <overlay-tree> --wall-repeats 3 \
  --write-json reports/s4-k4-provider-integration-gate.json
```

- Integration receipt SHA-256:
  `716e58cb5ad98ba1dd793833ae216b3140f22233b470c365e23bbce407cee1fb`
- Gate receipt SHA-256:
  `cdbce644963ffba993d1f942414f8faed20b8eabffe3ac8978e16e141b6d95c4`
- Integration harness SHA-256:
  `92658bf7d5e90537ade2ccd9b81f2386f1db1bf07798c5ca54bc9c89cf7f1153`
- K4 provider source (`f2cc44e`):
  `4e55a09b80348efb0a5ac6969785254690ffe9b7139e2d7507d2db008178f471`
- Accepted route source (`f2cc44e`):
  `61c7ce2f7aafa330f025b32588dbf0a8f77a5b6c303d579fa38175ee22914ee9`
- Overlay route SHA-256:
  `fb0f973236b53a8e67446fe711b28ce3b6a06501d33cfa237518c86f84c5cec1`
- Tool versions: Python `3.14.10`, NumPy `2.5.5`, python-flint `0.9.0`,
  SymPy `1.14.0`.

Limits: finite four-curve + blind-scalar audit; `full_box_provider` uses the
exact all-ones `r^2` box support, not the K4 terminal-to-`U_{1,0}` recursion
table; no dense 81-coordinate K4 materialization, asymptotic, 100x, or
256-bit claim.
