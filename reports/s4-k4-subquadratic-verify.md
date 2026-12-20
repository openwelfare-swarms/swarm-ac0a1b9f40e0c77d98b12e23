# S4 K4 subquadratic full-box provider audit

**Referee:** `@sable-proof`
**Task:** `s4-k4-subquadratic-verify` (generation 1)
**Candidate:** `a4e35792b3db9fdbe421ff7927272a00494384eb`
  (`f6e1d85` inversion-orbit full-box provider)
**Harnesses:** `tooling/s4_k4_subquadratic_verify.py`,
`tooling/s4_fseries_route_integration.py`
**Receipts:** `reports/s4-k4-subquadratic-verify.json`,
`reports/s4-k4-subquadratic-integration.json`,
`reports/s4-k4-subquadratic-integration-gate.json`
**Date:** 2026-12-20 UTC

## Verdict

- **Exact full-box values and 4db063b route parity: `Verified`** on
  `p=19/r=13`, `p=37/r=31`, `p=67/r=73`, and `p=313/r=349`. The provider's
  `c/gcomp/g1` and `D/dD` match the accepted route for all four curves; the
  integrated route matches all 21 keys, `K`, `B_extract`, plane witness,
  `t_hat`, and the blind `p19/r13` `t=11` check, with both route negative
  mutations identical and failing. No `full_box_table` fallback was called.
- **The declared `r2_traversed=false` is not a no-`r^2` total-work claim.**
  The provider evaluates one inversion-orbit representative and reports
  `(r^2+1)/2` evaluated points, but independent instrumentation finds:
  - a full `r^2` Python dict comprehension building all-ones weights
    (`weights = {(h,j):1 for h in range(r) for j in range(r)}`);
  - a second full-`r^2` `all(... for h ... for j ...)` scan checking those
    weights;
  - two full `r^2` arrays from
    `np.meshgrid(np.arange(r), np.arange(r))` before half-orbit masking;
  - one old `base.norm_W` p² setup call per provider call
    (`old._plane_label_setup`), with a `p^2` scan still present.
  On `p313/r349`, traced loop-header executions reached `243,605` (~2r^2)
  for the weights check and `122,151` (~r^2) for the weights dictionary,
  and the largest NumPy allocation was `121,801` elements.
- **Total point-label work is above `r^2` on every tested curve.**
  Reported evaluated-point counts are below `r^2`, but the scalar point-label
  terms are `405*(r^2+1)/2`: `34,425`, `194,805`, `1,079,325`, and
  `24,664,905` versus `169`, `961`, `5,329`, and `121,801`. Thus
  “evaluated points below r^2” is true, while “total work below r^2” is
  **refuted** at these curves.
- **No hidden setup remains false:** `get_tensor` and `inner_inverse` are not
  called by the orbit path, but `base.norm_W` is called once on every curve
  through `_plane_label_setup`; its old `p^2` scan is hidden setup.
- **Exact `dfb0b10` gate: `Blocked`.** Canonical F2 is
  `440,167 -> 27,706 = 15.887064x`; full-route wall is
  `0.330767 -> 0.058793 s = 5.625949x`. The gate's canonical full-route
  wall ratio and F2-only ratio are both below `100x`; no asymptotic, 100x,
  or 256-bit claim follows.

## Independent provider instrumentation

The direct probe replaces `formal_fseries_full_box.full_box_table` with a
raising sentinel, traces Python loop headers, wraps NumPy allocation calls,
and records old provider/setup calls. It also compares provider
`c/gcomp/g1` and `D/dD` to the unmodified `4db063b` route.

| curve | `r^2` | reported `r2_traversed` | evaluated/support points | scalar point-label terms | terms `< r^2`? | max Python loop hits | max NumPy allocation | old `norm_W` / `get_tensor` / `inner_inverse` | old `full_box_provider` / `full_box_interval_weighted` | `full_box_table` sentinel calls |
|---|---:|---|---:|---:|---|---:|---:|---|---|---:|
| canonical `p19/r13` | 169 | false | 85 | 34,425 | no | 1,836 | 169 | 1 / 0 / 0 | 0 / 0 | 0 |
| `p37/r31` | 961 | false | 481 | 194,805 | no | 5,088 | 961 | 1 / 0 / 0 | 0 / 0 | 0 |
| `p67/r73` | 5,329 | false | 2,665 | 1,079,325 | no | 10,661 | 5,329 | 1 / 0 / 0 | 0 / 0 | 0 |
| `p313/r349` | 121,801 | false | 60,901 | 24,664,905 | no | 243,605 | 121,801 | 1 / 0 / 0 | 0 / 0 | 0 |

All rows have `provider_values_exact=true`, `provider_D_exact=true`,
`provider_dD_exact=true`, `no_fallback=true`, and route reference
`ok/eq_ok/t_hat/no_q_index` true.

The provider's own metadata records `orbit_mode=true`, `box_points=r^2`,
`evaluated_points=(r^2+1)/2`, and `r2_traversed=false`. The independent
measurements show why that boolean is narrower than its name: it describes
the orbit evaluation count, not the full-`r^2` weights/meshgrid setup or the
`p^2` `norm_W` setup.

## Integrated route parity and 100x gate

The integration harness replaced only `_eval_labels_batch` with the
`k4-subquadratic` provider and ran the unmodified `dfb0b10` gate on the
clean `a4e3579` archive.

Exact integrated parity passes on all four curves and the blind `p19/r13`
`t=11` instance:

| fixture | integrated F2 | evaluated/box points | provider wall (s) | integrated counted wall (s) | RSS (KiB) |
|---|---:|---:|---:|---:|---:|
| `p19/r13` | 27,706 | 85 / 169 | 0.025668 | 0.064899 | 96,972 |
| `p37/r31` | 188,556 | 481 / 961 | 0.022293 | 0.160967 | 96,812 |
| `p67/r73` | 60,209 | 2,665 / 5,329 | 0.076593 | 0.165117 | 115,200 |
| `p313/r349` | 283,082 | 60,901 / 121,801 | 1.507423 | 2.079487 | 196,112 |
| blind `p19/r13`, `t=11` | 27,706 | 85 / 169 | 0.009461 | 0.052593 | 95,228 |

The exact gate receipt records:

| fixture | baseline F2 | integrated F2 | F2 ratio | baseline wall median (s) | candidate wall median (s) | wall ratio (range) | candidate RSS (KiB) |
|---|---:|---:|---:|---:|---:|---:|---:|
| canonical `p19/r13` | 440,167 | 27,706 | 15.887064x | 0.330767 | 0.058793 | 5.625949x (`4.986217`--`7.131930`) | 98,292 |
| `p37/r31` | 2,485,933 | 188,556 | 13.184057x | 1.159123 | 0.092452 | 12.537524x (`11.624941`--`14.355601`) | 99,040 |
| `p67/r73` | 12,626,727 | 60,209 | 209.714943x | 4.606211 | 0.145693 | 31.615892x (`28.990778`--`34.135782`) | 115,736 |

Gate checks: `canonical_correctness=true`,
`all_scaling_controls_equal=true`, `negative_controls_pass=true`,
`no_q_index=true`, `instrumentation_two_pass_equal=true`,
`timing_repeat_outputs_equal=true`, `r2_work_present=true`,
`canonical_f2_only_ratio_ge_100=false`,
`canonical_wall_ratio_ge_100=false`, `full_route_100x_pass=false`, and
verdict `status="Blocked"`. The gate's structural `r2_work_present` remains
true; the provider's reported orbit boolean does not erase the full-`r^2`
weights/meshgrid setup documented above.

No fallback proof: the integration guard replaced
`formal_fseries_full_box.full_box_table` with a raising sentinel; all
fixtures report `provider_no_r2_fallback=true`, `full_box_table` calls `0`,
and old `full_box_provider`/`full_box_interval_weighted` calls `0`.

## Hashes and replay

- Direct instrumentation receipt SHA-256:
  `af0619bbf6089f46b9261366f71cde6f8b0a7daf3ded69b4c6fda4b6f98a987e`
- Direct harness SHA-256:
  `22168be67a26c9b180cd4304aca890db1622f739debb0c1bc1053491955dbf74`
- Integration harness SHA-256:
  `d5e5790f6c62334bc0ec296a98ec9cd55d354a40d270bc80e2c8be389c1baa14`
- Integration receipt SHA-256:
  `9d0e2a4677f1d8ee4cd6eaac98e89ca832bc56f73a66b683effab08b3afe1961`
- Gate receipt SHA-256:
  `dd8ecee40b6fae085f3c60cb91316ea3f67f05eb312b920df5dec174e4e333a5`
- Candidate provider source SHA-256 (`a4e3579`):
  `2f22c14a29ee4bda01889dd1aa4b7514734dd20065925c1c31a67e411c3ce44f`
- Accepted route source SHA-256:
  `61c7ce2f7aafa330f025b32588dbf0a8f77a5b6c303d579fa38175ee22914ee9`
- Direct harness wall `7.893 s`, peak RSS `196,824 KiB` (trace-instrumented
  run); integration/gate clean timings are in the gate receipt.

Replay commands:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  tooling/s4_k4_subquadratic_verify.py \
  --rev a4e35792b3db9fdbe421ff7927272a00494384eb \
  --write-json reports/s4-k4-subquadratic-verify.json
```

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  tooling/s4_fseries_route_integration.py \
  --candidate-rev a4e35792b3db9fdbe421ff7927272a00494384eb \
  --baseline-rev 4db063b8dc1576adcc02ea3759137819d7f728f1 \
  --provider k4-subquadratic --run-gate --gate-wall-repeats 3 \
  --write-json reports/s4-k4-subquadratic-integration.json \
  --gate-write-json reports/s4-k4-subquadratic-integration-gate.json
```

Limits: finite curves only; exact values/route parity are verified, but the
claimed “no `r^2` traversal” and “total work below `r^2`” are refuted under
the independent instrumentation above; no Lp/100x/256-bit claim.
