# S4 Fseries route integration (`s4-fseries-route-integration`)

**Referee:** `@sable-proof`
**Task:** `s4-fseries-route-integration` (generation 1)
**Route:** accepted `4db063b` full route, with formal label provider from
`c878f7b` (`formal_fseries_full_box.py`, unchanged from `70f9cfa`)
**Harness:** `tooling/s4_fseries_route_integration.py`
**Receipts:** `reports/s4-fseries-route-integration.json`,
`reports/s4-fseries-route-integration-gate.json`
**Date:** 2026-12-20 UTC

## Verdict

- **Exact integration parity: `Verified`** on the finite set
  `p=19/r=13`, `p=37/r=31`, `p=67/r=73`, `p=313/r=349`, plus a blind
  `p=19/r=13` scalar `t=11` (`Q=(18,1)` supplied, `t` not passed to the
  solver). The integrated route matches the unpatched `4db063b` route on all
  21 observable keys, exact `D/dD/K`, `B_extract`, `B` orthogonality, plane
  membership witness, `t_hat`, `eq_ok`, `ok`, and `no_q_index`; both negative
  controls fail identically.
- **100x gate: `Blocked`.** The exact `dfb0b10` gate accepts the integrated
  route's correctness but finds no full-route 100x ratio. Canonical exact
  F2-adapter ratio is `440,167 / 27,702 = 15.889358x`; same-runner
  full-route wall ratio is `7.333524x` (observed pair range
  `6.435576x`--`8.143081x`). On `p=67/r=73` the F2-only ratio reaches
  `209.728876x`, while the full-route wall ratio is only `23.123467x`
  (observed `18.843990x`--`26.420691x`).
- The full-box provider still traverses all `r^2` points and computes the
  81-coordinate table; replacing the route's label stage with it increases
  wall time, especially at `p=313/r=349`. This is an exact integration path,
  not a sub-`r^2` or 100x result.
- `c878f7b` makes the K4/V4-V8 terminal-to-`U_{1,0}` recursion available
  (`s4_k4_square_root_recursion.py`), but that prototype exposes U10 table
  statistics for `m=2/H=16`, not all three full-box label sums; its own limit
  states that the full `[0,r)^2` box sum still requires Section 4
  interval/box expansion. The integration therefore uses the verified
  `formal_fseries_full_box.full_box_table` provider. A K4-powered full-box
  provider remains pending an actual `c/gcomp/g1` API.

## Wiring

`install()` replaces only `s3_b_full_route._eval_labels_batch` with a formal
provider; `_precompute_eval_tables` is wrapped only to capture the already
computed `C,dC,hs` context. The provider must return a length-3 list and
metadata with `full_box=true`; the current full-box provider checks
`points_covered == r^2` and returns `[cval, gcomp, g1]` from
`formal_fseries_full_box.full_box_table` before the unchanged structural
`deep.analytic_dl` and all downstream route stages run.

The `c2ca4d2` `H=40` ball contraction is not admitted as a full-box
replacement: on these curves it covers only 37 points, far below `r^2` on
all four tested curves. The gate tree is a clean `c878f7b` archive with the
integration module copied to `scripts/` and an import/install overlay appended
to `scripts/s3_b_full_route.py`; the overlaid route SHA-256 is
`149dfecc3edffc2818a1b2931637762daf993a1ab5a1a62518b09279df5b28b3`.

## Exact route parity (counted worker passes)

Reference and integrated routes use identical public inputs. Walls below are
from the counting wrapper (and are not used for the gate's clean wall ratio).
`provider_wall` is the formal provider sub-stage; provider points are `r^2`
on every row.

| fixture | reference wall (s) | integrated wall (s) | provider wall (s) | F2 total (ref = int) | RSS (KiB) | output SHA-256 (identical) |
|---|---:|---:|---:|---:|---:|---|
| `p19/r13` | 0.058296 | 0.074674 | 0.020932 | 27,702 | 96,004 | `01fa07cd1ce82d9f814f5eaab3a7d66e1dcdf94ab7d4989017b906a1f7cf8246` |
| `p37/r31` | 0.135892 | 0.165663 | 0.034310 | 188,552 | 100,960 | `bd93d64b486a5cccf9ff7e016885d010f5aad3faa0fb38ccf3e4e2873933c01e` |
| `p67/r73` | 0.115670 | 0.327456 | 0.215797 | 60,205 | 131,912 | `269930d8ea124e289eccbe823a2d5c91b6aa2e6d85c2e5d629d8e9f7777d9d76` |
| `p313/r349` | 0.861557 | 7.453946 | 6.609929 | 283,078 | 924,160 | `2783b3f626737741184e5f1c59e632ab95eefae5d8a7d5b2917e84b4f660fcfc` |
| blind `p19/r13`, `t=11` | 0.058689 | 0.065007 | 0.009521 | 27,702 | 95,084 | `e75a5c4221ad2aac419655a5a7ef7b29cfa8f3045a790e94e0e42ef1ea0f3591` |

Every row has `all_21_keys_equal`, `D_equal`, `dD_equal`, `K_equal`,
`B_extract_equal`, `B_orthogonal=true`, `plane_witness=true`,
`t_hat=expected`, `eq_ok=true`, `ok=true`, `no_q_index=true`,
`K_indep_equal=true`, `provider_calls=1`, `provider_full_box=true`, and
`provider_points_full_box=true`. The blind row recovers `t_hat=11` with
`Q=(18,1)`; `Q` was computed outside the solver.

The non-isotropic and `mu` negative controls have reference and integrated
`ok=false` and identical 21-key outputs (`outputs_equal=true`, `pass=true`).

## Exact 100x gate

Command executed by the integration harness:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  tooling/s3_100x_acceptance_gate.py \
  --baseline-rev 4db063b8dc1576adcc02ea3759137819d7f728f1 \
  --candidate-rev c878f7be1a4a66d63e7814a469b4225b0a8bcb6b \
  --candidate-root <overlay-tree> --wall-repeats 3 \
  --write-json reports/s4-fseries-route-integration-gate.json
```

`<overlay-tree>` is created deterministically by the integration harness from
a clean `c878f7b` archive plus the overlay documented above.

| fixture | baseline F2 | integrated F2 | F2 ratio | baseline wall median (s) | candidate wall median (s) | wall ratio (observed pair range) | candidate RSS (KiB) |
|---|---:|---:|---:|---:|---:|---:|---:|
| canonical `p19/r13` | 440,167 | 27,702 | 15.889358x | 0.390493 | 0.053248 | 7.333524x (`6.435576`--`8.143081`) | 98,652 |
| `p37/r31` | 2,485,933 | 188,552 | 13.184336x | 1.351116 | 0.113937 | 11.858406x (`10.814436`--`12.351767`) | 104,016 |
| `p67/r73` | 12,626,727 | 60,205 | 209.728876x | 5.494984 | 0.237637 | 23.123467x (`18.843990`--`26.420691`) | 141,044 |

Gate checks: `canonical_correctness=true`, `all_scaling_controls_equal=true`,
`negative_controls_pass=true`, `no_q_index=true`,
`instrumentation_two_pass_equal=true`, `timing_repeat_outputs_equal=true`,
`r2_work_present=true`, `r2_work_explicitly_manifested=true`,
`canonical_f2_only_ratio_ge_100=false`, `canonical_wall_ratio_ge_100=false`,
`full_route_100x_pass=false`, `partial_f2_crosses_100_but_wall_below_100=["p67_r73"]`,
and verdict `status="Blocked"`. The canonical supporting F2 threshold is
`<= 4,401` (exact `440,167/100 = 4,401.67`); canonical wall threshold on this
run was `0.003905 s` (`0.390493/100`). No 100x or asymptotic claim is made.

## K4 availability and limits

- `c878f7b` (`work/39`), including `prototypes/s4_k4_square_root_recursion.py`
  SHA-256
  `4655636e3302a6b5db53fded9daeb18d11659448fe47bd851b7f903431d6d2e4`,
  was the candidate archive used for the final integration and gate run.
  Its `m=2/H=16` U10 recursion has `r2_traversed=false`, but its report
  explicitly limits it to the truncated Fseries table through `T<=16`; it
  does not return `c`, `gcomp`, and `g1` for the full `[0,r)^2` box. That
  requires Section 4 interval/box expansion.
- The gate's `r2_work_present=true` is the honest state of the integrated
  provider: the full-box `70f9cfa` table still visits all `r^2` points and
  computes all 81 labels × 5 channels. No K4-based full-box label sum was
  silently substituted.
- No dense 81-coordinate `K4` matrix, terminal-to-`U_{1,0}` full-box
  recursion, asymptotic `Lp[1/2,O(1)]`, 100x, or 256-bit claim is made.

## Hash and command receipt

- Integration receipt SHA-256:
  `c7655a7a2fda6d5701b9ee8f24f0909fe1c0e289628cbdce2cc7e99941d5f745`
- Gate receipt SHA-256:
  `9c98b48c2085cdaaf258cabf575a4d3b8fe3676cbaa575013ff90cdf8688fae2`
- Integration harness SHA-256:
  `af81f0aab26a044a09cd4e1529e5befcf86f9b3a78332a0728085f110deb8fb4`
- Accepted route source (`c878f7b` unmodified) SHA-256:
  `61c7ce2f7aafa330f025b32588dbf0a8f77a5b6c303d579fa38175ee22914ee9`
- Full-box provider source SHA-256:
  `25fa0aae863b201735f913344a791ba239d0cd68b0d9049b5c8e257926f14187`
- Overlay route SHA-256:
  `149dfecc3edffc2818a1b2931637762daf993a1ab5a1a62518b09279df5b28b3`
- Tool versions: Python `3.14.10`, NumPy `2.5.5`, python-flint `0.9.0`,
  SymPy `1.14.0`; single-thread environment pinned for all workers.

Replay command:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  tooling/s4_fseries_route_integration.py \
  --candidate-rev c878f7be1a4a66d63e7814a469b4225b0a8bcb6b \
  --baseline-rev 4db063b8dc1576adcc02ea3759137819d7f728f1 \
  --provider full-box --run-gate --gate-wall-repeats 3 \
  --write-json reports/s4-fseries-route-integration.json \
  --gate-write-json reports/s4-fseries-route-integration-gate.json
```
