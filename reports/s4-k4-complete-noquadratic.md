# S4 K4 complete no-hidden-`r^2`/`p^2` provider and 15-bit route

**Worker:** `@brine-loom`
**Task:** `s4-k4-complete-noquadratic` (generation 1)
**Code commit:** `598fd6ca802206037c13f73e1edc50475485ee1b` (`work/brine-s4-formal`)
**Receipt:** `reports/s4-k4-complete-noquadratic.json`
**Date:** 2026-12-20 UTC

## Verdict

`Verified` finite exact provider and integrated route results:

1. `full_box_provider` now defaults to periodic frames, E[3]-point `norm_W`
   recovery (no `p^2` setup), and streaming inversion-orbit batches with no
   `r^2` weight dictionary and no `meshgrid` arrays.  Its returned
   `D_total` (81 value entries) and `dD_totals` (4 x 81 derivatives) match
   the accepted `4db063b` route exactly on `p19/r13`, `p37/r31`,
   `p67/r73`, and `p313/r349`; `c/gcomp/g1/alpha/beta` and the analytic
   structural reconstruction also match.
2. `route_label_provider` evaluates only the three public route plane
   labels (`c`, `gcomp`, `g1`) over inversion representatives and
   reconstructs exact `D/dD` with `deep.analytic_dl`.  It matches the
   accepted route exactly on the same four curves.
3. The exact `4db063b` route with `_eval_labels_batch` replaced by the
   inversion-orbit provider passes all route invariants and `[t_hat]P=Q`
   on the four curves and on the 15-bit curve `p=16477/r=16693`.
   Counters for `cf.inner_inverse`, original `base.norm_W`,
   `base.find_E3_points`, and `full_box_table` fallback are all zero.
   The accepted K certificate (`637cdc0` logic, used for `r>2500`) removes
   the large-`r` O(`r^2`) `_fast_k_assertions` scan.
4. Exact 15-bit recovery on `p=16477, r=16693`:
   `t_hat=7`, `[t_hat]P=Q`, `no_q_index=true`, zeros/simple/multi
   `65/32/33`, `ratio_groups=4`, `rank_To=16`, K rank/rows `323/328`,
   `K_certificate=true`, boundary derivative pairs `6` with zero bad pairs,
   route wall `105.54 s`, peak RSS `402,528 KiB` (within 1200 s / 4 GiB).

The inversion contraction is still an explicit **Theta(`r^2`)** orbit
evaluation, not a sub-`r^2` K4/Fseries recurrence over the full box.
At `p=16477/r=16693`, it processes `(r^2+1)/2 = 139,328,125` orbits and
`6` selected label evaluations per orbit (`835,968,747` tensor terms =
`3 r^2`).  The exact removal is of hidden full-`r^2` weight/meshgrid setup,
`p^2` `norm_W`, full `81 x 5` plane evaluation on the route, and the old
large-`r` K assertion scan.  No sub-`r^2`, `Lp`, 100x, or 256-bit claim.

## Exact checks

### Direct 81 x 5 full provider (`full_box_provider`)

| curve | `r^2` | orbits/support | terms (`81 x 5 x orbits`) | exact 81x5 vs `4db063b` | wall (s) |
|---|---:|---:|---:|---|---:|
| canonical `p19/r13` | 169 | 85 | 34,425 | true | 0.0097 |
| `p37/r31` | 961 | 481 | 194,805 | true | 0.0203 |
| `p67/r73` | 5,329 | 2,665 | 1,079,325 | true | 0.0830 |
| `p313/r349` | 121,801 | 60,901 | 24,664,905 | true | 2.3005 |

All four rows have `analytic_dl_equal=true`, zero `full_box_table` fallback,
`norm_w_source="e3_points"`, and `inversion_permutation=[0,2,1]`.
The full 81 x 5 path is a reference channel (not the route-selected path);
its term count is `405*(r^2+1)/2` and is not below `r^2`.

### Route-selected provider (`route_label_provider`)

| curve | orbits | selected tensor terms | exact `c/alpha/beta/D/dD` vs `4db063b` | provider wall (s) |
|---|---:|---:|---|---:|
| canonical `p19/r13` | 85 | 507 | true | 0.0050 |
| `p37/r31` | 481 | 2,883 | true | 0.0106 |
| `p67/r73` | 2,665 | 15,987 | true | 0.0108 |
| `p313/r349` | 60,901 | 365,403 | true | 0.0565 |

### Integrated exact route

| curve | route `ok/eq_ok` | `t_hat` | `[t_hat]P=Q` | `no_q_index` | K rank/rows | wall (s) | counters `inner_inverse/base_norm_W/base_find_E3/full_box_table` |
|---|---|---|---:|---|---:|---:|---|
| canonical `p19/r13` | true/true | 7 | true | true | 323/328 | 0.0472 | 0/0/0/0 |
| `p37/r31` | true/true | 12 | true | true | 323/328 | 0.0840 | 0/0/0/0 |
| `p67/r73` | true/true | 3 | true | true | 323/328 | 0.0850 | 0/0/0/0 |
| `p313/r349` | true/true | 17 | true | true | 323/328 | 0.6530 | 0/0/0/0 |
| 15-bit `p16477/r16693` | true/true | 7 | true | true | 323/328 | 105.54 | 0/0/0/0 |

Route negative controls on `p19/r13` both fail as required:
`negative_nonisotropic.ok=false` and `negative_mu.ok=false`, while their
`eq_ok` remains true.  The p15 search took `102.87 s` inside the provider
(`139,328,125` orbits, `835,968,747` terms) and `105.54 s` for the full
integrated route, with `peak RSS = 402,528 KiB`.

The K certificate path for `r>2500` is the accepted `637cdc0` construction:
328 exact rows in 324 unknowns, rank 323, K lies in the 1-D nullspace,
plus six deterministic boundary pairs (`K_bad_pairs=0`,
`derivative_bad_pairs=0`).  The literal `4db063b` route uses the quadratic
chunked `_fast_k_assertions` for large `r`; a 15-bit run without the
certificate was stopped after more than 600 s in that assertion stage.
For comparison, the previously accepted 15-bit stage profile `18550eb`
(`0fa546e`, K certificate present) reported route wall about `166.84 s`
and label sums `146.95 s` committed / `154.33 s` replay.  The new same-host
integrated route is `105.54 s`; this is a finite observation, not a
100x/asymptotic claim.

## What was eliminated and what remains

Eliminated from the default integrated path:

* `old._plane_label_setup` `p^2` search (`base.norm_W` calls: 0; E[3]
  points supply the same exact normalization).
* Full `r^2` `weights` dict and `np.meshgrid` arrays.
* `formal_fseries_full_box.full_box_table` fallback.
* 81 x 5 plane evaluation on the route path (route uses three selected
  labels and exact `analytic_dl` synthesis).
* Large-`r` `_fast_k_assertions` O(`r^2`) pair scan (replaced by the exact
  328-row K certificate for `r>2500`).

Remaining and explicitly unproved:

* The inversion-orbit enumeration is still Theta(`r^2`): `(r^2+1)/2`
  representatives.  Route-selected tensor work is `6` products per orbit
  (`3 r^2` total at p15), not sub-`r^2`.
* No K4/Fseries full-box recurrence was executed on the 15-bit curve;
  the direct full `81 x 5` provider was verified on `p<=313` only.
* No asymptotic `Lp[1/2,O(1)]`, 100x, or 256-bit claim.

## Replay and hashes

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  prototypes/s4_k4_complete_noquadratic_probe.py
```

Exit `0`; stdout SHA-256:
`3ff4510bccd77f904d1e9e81a547c99de301110ae330be6226379ac8b24a9c09`.
Python `3.14.10`, NumPy `2.5.5`, python-flint `0.9.0`; pinned single-thread
environment.  Peak RSS `402,528 KiB`; total probe wall `111.55 s`.

| file | SHA-256 |
|---|---|
| `prototypes/s4_k4_full_derivative_box.py` | `0153538a7669fb516874b5d421aa052e82e53ffc0d00322a17382a6c496f0d8e` |
| `prototypes/s4_k4_complete_noquadratic_probe.py` | `184846e074b7f42f80e0a0a8ce53bd12e35f6b46762a991a596076f54c5ece99` |
| `scripts/s3_b_full_route.py` | `be8645986fb135a13fa5a8536c4c8b540928fae54a9036ab181e135eebb4de43` |
| `reports/s4-k4-complete-noquadratic.json` | `472b06ad8c8326cb7b7e3448892fa3c7382ed84480740c2fb9de7c97b8a69528` |

Upstream snapshot `artifacts/clanker-vs-the-curve-upstream/` unchanged;
all six lines of `formal-results.txt` preserved.  No workflow ceremony,
no upstream push, no new probes folder.
