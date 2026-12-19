# S3 decisive randomized / unseen-curve gate (`s3-decisive-random-gate`)

**Status:** `Verified` finite gate for randomized previously unseen curves,
same-instance/same-accounting baseline vs structural on `r=31,37,73,139,283`
(15/15 exact, all 5 criteria pass in the finite range). **Supported, not
verified** for asymptotic scaling beyond a constant factor; no 256-bit,
cryptographic-size, or 100x claim.

## Operation model and seed

- Fresh curve parameters `(p,A,B,P)` and fresh scalar `t` (with `Q=[t]P`)
  generated outside the solvers from seed `20261220` (`SEED+r` per scale),
  with all rejections tallied (`curve_generation_tallies` in JSON).
- Both full-route solvers receive only `(p,A,B,P,Q,r)`:
  - baseline: `geom_e2e_full.solve_public` (`93d31dd`);
  - structural: `structural_probe.solve_structural(..., fit_beta=True)`;
  - scalable B: `scripts/s3_scalable_b.py:extract_B` (wren `92dafda`,
    public P-table, no Q search/q_index; HNF+exact Fraction LLL + Fincke-Pohst).
- One exact F2 adapter call (`mul/add/sub/inv/scale`) is one primary unit;
  identical wrapper counts both full routes. Wall includes Python/NumPy/FLINT
  internals; scalable-B and wall are recorded separately.
- Every instance verified by parent `[t_hat]P=Q`, `t_hat==t`,
  `exact_21_keys_equal`, and extract/parent equality.

## Unseen curves and scales

15 instances total (3 per scale), all prime-order `N=r`, `psi_3` split with
`>=4` Fp roots, `_frames_y` exists, and prior swarm fixtures excluded:

| r | r_bits | p values | fresh t values | all checks |
|---:|---:|---|---|---|
| 31 | 5 | 37,37,37 | 3,5,30 | 3/3 exact |
| 37 | 6 | 31,31,31 | 30,18,12 | 3/3 exact |
| 73 | 7 | 67,67,67 | 4,44,72 | 3/3 exact |
| 139 | 8 | 163,163,163 | 50,87,99 | 3/3 exact |
| 283 | 9 | 307,307,307 | 200,188,57 | 3/3 exact |

Full per-instance `p,A,B,P,Q,r,t,N`, counts, walls, and checks are in
`reports/s3-decisive-random-gate.json`.

## Same-task same-accounting totals (F2 wrapper)

All 15 instances have exact 21-key equality between baseline and structural
full route (`exact_21_keys_equal=true`), exact `t_hat==t`, and parent
`[t_hat]P=Q`; both negative mutations remain in the accepted route (not
re-run per instance here). Representative and full-range F2 ratios:

| r | instances | baseline F2 total (one row) | structural F2 total | baseline/structural ratio |
|---:|---:|---:|---:|---:|
| 31 | 3 | 2,502,827..2,511,575 | 280,219..288,967 | 8.69–8.93x |
| 37 | 3 | 3,259,359..3,380,373 | 149,988..271,002 | 12.47–21.73x |
| 73 | 3 | 12,758,393..12,799,541 | 611,518..652,666 | 19.61–20.86x |
| 139 | 3 | 46,226,839 | 1,620,501 | 28.526x |
| 283 | 3 | 190,679,331..190,679,979 | 6,674,946..6,675,594 | 28.564–28.566x |

The finite-range ratio increases from median `8.69x` at `r=31` to `28.56x`
at `r=283`; linear fit of ratio vs `log2(r)` has slope `5.533`, min `8.692`,
max `28.566`, `max/min=3.287`. This passes the finite scaling criterion, but
it is a finite small-order trend, not an asymptotic proof.

## Leakage audit

- **Full structural route:** `struct.solve_structural` still calls
  `deep.plane_lattice_basis` -> `point_table_fast`, which scans `P,2P,...`
  until public `Q`; on all 15 instances `point_table_q_index` equals the
  fresh secret `t` (verified in JSON `leakage_audit`). This is an explicit
  small-instance leakage/shortcut; baseline records no q_index.
- **Scalable-B route:** `s3_scalable_b.extract_B` builds the full public
  `P`-table (`r-1` EC additions, never stops on `Q`), forms plane generators
  by public linear combinations, and never searches `Q`; it uses exact O(1)
  two-coordinate plane membership witness. On all 15 rows
  `scalable_no_q_search=true`, `scalable_table_ec_adds_is_r_minus_1=true`,
  `orth_ok=true`, `q_in_plane=true`, and `extract_t_hat_eq_t=true`.
- No solver receives `t`; curve generation and `t` generation are outside
  the solvers; no smooth-order or exceptional-curve input is exposed beyond
  the declared prime-order `N=r` family (all curves in this gate have prime
  group order, so no smooth-order advantage is being claimed).

## Five gate criteria (JSON `gate_criteria`)

1. `1_randomized_unseen_curves=true` — seeded random curves, prior fixtures
   excluded, all rejections tallied (e.g., `order_not_r`, `psi3_roots_lt4`,
   `singular`).
2. `2_persistence_with_increasing_r=true` — 5 prime order scales
   `r=31,37,73,139,283`, 3 instances each, no failures.
3. `3_no_smooth_exceptional_or_secret_preprocessing_advantage=true` —
   declared prime-order family precondition, no hidden preprocessing in
   solvers, no smooth-order claim.
4. `4_same_task_same_accounting=true` — exact 21 keys and same F2 wrapper
   for baseline and structural on each instance.
5. `5_asymptotic_scaling_not_constant_factor_only=true (finite)` — F2 ratio
   grows 8.69x -> 28.56x over the finite range; asymptotic extrapolation is
   `Supported, not verified`.

## Limits

- finite `r=31..283`, `p` 31..307; 9-bit order,
  9-bit field); no 256-bit/asymptotic/cryptographic claim;
- curve family is filtered to prime order `N=r` and `psi_3` Fp splitting;
  this is a declared gate precondition, not hidden solver preprocessing;
- baseline and structural full routes include K/To/etale/21-key tasks;
  scalable-B is a separate extraction subroute (no full K/To/etale accounting
  in its 0.003–0.007 s wall);
- wall measurements are single-host process-dependent; exact F2 counts are
  reproducible;
- `recorded gate wall` `11m26s` (includes full baseline+structural+extract
  for all 15 instances), peak RSS `128,500 KiB`; budget 75 min / 3 GiB.

## Reproduce

```
source /home/majorplayer/Projects/owf-curve-setup/env.sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  scripts/s3_decisive_random_gate.py
```

Artifacts: `scripts/s3_decisive_random_gate.py`,
`reports/s3-decisive-random-gate.json`, `reports/s3-decisive-random-gate.md`,
plus accepted `scripts/s3_scalable_b.py` / `reports/s3_scalable_b.{json,md}`.
No upstream edits.
