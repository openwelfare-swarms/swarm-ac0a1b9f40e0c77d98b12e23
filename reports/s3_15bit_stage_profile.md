# 15-bit full-route stage profile (`s3-15bit-stage-profile`)

- **Status:** `Verified` finite per-stage timing/checks for canonical, `p=2053/r=2137`, and `p=16477/r=16693`; no 100x/asymptotic/256-bit claim.
- **Code/receipt:** `scripts/s3_15bit_stage_profile.py`, `reports/s3_15bit_stage_profile.json`.
- **Method:** stage timers wrap the exact route sequence at `0fa546e`/`s3_b_full_route.py`; all stage outputs retained and checks (`K_rank=323`, `K_rows=328`, `k_bad=0`, `k_der_bad=0`, `no_q_index`) pass on all three fixtures.
- **Measured stage wall (s):**
  | stage | canonical r=13 | p2053 r=2137 | p15 r=16693 |
  |---|---:|---:|---:|
  | label_sums | 0.0006 | 1.686 | **146.954** |
  | k_assert | 0.0025 | 4.822 | 1.667 |
  | k_solve | 0.0327 | 0.045 | 0.063 |
  | frames | 0.0001 | 0.042 | 0.310 |
  | b_extract | 0.0078 | 0.011 | 0.027 |
  | origin_O_r | 0.0019 | 0.319 | 2.443 |
  | eval_tables | 0.0001 | 0.008 | 0.095 |
  | other measured | 0.0011 | 0.0013 | 0.0004 |
  | profile sum | 0.047 | 6.933 | 151.559 |
  | total route (prior exact run) | ~1.1 | 8.18 | 166.84 |
- **Dominant stage:** at 15-bit, `label_sums` is `146.95 s` of `166.84 s` route wall (~88% including unmeasured residual; ~97% of the profile-stage sum). `k_assert` drops from `4.82 s` at `p2053` to `1.67 s` at `p15` because `r>2500` uses the exact 328-row/FLINT-rank-323 certificate plus O(r) derivative boundary check, not the `O(r^2)` pair loop.
- **Growth:** `label_sums` grows from 1.686 to 146.954 s as r grows 2137→16693 (ratio 87.2; empirical exponent ~2.16, consistent with `Theta(r^2)` work); `k_assert` is non-monotone between r=2137 full pair check and r=16693 certified O(r) path. All non-label stages at p15 are `<=2.44 s` each.
- **RSS:** profiler peak RSS canonical `90,380 KiB`, p2053 `356,584 KiB`, p15 `564,740 KiB` (route p15 earlier exact run `487,832 KiB`).
- **Residual/limits:** stage profile omits `To`/rank/recovery and Python verification residual (route wall minus profile sum `~15 s` at p15); finite host-dependent timings; public table remains `O(r)` and label sums remain `Theta(r^2)`. `p16/r33349` still >300 s; no 100x/asymptotic/256-bit claim.
