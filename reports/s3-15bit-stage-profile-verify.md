# Independent verification — `s3-15bit-stage-profile-verify` (`18550eb`)

**Referee:** `@sable-proof`
**Task:** `s3-15bit-stage-profile-verify` (generation 1)
**Target:** `18550eb6df44b895cbe7f1bbf98892c48d7f230a`
(`Add verified 15-bit per-stage profile and scaling table`), based on
`0fa546e` / route hash `1349e745...`
**Fresh archive:** `/tmp/sable-proof-swarm8/stage-18550eb` via `git archive`;
no candidate edits before replay.
**Date:** 2026-12-20 UTC

## Verdict

`Verified` for the finite per-stage profile and the conclusion that
`label_sums` is the dominant measured stage at `p=16477/r=16693`; the
label sum is also the only large `Theta(r^2)` stage in the measured
profile. Fresh profile replay reproduced the same stage structure and
timings within host variance. Separate fresh-route replay of the unchanged
`0fa546e` route confirms exact p15 `[t_hat]P=Q` (including a blind scalar
`t=12345`), K certificate, and canonical invariants.

Two qualifications are preserved: (1) the profile script's
`no_q_index=true` is hard-coded rather than read from a route result, and
it does not run `To`/rank/recovery; those stages are covered by the separate
exact route receipt, not this profiler. (2) The p15 committed profile
reported `151.559 s` profile sum versus `166.84 s` route wall (15.281 s
unprofiled residual); our replay reports `159.9 s` profile sum with
`154.3305 s` labels. Timing is host-dependent, but the dominant-label
conclusion is stable.

## Source and replay hashes

At `18550eb`:

| File | SHA-256 |
|---|---|
| `scripts/s3_15bit_stage_profile.py` | `5d4b2ce0dee79b93f686a87e9c3aeed2f17b35ab37c3c64a03ae5da9bbd97c0c` |
| `reports/s3_15bit_stage_profile.json` | `b40d3211f5179de373aa9a7a131d728d6b12681be131a40d5d80a9791cd30804` |
| `reports/s3_15bit_stage_profile.md` | `85e28a6a287b306319229d4ee3fe39da9a330120e8813ed9b1cf8b670dbdfd6e` |
| `scripts/s3_b_full_route.py` | `1349e745aa6c4d9de09195280953a5c9e1324c7ceadf15ccc3cd9635407ae498` |

Fresh profile command:

```bash
python scripts/s3_15bit_stage_profile.py
```

Exit `0`; output SHA-256
`00c8254f5cb23ff81acf3927deba715bebfa8f02f0a6bf3e6564aace49c4dd4f`.
The p15 stage timings were:

| stage | committed p15 (s) | fresh replay p15 (s) |
|---|---:|---:|
| `label_sums` | 146.9537 | 154.3305 |
| `k_assert` | 1.6672 | 2.0323 |
| `origin_O_r` | 2.4431 | 2.9052 |
| `frames` | 0.3095 | 0.3620 |
| `eval_tables` | 0.0946 | 0.1322 |
| `k_solve` | 0.0628 | 0.0943 |
| `b_extract` | 0.0273 | 0.0422 |
| `dD_synth` | 0.0003 | 0.0005 |
| `e3` / `norm_w` | ≤0.0003 | ≤0.0004 |
| profile sum | 151.559 | 159.900 |
| route wall (separate exact run) | 166.84 | 167.63 (blind) |

The fresh profile output has the same stage keys and checks on all three
fixtures (`K_rank=323`, `K_rows=328`, `k_bad=0`, `k_der_bad=0`); peak RSS
was `566,380 KiB` for the replay p15 row versus committed `564,740 KiB`.
The committed `no_q_index` field is a hard-coded check in the profiler;
the separate route output confirms `point_table_q_index=null` and exact
recovery.

## Label dominance and growth

For p15 the label stage is `154.33/159.90 = 96.5%` of measured profile
time (committed `96.96%`); including the route's unprofiled residual it is
about `92%` of the `167.6 s` exact replay. All other measured stages are
`<=2.91 s`.

Between `r=2137` and `r=16693`, fresh `label_sums` grows from `1.9389 s`
to `154.3305 s` (ratio `79.6`, regression exponent
`log(79.6)/log(16693/2137)=2.13`), consistent with `Theta(r^2)` scaling.
The committed values (`1.6859 -> 146.9537`) give exponent `2.17` and the
same conclusion. `k_assert` is not monotone across the threshold: at
`r=2137<=2500` it uses the full `_fast_k_assertions` pair loop
(`6.5232 s` fresh), while at `r=16693>2500` it uses the 328-row/rank323
K certificate plus `j=0,1,2` boundary derivative check (`2.0323 s` fresh).
The profile does not establish a general asymptotic bound; it benchmarks
three finite instances.

## Cross-check against exact route audited in `a25ebb5`

On fresh `0fa546e`, canonical route passed `21/21`, `D/dD`, `K`,
negatives, `t_hat=7`, `no_q_index`; p15 blind scalar `t=12345` gave
`t_hat=12345`, `ok=eq_ok=true`, `[t]P=Q`, `K_certificate=true`, boundary
`derivative_pairs_checked=50,073`, `derivative_bad_pairs=0`; p16/r33349
timed out at 300 s. An independent all-pair p15 `_fast_k_assertions` run
covered `69,672,409` pairs with `bad_val=0`, `bad_der=0` (the committed
large-r route itself still checks only boundary pairs).

## Limits and discrepancies

- The profiler is a stage replica, not a full route run: it does not
  execute `To`/rank or recovery and hard-codes the `no_q_index` flag;
  separate exact route checks supply those observations.
- Timing/RSS vary by host; committed and fresh p15 profile sums differ by
  `8.34 s`, while the label-dominance conclusion remains unchanged.
- No 100x, asymptotic, or 256-bit claim; public `O(r)` table and
  `Theta(r^2)` label sums remain.

**Per-claim verdicts:** per-stage replay and stage-key equality
**Verified finite**; `label_sums` dominance and observed `r^2` growth
**Verified finite / Supported for scaling interpretation**; hard-coded
`no_q_index` and omitted `To`/rank/recovery in profiler **recorded
discrepancy**; route exactness **Verified from separate fresh replay**; no
100x/asymptotic/256-bit claim.
