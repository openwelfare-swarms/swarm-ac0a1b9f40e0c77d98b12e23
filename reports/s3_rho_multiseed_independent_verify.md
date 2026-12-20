# Independent verification of `s3-rho-multiseed-benchmark` (`d6099c6`)

- **Status:** `Verified` fresh-archive replay and numerical audit; three source-report discrepancies are recorded below.
- **Audited commit:** `d6099c6dfbc73e876e01f51ef1fe6d643c265bfc`.
- **Archive SHA-256:** `ed38bf88b1669b91325bf2782166ccef0b12b68cb632e61c27df4266f2a5014e`.
- **Replay receipt:** `/tmp/replay_rho_verify/reports/s3-rho-multiseed-benchmark.json` SHA-256 `6d912b4b52b031e8e5bcd96836c1664b124f524671006b12de441949b5e1cdfb`; committed original receipt SHA-256 `b6740db7815acf63068a9a69ed8a551bab77e28206177c2f34df1442c450a3b9`; audit JSON SHA-256 `ff4d2a06cbfb44c5cac519ec7819891fe6e4f3128b2cb0f22f789e223b030900`.
- **Replay command:** `git archive d6099c6` extracted to `/tmp/replay_rho_verify`; `scripts/s3_rho_multiseed_benchmark.py --seeds 20 --jobs 4` with all four thread variables pinned to `1`; wall `3099.50s`, replay child RSS `237,724 KiB`.
- **Independent recomputation:** `scripts/s3_rho_multiseed_verify.py` recomputes every rung statistic from all `140` raw rows and compares it with the JSON; no mismatch (`recomputed_summary_mismatches=[]`). Fresh Sage 10.10 validation exits `0` on all 7 fixtures.

## Fresh replay comparison

| r bits | original pass/20 | replay pass/20 | deterministic field diffs | original median steps/sqrt(r) | replay median steps/sqrt(r) |
|---:|---:|---:|---:|---:|---:|
| 32 | 20 | 20 | 0 | 2.1413 | 2.1413 |
| 40 | 20 | 20 | 0 | 2.3334 | 2.3334 |
| 48 | 20 | 20 | 0 | 1.5797 | 1.5797 |
| 52 | 20 | 20 | 0 | 1.8469 | 1.8469 |
| 56 | 6 | 6 | 0 | 1.3487 | 1.3487 |
| 60 | 12 | 14 | 18 (boundary timeout/pass only) | 1.0674 | 1.3826 |
| 64 | 3 | 3 | 0 | 0.2725 | 0.2725 |

- **Exactness:** all `103` replay passes verify `rho_verify=1`, `eq_ok=true`, `orth_ok=true`, `q_in_plane=true`, `t_from_B_ok=true`; all overlapping passes have identical `seed`, `t`, `Q`, `plane_target_index`, `t_hat`, `B_q`, `lll_steps`, `norm_candidates`, and `steps`. Zero failures; all `37` non-passes are budget timeouts. Negative controls on one passing trial per rung all fail as required (`wrong_t`, `wrong_Q+P`, perturbed `B` orthogonality).
- **Boundary variance:** 60-bit trials 11 and 16 timed out at 300s in `d6099c6` but completed in the replay (`1,793,090,039` and `1,740,610,774` steps), increasing pass count from `12/20` to `14/20` without changing deterministic outputs. Thus `12/20` and `14/20` are host/load-dependent observations, not conflicting algorithmic results.
- **Statistical review:** the source receipt's success/percentile/throughput/iteration statistics are internally consistent and recompute exactly. The median `iterations/sqrt(r)` decreases from `2.141` to `0.272` as the fixed 60s/300s wall censoring increasingly selects small-collision trials (`64b` has only 3 passes); it is not evidence of sub-sqrt scaling. `jobs=4` means wall times include host scheduling, while child iteration counts and deterministic outputs are unaffected.

## Source-report discrepancies (preserved, not overwritten)

1. `reports/s3_rho_multiseed_benchmark.md` says “All `81` successful trials”; the committed JSON has `101` passes (`20+20+20+20+6+12+3`) among `140` trials, and the fresh replay has `103`.
2. The source report table labels the throughput column “median steps/s” while its values are `throughput_steps_per_second_p50`; actual `iterations_median` values are in the JSON.
3. The replay's 60-bit boundary difference above is stochastic host-load behavior; neither source nor replay establishes a hard bit ceiling.

No 100x, asymptotic, or 256-bit claim. Full 21-key geometric invariants were not rerun at 64-bit.

Audit receipt: `reports/s3-rho-multiseed-independent-verify.json` (SHA-256 `ff4d2a06cbfb44c5cac519ec7819891fe6e4f3128b2cb0f22f789e223b030900`).
