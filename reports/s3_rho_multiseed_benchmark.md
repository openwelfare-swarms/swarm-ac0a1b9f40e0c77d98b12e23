# S3 multi-seed Pollard-rho reference benchmark (`s3-rho-multiseed-benchmark`)

- **Status:** `Verified finite multi-seed generic Pollard-rho reference oracle`; no 100x, asymptotic, or 256-bit claim.
- **Code/receipt:** `scripts/s3_rho_multiseed_benchmark.py`, `scripts/validate_rho_multiseed_curves.sage`, `prototypes/rho64_solver.c`; `reports/s3-rho-multiseed-benchmark.json`.
- **Operation model:** public-input child processes receive only `(p, r, P, T_v, max_steps, seed)` where `T_v=[av]P+[bv]Q`; exact affine EC Brent/Pollard-rho, 128-bit modular products, O(1) memory, pinned single-thread children (`jobs=4`). Parent generates `t`, derives `Q=[t]P`, recovers `t_hat=s/bv mod r`, and verifies `[t_hat]P=Q` plus exact HNF/LLL quaternion `B`, orthogonality, and plane witness.
- **Envelope:** `20` fresh deterministic public seeds per rung (master seed `0x5EEDC0DE20261220`), `60s` budgets on 32–56b, `300s` budgets on 60–64b, total wall `3114.16s`, peak child RSS `237,064 KiB`; Sage 10.10 validated all seven matched prime-order fixtures (`p` and `r` prime, `E.order()==r`, equal bit lengths, `rP=O`).

## Results (successful trials)

| r | bits | budget | pass | success prob | p10 / p50 / p90 wall (s) | median iterations/sqrt(r) | median throughput (steps/s) | median iterations | restarts total |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 32 | 32 | 60s | 20/20 | 1.00 | 0.014 / 0.044 / 0.065 | 2.141 | 2,197,917 | 99,257 | 0 |
| 40 | 40 | 60s | 20/20 | 1.00 | 0.106 / 0.228 / 0.444 | 2.333 | 7,719,714 | 1,731,654 | 0 |
| 48 | 48 | 60s | 20/20 | 1.00 | 1.367 / 2.807 / 7.364 | 1.580 | 6,896,256 | 18,740,512 | 0 |
| 52 | 52 | 60s | 20/20 | 1.00 | 5.890 / 13.230 / 36.351 | 1.847 | 6,605,132 | 87,639,900 | 0 |
| 56 | 56 | 60s | 6/20 | 0.30 | 17.597 / 41.379 / 49.183 | 1.349 | 6,269,556 | 255,997,561 | 0 |
| 60 | 60 | 300s | 12/20 | 0.60 | 36.920 / 142.416 / 273.641 | 1.067 | 5,807,272 | 810,433,828 | 0 |
| 64 | 64 | 300s | 3/20 | 0.15 | 88.439 / 151.329 / 183.977 | 0.272 | 5,814,425 | 827,464,006 | 0 |

- All `101` successful trials (`20+20+20+20+6+12+3`) report `rho_verify=1`, `eq_ok=true`, `orth_ok=true`, `q_in_plane=true`, `t_from_B_ok=true`; `restarts_total=0` and no trial failed (the other `39` trials are budget timeouts). Percentiles on successful trials use linear interpolation; all-attempt censored-wall percentiles and every seed record are in the JSON. The independent replay (`a1a91c8`) observed `103` passes because two additional 60-bit trials crossed the 300s boundary with identical deterministic outputs; `12/20` and `14/20` are host-boundary observations, not conflicting algorithmic results.
- Negative harness controls on a passing row fail as required: wrong `t+1`, wrong `Q+P`, and perturbed `B` orthogonality.
- **Scaling:** 64-bit gives `3/20` in 300s, while 60-bit gives `12/20` in this committed run (`14/20` in the fresh replay) and 56-bit gives `6/20` at 60s. This replaces the earlier single-seed `56b/60s` and `60b/300s` claims with seed-distributed success probabilities; it does not establish a hard threshold.
- **Scope limits:** generic `O(sqrt r)` Pollard-rho reference oracle only; full 21-key geometric invariants were not rerun at 64-bit; wall/timing distributions include host scheduling with four single-thread jobs; no 100x, asymptotic, or 256-bit claim.

Receipt: `reports/s3-rho-multiseed-benchmark.json` (SHA-256 `b6740db7815acf63068a9a69ed8a551bab77e28206177c2f34df1442c450a3b9`).

## Report corrections (`s3-rho-multiseed-report-fix`)

- Corrected success total from `81` to `101` (`20+20+20+20+6+12+3`), with `39` timeout rows and `0` failures; the independent `a1a91c8` replay observed `103` passes solely via two additional 60-bit boundary completions.
- Corrected the table's mislabeled `median steps/s` column to `median throughput (steps/s)` and added the actual `median iterations` column.
- Added the host-boundary variance note for the two 60-bit trials (committed `12/20` vs replay `14/20`); raw trial data and the committed JSON SHA-256 were not changed.
