# S3 multi-seed Pollard-rho reference benchmark (`s3-rho-multiseed-benchmark`)

- **Status:** `Verified finite multi-seed generic Pollard-rho reference oracle`; no 100x, asymptotic, or 256-bit claim.
- **Code/receipt:** `scripts/s3_rho_multiseed_benchmark.py`, `scripts/validate_rho_multiseed_curves.sage`, `prototypes/rho64_solver.c`; `reports/s3-rho-multiseed-benchmark.json`.
- **Operation model:** public-input child processes receive only `(p, r, P, T_v, max_steps, seed)` where `T_v=[av]P+[bv]Q`; exact affine EC Brent/Pollard-rho, 128-bit modular products, O(1) memory, pinned single-thread children (`jobs=4`). Parent generates `t`, derives `Q=[t]P`, recovers `t_hat=s/bv mod r`, and verifies `[t_hat]P=Q` plus exact HNF/LLL quaternion `B`, orthogonality, and plane witness.
- **Envelope:** `20` fresh deterministic public seeds per rung (master seed `0x5EEDC0DE20261220`), `60s` budgets on 32–56b, `300s` budgets on 60–64b, total wall `3114.16s`, peak child RSS `237,064 KiB`; Sage 10.10 validated all seven matched prime-order fixtures (`p` and `r` prime, `E.order()==r`, equal bit lengths, `rP=O`).

## Results (successful trials)

| r | bits | budget | pass | success prob | p10 / p50 / p90 wall (s) | median iterations/sqrt(r) | median steps/s | restarts total |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 32 | 32 | 60s | 20/20 | 1.00 | 0.014 / 0.044 / 0.065 | 2.141 | 2,197,917 | 0 |
| 40 | 40 | 60s | 20/20 | 1.00 | 0.106 / 0.228 / 0.444 | 2.333 | 7,719,714 | 0 |
| 48 | 48 | 60s | 20/20 | 1.00 | 1.367 / 2.807 / 7.364 | 1.580 | 6,896,256 | 0 |
| 52 | 52 | 60s | 20/20 | 1.00 | 5.890 / 13.230 / 36.351 | 1.847 | 6,605,132 | 0 |
| 56 | 56 | 60s | 6/20 | 0.30 | 17.597 / 41.379 / 49.183 | 1.349 | 6,269,556 | 0 |
| 60 | 60 | 300s | 12/20 | 0.60 | 36.920 / 142.416 / 273.641 | 1.067 | 5,807,272 | 0 |
| 64 | 64 | 300s | 3/20 | 0.15 | 88.439 / 151.329 / 183.977 | 0.272 | 5,814,425 | 0 |

- All `81` successful trials report `rho_verify=1`, `eq_ok=true`, `orth_ok=true`, `q_in_plane=true`, `t_from_B_ok=true`; `restarts_total=0` and no trial failed (remaining trials are budget timeouts). Percentiles on successful trials use linear interpolation; all-attempt censored-wall percentiles and every seed record are in the JSON.
- Negative harness controls on a passing row fail as required: wrong `t+1`, wrong `Q+P`, and perturbed `B` orthogonality.
- **Scaling:** 64-bit gives `3/20` in 300s and only `3/20` successes, while 60-bit gives `12/20` and 56-bit gives `6/20` at 60s. This replaces the earlier single-seed `56b/60s` and `60b/300s` claims with seed-distributed success probabilities; it does not establish a hard threshold.
- **Scope limits:** generic `O(sqrt r)` Pollard-rho reference oracle only; full 21-key geometric invariants were not rerun at 64-bit; wall/timing distributions include host scheduling with four single-thread jobs; no 100x, asymptotic, or 256-bit claim.

Receipt: `reports/s3-rho-multiseed-benchmark.json` (SHA-256 `b6740db7815acf63068a9a69ed8a551bab77e28206177c2f34df1442c450a3b9`).
