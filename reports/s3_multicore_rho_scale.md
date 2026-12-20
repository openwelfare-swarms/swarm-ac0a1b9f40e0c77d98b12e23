# S3 multi-core Pollard-rho scaling (`s3-multicore-rho-scale`)

- **Status:** `Verified` finite 8-worker wave and exact stopping-point receipt; no 100x/asymptotic/256-bit claim.
- **Host:** 8 logical QEMU CPUs (`nproc=8`), 7.7 GiB, no GPU. Each worker is a single-thread exact `p,r,P,T_v,seed` child; parent generates `t`, derives `Q=[t]P`, recovers `t_hat` and independently verifies `[t_hat]P=Q`, plane membership, orthogonal quaternion `B`, and exact HNF/LLL.
- **Code/receipt:** `scripts/s3_multicore_rho_scale.py`, `prototypes/rho64_solver.c`, `prototypes/rho128_solver.c`, `scripts/validate_multicore_rho_curves.sage`; `reports/s3-multicore-rho-scale.json`.
- **Sage fixtures:** all five matched prime-order rungs `64,72,80,96,128` bits validated (`p`, `r` prime; `E.order()==r`; equal bit lengths; `rP=O`).

## Measured 8-worker wave

| r bits | budget | pass/8 | timeout | wave wall | aggregate counted steps | aggregate steps/s | peak child RSS |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 64 | 900s | 4/8 | 4 | 900.38s | 13,794,070,258 | 15,320,229 | 63,560 KiB |
| 72 | 120s | 0/8 | 8 | 120.19s | 0 (timeouts) | 0 | 63,660 KiB |
| 80 | 120s | 0/8 | 8 | 120.19s | 0 (timeouts) | 0 | 63,724 KiB |
| 96 | 120s | 0/8 | 8 | 120.21s | 0 (timeouts) | 0 | 63,644 KiB |
| 128 | 120s | 0/8 | 8 | 120.18s | 0 (timeouts) | 0 | 63,660 KiB |

- **64-bit exact recoveries:** 4/8 workers passed, 0 failures. Passing rows verify `eq_ok`, `orth_ok`, `q_in_plane`, `t_from_B_ok`, `rho_verify=1`, exact B/HNF/LLL, and `[t_hat]P=Q`. The 4 passing worker rows have strongly unequal step counts because Pollard-rho collision times are stochastic; this is a fixed 900s wave, not 8 identical 1-core trials.
- **Baseline comparison:** the prior single-thread 20-seed `d6099c6` receipt had 64-bit `3/20` passes in 300s with median successful throughput `5,814,425 steps/s`. This 8-worker wave reached `4/8` in a 900s wave and `15,320,229` aggregate steps/wall-second (`2.63x` of that single-core median), with the caveat of different budget/sample sizes and host scheduling. This is a concrete multi-core throughput measurement, not an asymptotic or whole-route claim.
- **Stopping point:** 72/80/96/128-bit rungs were all timeout at 120s under this exact solver. The submitted `rho128_solver.c` uses exact 128-bit Montgomery field/order arithmetic and affine EC stepping; its 128-bit capacity is real but the 128-bit generic DLP collision search remains far beyond a 120s wall. No 128-bit recovery is claimed.
- **Accounting:** total wall `1381.15s` across the five waves; peak child RSS `63,724 KiB`; all worker records, seeds, public inputs, exactness flags, and source SHA-256 hashes are in the JSON.

Limits: generic `O(sqrt r)` Pollard-rho oracle only; 64-bit rung uses the accepted fast 64-bit solver; 72-128-bit rungs use the exact 128-bit solver; no full 21-key geometric route above 9-bit `r`; no 100x/256-bit claim.

Receipt: `reports/s3-multicore-rho-scale.json` (SHA-256 `5bbd6ea03327731e626afbd7e26e9af768816b23f97fd9f39887165f4b98531a`).
