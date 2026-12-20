# S3 multi-core Pollard-rho scaling (`s3-multicore-rho-scale`)

- **Status:** `Verified` corrected finite 8-worker 64-96-bit receipt; no 100x/asymptotic/256-bit claim.
- **Host:** 8 logical QEMU CPUs, 7.7 GiB, no GPU. Each worker is a single-thread exact child receiving only public `(p,r,P,T_v,seed,step/time bounds)`. Parent derives `t,Q`, recovers `t_hat`, and independently verifies `[t_hat]P=Q`, plane membership, orthogonal quaternion `B`, and exact HNF/LLL.
- **Code/receipt:** `scripts/s3_multicore_rho_scale.py`, `prototypes/rho64_solver.c`, `prototypes/rho128_solver.c`, `scripts/validate_multicore_rho_curves.sage`; `reports/s3-multicore-rho-scale.json`.
- **Fixes in this revision:** (1) `rho128_solver.c` prints full u128 `s` with `print_u128` instead of truncating via `%llu`; (2) reconstruction is general `t_hat=((s-av[coord])*bv[coord]^{-1}) mod r`, with `coord=2` where both `av,bv` are nonzero for the 72-bit known-scalar check; (3) both C solvers accept a wall limit and emit actual step counts for clean timeouts.

## Known-equation/selftest checks

- 128-bit output selftest prints `36905833826320337799` exactly for `2^65+12345678901234567`; the 72-bit `s=1251273800946979862135` prints exactly via `--selftest <s>`.
- Known 72-bit scalar `k=2^65+12345` at coordinate 2 satisfies `s=(av+bv*k) mod r = 1251273800946979862135`; `[s]P=[av]P+[bv]Q` and `((s-av)*bv^{-1}) mod r = k`.
- One-step `rho128` probes report `orderok=1` (`[r]P=[r]T=O`) for 72/80/96-bit fixtures; Sage 10.10 validates all five matched prime-order fixtures (`E.order()==r`, equal bit lengths, `rP=O`).

## Corrected 8-worker 64-96-bit rerun

| r bits | budget | pass/8 | timeout | wave wall | aggregate actual steps | aggregate steps/s | per-worker steps/sqrt(r) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 64 | 900s | 1/8 | 7 | 900.52s | 27,935,775,046 | 31,021,710 | 1.150 |
| 72 | 600s | 0/8 | 8 | 600.10s | 3,931,439,104 | 6,551,328 | 0.01011 |
| 80 | 600s | 0/8 | 8 | 600.07s | 3,238,027,264 | 5,396,055 | 0.000521 |
| 96 | 600s | 0/8 | 8 | 600.07s | 2,456,506,368 | 4,093,694 | 1.54e-6 |

- **64-bit recovery:** worker 1 passed at `214.05s` with `827,464,006` steps, `s=511331263182042627`, `t_hat=t=8200709516822745907`; all `eq_ok`, `orth_ok`, `q_in_plane`, `t_from_B_ok`, and `rho_verify=1` are true. The seven 64-bit timeout rows have actual `3.855e9..3.892e9` step counts each (no hidden-zero timeout rows).
- **72-96-bit stopping point:** all timeout rows now carry exact observed step counts and `timedout_cleanly=true`; they are bounded probes, below expected `O(sqrt r)` work (coverage shown above), not successful recoveries. No 72/80/96 recovery is claimed.
- **Baseline comparison:** prior single-thread `d6099c6` 64-bit median successful throughput was `5,814,425 steps/s` (3/20 in 300s). This wave's aggregate `31,021,710 steps/s` is `5.335x` that median, with caveat of different budgets/sample sizes and host load.
- **Envelope:** total wave wall `2700.77s`; peak child RSS `64,360 KiB`; every worker's seed, public inputs, steps, wall, status, and exactness fields are in the JSON.

Limits: generic `O(sqrt r)` Pollard-rho oracle only; 64-bit rung uses accepted fast 64-bit solver; 72-96-bit use exact 128-bit Montgomery solver; no 128-bit recovery was attempted in this 64-96 rerun; no full 21-key geometric route above 9-bit `r`; no 100x/256-bit claim.

Receipt: `reports/s3-multicore-rho-scale.json` (SHA-256 `8c65bf67bf06c6decb0ffd21f30ce78659b1ef8171c2906f56121026f9e26315`).
