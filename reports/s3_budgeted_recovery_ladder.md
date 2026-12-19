# S3 budgeted recovery ladder (`s3-budgeted-recovery-ladder`)

- **Status:** `Verified finite 60s/300s ladder` on single-thread public-input children; no 100x/128/256-bit claim.
- **Probe:** `scripts/s3_budgeted_recovery_ladder.py` + `prototypes/rho64_solver.c` + `order_ladder_route.py`; receipt `reports/s3-budgeted-recovery-ladder.json`.
- **Operation model:** exact 128-bit modular Fp arithmetic, affine EC Brent/Pollard-rho target index (`O(1)` memory), then exact HNF/LLL norm-r extraction and `[t_hat]P=Q`; one fresh parent-generated scalar per rung; pinned single-thread env.
- **Actual run:** `870.1 s` total test time, peak child RSS `80,116 KiB`; `60s` ceiling **52 bits**, `300s` ceiling **56 bits** (matched p/r bit lengths; no rung beyond declared ladder).

## Results

| matched p/r bits | 60s result | 60s wall | 60s rho steps | 300s result | 300s wall |
|---:|---|---:|---:|---|---:|
| 32 | **pass** | 0.01 s | 49,461 | pass | copied from 60s |
| 40 | **pass** | 0.09 s | 699,783 | pass | copied from 60s |
| 48 | **pass** | 8.89 s | 67,368,043 | pass | copied from 60s |
| 52 | **pass** | 11.40 s | 81,252,282 | pass | copied from 60s |
| 56 | timeout | 60 s | — | **pass** | 69.25 s / 466,180,257 steps |
| 60 | timeout | 60 s | — | timeout | 300 s |
| 64 | timeout | 60 s | — | timeout | 300 s |

- Every passing row verifies `rho_verify=1`, `eq_ok=true`, `orth_ok=true`, `q_in_plane=true` and HNF/LLL `B` witness.
- `64`-bit matched-order recovery is known from `d80a332` (`189.7 s`, `1,138,695,161` steps) but a single fresh-seed 300s run here timed out at 300s; this is stochastic `O(√r)` variance, not a claim that 64-bit is impossible. Under this run's declared 300s budget the highest verified rung is 56 bits.
- `60s` fails at 56 and above; `300s` fails at 60 and above in this single-seed run. All constraining curves are Sage-validated prime `r=#E(Fp)` matching p bit length.
- No `100x`, asymptotic, or `256-bit` claim; full 21-key geometric route not rerun at >9-bit r.

## Receipt

`reports/s3-budgeted-recovery-ladder.json` — SHA-256 `6e50e93b09a822f8927d222bca09b83db90f9018968174968e6f8f9af4201062`.
