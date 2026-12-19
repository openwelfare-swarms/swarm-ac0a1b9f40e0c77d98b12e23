# S3 scalable B full structural route (`s3-b-full-route`)

- **Status:** `Verified` for finite canonical exact recovery and a finite 60 s ladder on public inputs only; candidate receipt fixes applied (elapsed wall, negative signature, direct deep D/dD). No 256-bit, asymptotic, or 100x claim.
- **Code:** `scripts/s3_b_full_route.py`; composes committed `92dafda` `scripts/s3_scalable_b.py` B extraction with the full structural route. Receipts: `reports/s3_b_full_route.json` (ladder), `reports/s3_b_full_route_canonical.json` (canonical exact suite), and `reports/s3_b_full_route_account.json` (same-task F2 accounting).
- **Tool/run:** Python 3.14.10, SymPy 1.14.0, python-flint 0.9.0, NumPy 2.5.5; single-thread env (`OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `RAYON_NUM_THREADS=1`, `LEAN_NUM_THREADS=1`).
- **Canonical instance:** `p=19, E:y^2=x^3+2, P=(4,3), Q=(8,1), r=13, t=7`.

## Integrated route (public inputs only)

1. Build the public `{jP : j=0..r-1}` table (`r-1` EC additions; never stops at `Q`).
2. Compute `vmod,wmod` by direct public scalar-mult/linear combinations, then recover norm-`r` `q` using exact HNF + exact `Fraction` LLL + exact Fincke-Pohst.
3. Verify `q mod r in L_t` with an O(1) witness and `B=(q,qi,qj,qk)` orthogonal norm `r`; no `q_index=t` member is returned.
4. Run exact `E[3]`, frame derivatives, fast 328-row FLINT K, vectorized exact K-coherence, structural D/dD synthesis, `To`/rank, étale checks and `[t_hat]P=Q`.

## Canonical exact checks

- All 21 observable keys equal baseline `geom_e2e_full.solve_public`; `t_hat=7`, `eq_ok=true`, `ok=true`.
- `D` and `dD` exactly equal accepted structural reference; `K` exact; `zeros=65`, `simple=32`, `multi=33`, `ratio_groups=4`, `rank_To=16`, `K_bad_pairs=0`, `derivative_bad_pairs=0`.
- Both negative mutations fail (`ok=false`): `negative_nonisotropic` now uses accepted deep perturbation (`zeros=9`, `t_hat=null`, `eq_ok=false`), `negative_mu` (`zeros=65`, `t_hat=7`, `eq_ok=true`, `ok=false`).
- No `q_index=t` lookup/path is used (`point_table_q_index=null`).
- Canonical B extraction: HNF+LLL basis rows all norm 13, 17 LLL steps, witness `[1,3]`, table 12 EC additions, total 57 EC additions with direct linear combinations.

## 60 s order ladder (public-only child processes)

Declared per-run total wall budget: **60 s**; child receives only `(p,A,B,P,Q,r)`; parent verifies `[t_hat]P=Q`. The ladder is ordered so the high-order fixture is measured before slower small-field fixtures. Result: **14/14 completed passing rungs**, **max verified prime-subgroup order 283 (9 bits)** at `p=10039, r=283, fresh t`; candidate replay total ladder wall `39.02 s` (< 60 s; committed `38.79 s`), no extrapolation.

| p | order r | order bits | status | child wall s |
|---:|---:|---:|---|---:|
| 37 | 31 | 5 | pass | 0.51 |
| 67 | 73 | 7 | pass | 0.63 |
| 97 | 13 | 4 | pass | 0.46 |
| 131 | 11 | 4 | pass | 0.62 |
| 263 | 11 | 4 | pass | 0.98 |
| 523 | 13 | 4 | pass | 0.62 |
| 1051 | 13 | 4 | pass | 0.96 |
| 10039 | 283 | 9 | pass | 2.65 |
| 2069 | 23 | 5 | pass | 28.63 |
| 4099 | 37 | 6 | pass | 0.48 |
| 8221 | 13 | 4 | pass | 0.45 |
| 16519 | 13 | 4 | pass | 0.46 |
| 32797 | 31 | 5 | pass | 0.56 |
| 65551 | 37 | 6 | pass | 0.79 |

Each passing child reports exact `ok/eq_ok/t_hat`, `zeros=65`, `simple=32`, `multi=33`, `rank_To=16`, `K_bad_pairs=0`, `derivative_bad_pairs=0`, orthogonal norm-`r` B and no `q_index` field.

## Full-route accounting and limits

- On canonical `p=19/r=13`, integrated full-route F2 adapter calls are `40,884` vs baseline `440,167` (`10.766x`; mul `11.36x`, add `12.27x`, scale `28.43x`); same-process wall is host-dependent (recorded `8.15x` in the account receipt). This includes the no-q_index scalable B path and all retained checks; it is an exact finite-instance adapter count, not a cryptographic bit-operation claim.
- **Remaining obstruction:** exact `eval_one_label`/3 label sums and K coherence are `Theta(r^2)` Python/NumPy F2/coordinate work; public table is `O(r)` time/memory; `p=1033/r=1087` exact route tested but took ~67 s, above the 60 s cap. No 256-bit or asymptotic claim.
- Peak child RSS and reproducible command details are recorded in `reports/s3_b_full_route.json`; `scripts/s3_b_full_route.py` is self-contained relative to the worktree and uses no `/tmp` inputs.

## Reproduce

```bash
source /home/majorplayer/Projects/owf-curve-setup/env.sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s3_b_full_route.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s3_b_full_route.py --ladder --seconds 60
```

Artifacts: `scripts/s3_b_full_route.py`; `scripts/s3_b_full_route_account.py`; `reports/s3_b_full_route.json`; `reports/s3_b_full_route_canonical.json`; `reports/s3_b_full_route_account.json`.
