# S3 memory-wall attack (bounded-memory K assertions)

- **Status:** `Verified` for exact bounded-memory K-assertion implementation on canonical `p=19/r=13`, `p=67/r=73`, and `p=2053/r=2137` (12-bit order); p=16477/r=16693 completed exact K path memory clean but full route exceeded 300 s in this run. No 100x/asymptotic/256-bit claim.
- **Code:** `scripts/s3_b_full_route.py`; receipt `reports/s3_memory_wall_fixture.json`.
- **Changes:** `_fast_k_assertions` now (1) computes `MK[k] = M @ K[k]` once (`O(r)`) and uses chunked row matmuls instead of an `(r,r,9)` allocation; (2) uses BLAS float64 only when `6*p^3 < 2^53` (integer dot sums exact in double precision), otherwise exact int64/object fallback; (3) chunks value and derivative reference checks with bounded temporary memory `O(chunk*r)`; canonical `chunk=256`.
- **Exact equality:** canonical 21/21 keys, `D/dD/K` exact vs deep, `t_hat=7`, both negatives fail, no `q_index`; `p=67/r=73` exact D/dD/K; `p=2053/r=2137` exact route `ok=true/eq_ok=true/t_hat=7`, `K_bad_pairs=0`, `derivative_bad_pairs=0`, `rank_To=16`.
- **Measured 12-bit fixture:** `p=2053,r=2137`, wall `8.18 s`, peak RSS `356,692 KiB` (previous ceiling report at this fixture with the 87f1183 method was memory/time heavier; no direct same-run baseline asserted here). The `(r,r,9)` 18.7/74.6 GiB allocations of the reported 15/16-bit failures are removed for the K-assertion path via chunking.
- **Limits / failure point:** `Theta(r^2)` arithmetic remains (and `p=16477/r=16693` full run exceeded `300 s` in the checked run due to quadratic K/label work), so memory is bounded but practical 15/16-bit recovery under 300 s is **not** claimed. Public point table remains `O(r)`.

## Reproduce

```bash
source /home/majorplayer/Projects/owf-curve-setup/env.sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s3_b_full_route.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s3_b_full_route_account.py
```
