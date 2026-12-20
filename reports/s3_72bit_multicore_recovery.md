# S3 72-bit multi-core Pollard-rho recovery (`s3-72bit-multicore-recovery`)

- **Status:** `Verified` exact 72-bit-order generic recovery on the 8-core host; no 80-bit/100x/asymptotic/256-bit claim.
- **Fixture:** `p=2361183241435822607173`, `r=2361183241510625264539` (both 72 bits), `P=(1546818682512361200823,1935466826294283791320)`, `y^2=x^3+2`; Sage 10.10 validates prime order and `rP=O`.
- **Code/receipt:** `prototypes/rho128_dp_worker.c`, `scripts/s3_72bit_parallel_rho.py`; `reports/s3-72bit-multicore-recovery.json`.
- **Model:** 8 single-thread children share one point-only 16-increment affine step function and use distinguished-point endpoints (`dp_bits=20`). Children receive only `(p,r,P,T_v,dp_bits,seed,step_seed,stop_path,max_segment)`. Parent stores DP endpoints, extracts the plane index `s` from a collision, applies the general fixed reconstruction `t_hat=((s-av)*bv^{-1}) mod r`, and verifies `[t_hat]P=Q`, exact HNF/LLL `B`, orthogonality and plane witness.

## Exact recovery

- **Result:** `FOUND` at `1894.30 s` with `41,981,968,384` aggregate actual steps (`0.86397 sqrt(r)`; `22,162,247 steps/s` aggregate; `39,654` distinguished points).
- **Plane/index/scalar:** `coord=2` (nonzero `av`), plane index `s=423023079785330710095`; reconstructed `t_hat=1595415597719350874904 = t` (both exceed `2^64`); `eq_ok=true`.
- **Exactness:** `B_q=(-32303866333,11571212073,-17642488839,29537994180)`, `lll_steps=130`, `norm_candidates=4`, `orth_ok=true`, `q_in_plane=true`, `t_from_B_ok=true`, `exact=true`; negative checks (`wrong_t+1`, perturbed `B` orthogonality) fail as required. Independent collision recheck confirms both DP records equal `(x,y)` and reconstruct the same `s` and `t`.
- **8-worker accounting:** worker steps `[5261688832, 5221384192, 5225250816, 5278466048, 5260640256, 5260705792, 5228658688, 5245173760]`, sum `41,981,968,384`, all `orderok=1`; peak child RSS `87,132 KiB`. Collision endpoints were both emitted by worker 0; the aggregate table and 8 workers are all still accounted.

## Reproduction

```bash
gcc -O3 -march=native prototypes/rho128_dp_worker.c -o reports/.build/rho128_dp_worker
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s3_72bit_parallel_rho.py \
  --bits 72 --workers 8 --dpbits 20 --budget-seconds 7200 \
  --out reports/s3-72bit-multicore-recovery.json
```

Limits: generic O(sqrt r) Pollard-rho oracle only; this run is the sole 72-bit recovery claim; no 80-bit, 100x, asymptotic, or 256-bit claim.

Receipt: `reports/s3-72bit-multicore-recovery.json` (SHA-256 `c7b347aee059a05e8e29fd60bcd87b1840e05ae988dcc89a9e7246241b605e19`).
