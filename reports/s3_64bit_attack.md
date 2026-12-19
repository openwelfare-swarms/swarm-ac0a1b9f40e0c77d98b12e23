# S3 64-bit matched-order attack (`s3-64bit-attack`)

- **Status:** `Verified` exact 64-bit matched prime-order recovery on the Sage-validated curve `p=9223372037854778803` (64 bits), `r=9223372043186831161` (64 bits), `A=0,B=2`. No 128/256-bit claim.
- **Probe:** `prototypes/rho64_route.py` + exact C solver `prototypes/rho64_solver.c`; receipt `reports/s3-64bit-attack.json`.
- **Inputs:** public `(p,A,B,P,Q,r)` only; parent-generated `t=1234567` is not passed to the solver. Actual full route run: `189.7 s` wall, peak RSS ~2 MiB for the C rho process (the Python wrapper printed process RSS in receipt separately); budget 60 min / 3 GiB.
- **What was replaced:** BSGS needs `m=3,037,000,502` baby steps and >3 GiB; the 64-bit attack uses exact Brent/Pollard-rho affine EC walks (128-bit modular products, `O(1)` memory) on one public plane target `T_v=[av_1]P+[bv_1]Q`. It recovered `s=4611686021592798297` in `1,138,695,161` steps (2.6 × 10^8/sec effective with local load; `rho_verify=1`), then t=`s/bv_1 mod r = 1234567`.
- **Post-index exactness:** from recovered t, `vmod,wmod` reused; exact HNF+LLL on rank-4 plane lattice produced norm-r vector `q=(-2634730822,355117169,464350246,1392780020)` (`4` norm-r candidates, `127` LLL swaps); orthogonal columns verify `B^T B=rI_4`; `q_in_plane=true`; `[t_hat]P=Q=true`; `t_from_B_ok=true`; no `q_index=t` search table used in the recovery (only the single plane target DLP).

## Result table

| p | p bits | r | r bits | log2 r | sqrt-r security | BSGS baby steps avoided | rho steps | result |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 9223372037854778803 | 64 | 9223372043186831161 | 64 | 63.000000001 | 31.500 | 3,037,000,502 | 1,138,695,161 | **exact recover** |

## Exactness and limits

- `rho64_solver.c` uses exact 128-bit modular products (`u128`) and extended-Euclid inversions; no silent integer overflow for 64-bit p.
- Curve fixture `y^2=x^3+2`, `P=(2956600822393573338,6122711628536858124)` validated by Sage as prime order `r=#E(Fp)` at matching 64-bit bit length (`scripts/validate_order_ladder_curves.sage`).
- BSGS was not run; the rho replacement is exact but generic DLP (O(sqrt r) time, O(1) memory), so it is a practical 64-bit recovery, not a subexponential or 256-bit claim.
- Full 21-key geometric invariants were not rerun at 64-bit (the structural route with D_L/K/frame is O(r²)/O(p)); exact B/HNF/LLL/plane witness and `[t_hat]P=Q` are verified.
- No q_index/secret leakage: the rho input is only public `(p,r,P,T_v)`; t is recovered by the child/route and independently checked by parent against `Q`.

## Reproduce

```bash
gcc -O3 -march=native prototypes/rho64_solver.c -o /tmp/rho64_solver
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python prototypes/rho64_route.py \
  --p 9223372037854778803 --A 0 --P 2956600822393573338 6122711628536858124 \
  --Q 4020367408607334044 2958899958361699228 --r 9223372043186831161
```

Receipt: `reports/s3-64bit-attack.json` (SHA-256 `e29a96a2f6f7bc723ff9f94ff29a2ea41f3a03e6a994abfdc367ce0c5e7e820c`).
