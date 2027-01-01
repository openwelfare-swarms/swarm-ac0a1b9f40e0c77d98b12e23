# S3 R2 bottleneck attack: exact batch label sums, fast E[3], chunked K-coherence

- **Status:** `Verified` on canonical `p=19/r=13` and two larger exact checks (`p=67/r=73`, `p=10039/r=283`), plus exact 60 s ladder to `r=1087`; no 100x/asymptotic/256-bit claim.
- **Commit base:** `87f1183`; optimized route in `scripts/s3_b_full_route.py`; new receipts `reports/s3_b_full_route.json`, `reports/s3_b_full_route_canonical.json`, `reports/s3_b_full_route_account.json`.
- **Operation model:** one exact F2 adapter call (mul/add/sub/inv/scale) = one primitive for the primary count; exact NumPy int64 arrays are guarded by `p^3 * 6 < 2^63` (object fallback otherwise); wall includes Python/NumPy/FLINT.

## Exact changes (no semantic change)

1. **Batch three label sums:** precompute frame values `vals[u,l]`, derivative values `dvals[u,l]` for `u=0..r-1` once (`O(r)` memory), then evaluate the three required plane sums `(c, alpha, beta)` in one vectorized row-chunked pass. This replaces 3 independent `r^2` Python F2 loops with one `r^2` exact pass using the same F2 arithmetic (`_eval_labels_batch`). The factor table `y^(3Q)` is precomputed for `Q=0..floor(4(r-1)^2/r)`.
2. **Fast exact E[3]:** factor `psi_3` over `F_p` with FLINT `nmod_poly` instead of scanning `p^2` Fp2 x-coordinates when roots are not all rational; roots are sorted to match the accepted E[3] enumeration, preserving `D`/`dD` exactly. `p=2069` E[3] time drops from `13.76 s` to `0.0003 s`; result sets and ordering match accepted enumeration on `p=19,67,1033,2069`.
3. **Chunked exact K-coherence:** value and derivative checks iterate row chunks (`chunk=64`) and build references per chunk; bounded memory `O(chunk*r)`, exact equality verified (`K_bad_pairs=0`, `derivative_bad_pairs=0`). This prevents multi-GB allocation for larger r.

## Exact verification / ratio

- Canonical `p=19/r=13`: 21/21 keys exact; `D/dD` exact vs deep; `K` exact; `t_hat=7`, `[t_hat]P=Q`; both negative controls fail (`negative_nonisotropic`, `negative_mu`).
- Larger exact checks: `p=67/r=73` and `p=10039/r=283` D/dD/K exact vs deep (with fast norm_W), all keys exact; no `q_index` (`null`).
- Canonical F2 all-five: **440,167 -> 27,702 = 15.889x** (baseline wall-dependent; account receipt same-process ratio `8.50x`); all retained stages and exact checks included. This is the optimized full-route adapter count on the same canonical instance, not a cryptographic bit claim.
- 60 s isolated child ladder: **15/15 pass**, total **21.60 s**, max verified prime-subgroup order **r=1087 (11 bits)** at `p=1033/r=1087` (child 9.25 s), peak child RSS 156,308 KiB. The prior route took ~67 s on `p=1033/r=1087`; new route passes that rung in ~6–9 s (measured child 9.25 s under ladder), a concrete reduction of the identified bottleneck. No extrapolation beyond verified rungs.

## Remaining obstruction

`O(r^2)` plane-label arithmetic and K-coherence remain quadratic in r for a single full-route pass (only constants/constant factors improved, plus E3 quadratic scan removed); public P table remains `O(r)`. No asymptotic or 256-bit claim. `p=5011/r=4993` exact route test still exceeded 100 s / high memory before chunking; no claim for r beyond 1087 within 60 s.

## Reproduce

```bash
source /home/majorplayer/Projects/owf-curve-setup/env.sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s3_b_full_route.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s3_b_full_route.py --ladder --seconds 60
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s3_b_full_route_account.py
```
