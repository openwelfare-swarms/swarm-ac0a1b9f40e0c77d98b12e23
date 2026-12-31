# s60-quad-endomorphism-orbit-rho

**Status: a fresh public-input 64-bit scalar was recovered in
`384,745,984` updates and `22.01 s`, about 2.96x fewer updates than
the matched rho ceiling.**

The canonical orbit uses the six units and four powers of
`μ = 1 - λ`:

```text
{±λ^j μ^k : 0 <= j < 3, 0 <= k < 4}
```

This gives 24 distinct canonical images.  Applying each additional μ
costs one point addition, so the walk pays three extra additions per
state while reducing the canonical state space to `r/24`.

## Winning fresh recovery

```text
t_hat = 1164115433906158533
[t_hat]P = Q: true
updates = 384,745,984
wall = 22.01 s
peak RSS = 65,324 KiB
```

The matched rho baseline is `1,138,695,161` steps and `193.71 s`.

The complete six-seed sequence is:

| Seed | Found | Updates | Wall (s) |
|---:|---|---:|---:|
| 1 | yes | 384,745,984 | 22.01 |
| 2 | no | 716,800,000 | 41.38 |
| 3 | no | 716,800,000 | 41.35 |
| 4 | no | 716,800,000 | 41.26 |
| 5 | no | 716,800,000 | 41.04 |
| 6 | no | 716,800,000 | 41.51 |

All successful results are independently verified by the Python
wrapper's `[t_hat]P=Q` check.  This is an endomorphism-orbit collision
comparator, not the K-law algebraic gate.

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s60_quad_endomorphism_orbit_rho.py \
  --seed 1 --max-steps 350000 --timeout 60
```

Artifacts:

- `scripts/s60_quad_endomorphism_orbit_rho.c`
- `scripts/s60_quad_endomorphism_orbit_rho.py`
- `scripts/s60_quad_endomorphism_orbit_sweep.py`
- `reports/s60-quad-endomorphism-orbit-rho.json`
- `reports/s60-quad-endomorphism-orbit-sweep.json`
