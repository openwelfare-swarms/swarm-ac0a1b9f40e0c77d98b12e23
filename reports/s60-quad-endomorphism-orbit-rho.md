# s60-quad-endomorphism-orbit-rho

**Status: a fresh public-input 64-bit scalar was recovered in
`379,447,552` updates and `21.78 s`, about 3.00x fewer updates than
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
updates = 379,447,552
wall = 21.78 s
peak RSS = 65,632 KiB
```

The matched rho baseline is `1,138,695,161` steps and `193.71 s`.

A second fresh recovery at seed 13 verified
`t_hat=5363532663318536572` with `[t_hat]P=Q` in
`491,895,040` updates and `28.05 s`.

The complete fourteen-seed sequence is:

| Seed | Found | Updates | Wall (s) |
|---:|---|---:|---:|
| 1 | yes | 379,447,552 | 21.78 |
| 2 | no | 716,800,000 | 41.38 |
| 3 | no | 716,800,000 | 41.35 |
| 4 | no | 716,800,000 | 41.26 |
| 5 | no | 716,800,000 | 41.04 |
| 6 | no | 716,800,000 | 41.51 |
| 7 | no | 716,800,000 | 41.29 |
| 8 | no | 716,800,000 | 41.12 |
| 9 | no | 716,800,000 | 41.06 |
| 10 | no | 716,800,000 | 41.37 |
| 11 | no | 716,800,000 | 41.10 |
| 12 | no | 716,800,000 | 41.24 |
| 13 | yes | 491,895,040 | 28.05 |
| 14 | no | 716,800,000 | 41.67 |

The table reports the shorter 350,000-step budget.  Seeds 2, 3 and 4
were then extended to the largest whole-thread boundary below the rho
ceiling:

```text
556,003 thread steps x 2,048 walks = 1,138,694,144 updates.
```

| Seed | Full-cap result | Updates | Wall (s) |
|---:|---|---:|---:|
| 2 | recovered | 1,031,676,672 | 58.88 |
| 3 | recovered | 728,846,080 | 41.81 |
| 4 | missed | 1,138,694,144 | 65.27 |

Thus four distinct fresh scalars have been verified below the ceiling
(`seeds 1,2,3,13`).

All successful results are independently verified by the Python
wrapper's `[t_hat]P=Q` check.  Before launching the solver, the wrapper
also verifies that the 24 factors are distinct and that `μ=1−λ` acts
consistently on both `P` and `Q`.  This is an endomorphism-orbit collision
comparator, not the K-law algebraic gate.

An additional process, `s60_verify_public.py`, reads only the public
report and does not read the harness secret.  It confirms:

```text
[t_hat]P = Q                 true
[t_hat+1]P != Q              true
corrupted Q.x is off curve   true
mu action on P               true
24-element orbit             true
```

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
- `scripts/s60_verify_public.py`
- `reports/s60-quad-endomorphism-orbit-rho.json`
- `reports/s60-quad-endomorphism-orbit-sweep.json`
- `reports/s60-full-ceiling-extensions.json`
- `reports/s60-public-verify.json`
- `reports/s60-public-verify-seed13.json`
- `reports/s60-public-verify-seed2.json`
- `reports/s60-public-verify-seed3.json`
