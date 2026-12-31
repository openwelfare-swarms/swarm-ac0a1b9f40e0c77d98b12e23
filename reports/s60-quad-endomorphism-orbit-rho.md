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

The complete six-seed sequence is:

| Seed | Found | Updates | Wall (s) |
|---:|---|---:|---:|
| 1 | yes | 379,447,552 | 21.78 |
| 2 | no | 716,800,000 | 41.38 |
| 3 | no | 716,800,000 | 41.35 |
| 4 | no | 716,800,000 | 41.26 |
| 5 | no | 716,800,000 | 41.04 |
| 6 | no | 716,800,000 | 41.51 |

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
- `reports/s60-public-verify.json`
