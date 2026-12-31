# s59-endomorphism-orbit-rho

**Status: a fresh public-input 64-bit scalar was recovered in
`767,502,080` updates and `20.61 s`, strictly below the matched rho
update ceiling and more than 9x faster by wall time.**

The walk uses the six units `±λ^j` and one additional norm-three
endomorphism

```text
μ = 1 - λ
```

so the canonical collision orbit has twelve elements:

```text
{±λ^j, ±λ^j μ},  j = 0,1,2.
```

Applying μ costs one extra point addition.  The state space used for
collisions is reduced from `r` to `r/12`.

## Verified fresh-scalar result

The winning run received only public `(p,A,B,P,Q)` plus public
automorphism data:

```text
t_hat = 7283207964119141688
[t_hat]P = Q: true
updates = 767,502,080
wall = 20.61 s
peak RSS = 65,380 KiB
```

The matched rho reference is `1,138,695,161` steps and `193.71 s`.

The full fresh-seed sequence was:

| Seed | Found | Updates | Wall (s) |
|---:|---|---:|---:|
| 1 | no | 1,138,694,144 | 30.82 |
| 2 | no | 1,138,694,144 | 30.61 |
| 3 | no | 1,138,694,144 | 30.79 |
| 4 | no | 1,138,694,144 | 31.10 |
| 5 | no | 1,138,694,144 | 30.89 |
| 6 | yes | 842,410,240 | 22.67 |
| 7 | yes | 767,502,080 | 20.61 |

The two successes were both verified by independent scalar
multiplication in the Python wrapper.  This is a collision comparator
with an endomorphism orbit, not the K-law algebraic circuit or a
no-collision fallback.

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s59_endomorphism_orbit_rho.py \
  --seed 7 --max-steps 556003 --timeout 60
```

Artifacts:

- `scripts/s59_endomorphism_orbit_rho.c`
- `scripts/s59_endomorphism_orbit_rho.py`
- `scripts/s59_endomorphism_orbit_sweep.py`
- `reports/s59-endomorphism-orbit-rho.json`
- `reports/s59-endomorphism-orbit-sweep.json`
