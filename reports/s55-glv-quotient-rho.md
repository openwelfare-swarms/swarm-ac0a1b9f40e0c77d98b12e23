# s55-glv-quotient-rho

**Status: the canonical quotient walk recovers a fresh public-input
64-bit scalar, but does not improve the prior six-orbit comparator or
the rho update-count ceiling.**

This comparator canonicalizes every walk state under the six-element
CM automorphism orbit, stores distinguished points persistently, and
continues each walk after a distinguished-point hit.  The earlier
comparator canonicalized only the distinguished endpoint; its short
segments lost intersections after restart.

## Measured fresh recovery

The solver received only public `(p,A,B,P,Q)` plus the public
automorphism data:

```text
t_hat = 4937772249435845479
[t_hat]P = Q: true
updates = 6,158,589,184
wall = 78.36 s
peak RSS = 65,328 KiB
DPs seen = 93,640
collision hits = 1
```

The prior `s33` comparator recovered a different fresh scalar in
`3,828,259,072` updates and `39.85 s`.  The matched rho baseline is
`1,138,695,161` steps and `193.71 s`.

Thus this implementation beats the rho **wall time** but not its
update count, and is slower than the prior comparator.  The hypothesis
that canonicalizing every state automatically reduces the collision
work is therefore refuted for this walk implementation; it remains a
validated comparison solver only.

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s55_glv_quotient_rho.py \
  --seed 123 --max-steps 5000000 --timeout 180
```

Artifacts:

- `scripts/s55_glv_quotient_rho.c`
- `scripts/s55_glv_quotient_rho.py`
- `reports/s55-glv-quotient-rho.json`
