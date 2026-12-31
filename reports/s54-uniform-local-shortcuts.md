# s54-uniform-local-shortcuts

**Status: the ten complete-period scalar outputs are not cheap local
functions of the target frame and do not obey a constant recurrence of
order at most ten.**

On the p67 target family, the 405-output family is ten-dimensional.  For
the first 100 p313 targets the same dimension holds.  In both fields,
the degree-at-most-two monomials of `(F(t), dF(t))` have rank 24, while
adjoining the ten outputs raises the rank to 34:

| Field | Frame-feature rank | Joined rank | Output rank |
|---|---:|---:|---:|
| p67 | 24 | 34 | 10 |
| p313 | 24 | 34 | 10 |

Thus the ten output coordinates occupy a new ten-dimensional block, not
a subspace of the local quadratic target-frame features.

For all orders `1..10`, the constant-coefficient shift systems on the
ten p67 output sequences have `rank(A)=order` and
`rank([A|b])=order+1`; every tested recurrence is inconsistent.

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s54_uniform_local_shortcuts.py \
  --json-out reports/s54-uniform-local-shortcuts.json
```
