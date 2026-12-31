# s52-s133-uniform-boundary

**Status: the complete-period uniform ten-scalar interface does not cover
the actual capped S133 selector.**

On the p67/r73 fixture, over all 73 targets:

| Family | Exact rank | Support union | `D` zero counts |
|---|---:|---:|---|
| Capped S133 | 73 | 405 | `{0,1}` |
| Complete-period uniform | 10 | 70 | `{65}` |
| Joined | 73 | — | — |

The uniform family is therefore a ten-dimensional subspace inside the
rank-73 capped family.  It cannot replace the production S133 target or
feed the 65-zero scalar decoder unchanged.

This confirms the boundary left by `s51`: the ten-scalar reduction is
valid for the complete-period uniform control, while the actual S133
`c_R` path still requires its own full 405-coordinate feeder.

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s52_s133_uniform_boundary.py \
  --json-out reports/s52-s133-uniform-boundary.json
```
