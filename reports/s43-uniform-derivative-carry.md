# s43-uniform-derivative-carry

**Status: on the p67 uniform-plane target, the value-only block has 3
distinct vectors, while the four separate derivative blocks have 72/72
distinct vectors and determine every nonzero scalar target.**

The complete nonzero support is:

| Channel | Nonzero coordinates |
|---|---:|
| value | 6 |
| variation 1 | 16 |
| variation 2 | 16 |
| variation 3 | 16 |
| variation 4 | 16 |
| total | **70** |

Thus any p64 implementation that evaluates a value-only shortcut is not
enough; the four derivative channels must be carried.

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s43_uniform_derivative_carry.py \
  --json-out reports/s43-uniform-derivative-carry.json
```

Artifacts:

- `scripts/s43_uniform_derivative_carry.py`
- `reports/s43-uniform-derivative-carry.json`
