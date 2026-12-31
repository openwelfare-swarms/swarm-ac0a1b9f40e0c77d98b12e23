# s49-uniform-scalar-classes

**Status: the uniform value-channel scalar is not a single sextic-twist
trace. Across four fixtures it takes the form `{0, +C, -C}` and is
distinct from every one of the six CM twist traces.**

| `(p,r)` | nonzero value class `±C` | sextic twist traces mod `p` |
|---|---:|---|
| `(19,13)` | `±5` | `{1,7,8,11,12,18}` |
| `(67,73)` | `±27` | `{5,11,16,51,56,62}` |
| `(313,349)` | `±4` | `{13,22,35,278,291,300}` |
| `(379,409)` | `±100` | `{8,29,37,342,350,371}` |

This rules out using one Frobenius/sextic-twist trace directly as the
uniform value scalar. The value channel is still a separate character-sum
invariant.

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s49_uniform_scalar_classes.py \
  --json-out reports/s49-uniform-scalar-classes.json
```

Artifacts:

- `scripts/s49_uniform_scalar_classes.py`
- `reports/s49-uniform-scalar-classes.json`
