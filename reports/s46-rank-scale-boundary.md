# s46-rank-scale-boundary

**Status: the p67 rank-10 and 20-cross-ratio counts are finite-size
phenomena, not constants for p64.**

For the actual quaternion-basis four-form family, the number of distinct
cross-ratios is `(r+7)/4`:

| `r` | distinct cross-ratios | fiber histogram |
|---:|---:|---|
| 13 | 5 | `1×1, 2×2, 4×2` |
| 73 | 20 | `1×1, 2×2, 4×17` |
| 349 | 89 | `1×1, 2×2, 4×86` |
| 409 | 104 | `1×1, 2×2, 4×101` |

On p313/r349, the first 20 uniform 405 vectors already have exact rank
**17**, so the p67 rank-10 bound cannot be promoted to p64.

The p67 rank-10 result remains a valid finite compression; this artifact
records its scaling limit.

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s46_rank_scale_boundary.py \
  --json-out reports/s46-rank-scale-boundary.json
```

Artifacts:

- `scripts/s46_rank_scale_boundary.py`
- `reports/s46-rank-scale-boundary.json`
