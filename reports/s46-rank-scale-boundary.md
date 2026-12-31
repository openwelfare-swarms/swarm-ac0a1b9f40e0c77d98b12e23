# s46-rank-scale-boundary

**Status: the cross-ratio count scales as `(r+7)/4`, but the complete
uniform 405 family keeps exact rank 10 over all 349 p313/r349 targets.**

This corrects the earlier rank-17 observation.  The shared
`s27.k_order_to_product` reorder reduced values modulo 67, even when the
caller supplied elements of a different field.  That corrupted the p313
405 vectors before their rank was taken.  The reorder now preserves its
already-reduced input field, with an explicit `312 -> 312` p313 regression
probe in `s46_rank_scale_boundary.py`.

For the actual quaternion-basis four-form family, the number of distinct
cross-ratios is `(r+7)/4`:

| `r` | distinct cross-ratios | fiber histogram |
|---:|---:|---|
| 13 | 5 | `1×1, 2×2, 4×2` |
| 73 | 20 | `1×1, 2×2, 4×17` |
| 349 | 89 | `1×1, 2×2, 4×86` |
| 409 | 104 | `1×1, 2×2, 4×101` |

The complete p313/r349 family has exact rank **10** over all 349 targets.
Thus the 70-coordinate support and 10-dimensional output family persist
between the p67 and p313 controls; only the number of cross-ratio fibers
scales.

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
