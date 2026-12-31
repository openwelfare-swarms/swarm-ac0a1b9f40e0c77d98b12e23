# s44-cross-ratio-value-classes

**Status: the p67 uniform value channel factors through 20 cross-ratios
of the four forms. Each cross-ratio fiber has one constant value-channel
output; the three possible values are `0`, `27`, and `40`.**

The 20 cross-ratio fibers consist of:

- one fiber of size 1;
- two fibers of size 2;
- seventeen fibers of size 4.

The value channel is constant on every fiber, while the target classes
have counts `17`, `28`, and `28`. This identifies the projective
cross-ratio as the correct finite invariant for the uniform value sum
and provides a route to replace its `r²` evaluation by an invariant
lookup; the four derivative channels still carry the full target
distinction.

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s44_cross_ratio_value_classes.py \
  --json-out reports/s44-cross-ratio-value-classes.json
```

Artifacts:

- `scripts/s44_cross_ratio_value_classes.py`
- `reports/s44-cross-ratio-value-classes.json`
