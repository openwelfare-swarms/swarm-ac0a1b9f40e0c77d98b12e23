# s47-uniform-support-scale

**Status: across 20 p313 target representatives, the uniform 405 vector
has the same 70-coordinate per-target support as p67: 6 value + 16 in each
of four variation channels.**

This makes the required p64 output interface explicit: the consumer only
needs those 70 coordinates per target, although all five channels remain
necessary for scalar recovery.

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s47_uniform_support_scale.py \
  --json-out reports/s47-uniform-support-scale.json
```

Artifacts:

- `scripts/s47_uniform_support_scale.py`
- `reports/s47-uniform-support-scale.json`
