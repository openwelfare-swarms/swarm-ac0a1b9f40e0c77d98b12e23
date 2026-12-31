# s45-uniform-output-rank

**Status: all 73 complete-period uniform p67 405-vectors span a
10-dimensional subspace over `F₆₇` (derivatives alone: rank 8; value alone:
rank 2).**

The 73 target vectors therefore provide at most ten independent global
sums.  The ten basis targets selected by exact row elimination are

```text
[0, 1, 2, 3, 4, 5, 6, 7, 8, 10].
```

This is a concrete dimensional compression of the global output family:
any target 405-vector is a linear combination of these ten vectors.
The remaining task is to lift the same basis computation to the p64
target family and charge the ten global sums.

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s45_uniform_output_rank.py \
  --json-out reports/s45-uniform-output-rank.json
```

Artifacts:

- `scripts/s45_uniform_output_rank.py`
- `reports/s45-uniform-output-rank.json`
