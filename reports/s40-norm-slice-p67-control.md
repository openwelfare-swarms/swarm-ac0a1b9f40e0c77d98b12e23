# s40-norm-slice-p67-control

**Status: the p67 independent S133 weight is reproduced exactly by the
norm-slice factorization `g = Mᵀ P M` (0 / 5,329 mismatches).**

Here `M_a(s)` is the signed eleven-digit half distribution and
`P_{ab}=1[a+b≤90,112]`.  The reconstructed matrix is obtained by a single
matrix product of `M` with reversed cumulative sums, matching the stored
`s23` matrix entry by entry.

This verifies the rank-bound interface of `s39` on the actual fixture and
makes the norm-slice representation available as the next compressed
feeder candidate.

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s40_norm_slice_p67_control.py \
  --json-out reports/s40-norm-slice-p67-control.json
```

Artifacts:

- `scripts/s40_norm_slice_p67_control.py`
- `reports/s40-norm-slice-p67-control.json`
