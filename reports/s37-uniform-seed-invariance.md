# s37-uniform-seed-invariance

**Status: over all 1,152 admissible p67 value seeds for the fixed K and
fixed four forms, the uniform-plane 81-coordinate tensor is identically
one vector:**

```text
[27, 13, 13, 13, 13] at indices [0,13,31,37,39,80].
```

This confirms that the auxiliary uniform sum is a K/forms invariant, not
a target-bearing weight. The target-bearing object remains the capped
S133 signed selector checked in `s36`.

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s37_uniform_seed_invariance.py \
  --json-out reports/s37-uniform-seed-invariance.json
```

Artifacts:

- `scripts/s37_uniform_seed_invariance.py`
- `reports/s37-uniform-seed-invariance.json`
