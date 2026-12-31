# s38-capped-seed-dependence

**Status: the production capped S133 aggregate depends on the actual frame
seed. Over all 1,152 admissible p67 value seeds for fixed K/forms, all
1,152 81-vectors are distinct and their span has rank 81.**

This rules out the tempting shortcut of replacing the actual seed by a
fixed representative K-only frame.  It contrasts directly with the
auxiliary uniform sum in `s37`, which produced one vector for all seeds.

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s38_capped_seed_dependence.py \
  --json-out reports/s38-capped-seed-dependence.json
```

Artifacts:

- `scripts/s38_capped_seed_dependence.py`
- `reports/s38-capped-seed-dependence.json`
