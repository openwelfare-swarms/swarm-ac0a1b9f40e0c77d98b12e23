# s42-uniform-full405-recovery

**Status: the full 405-coordinate uniform-plane target recovers every
nonzero p67 scalar. There are 72/72 distinct full vectors, 65 zero D
labels in every case, and `[t_hat]P = Q` for all targets.**

## 1. Resolution of the value-only ambiguity

The uniform-plane sum has only **three** distinct value-only 81-vectors
over the 72 nonzero targets.  However, the four separate derivative
channels make the complete 405-vector injective over the same target set:

```text
value-only vectors:       3
full 405 vectors:        72
nonzero targets checked: 72
```

## 2. End-to-end scalar decoder

For each `t=1,...,72`, the script:

1. forms the target-dependent four public linear forms;
2. sums the 81 value coordinates and all four separate variation channels
   over the entire `73²` plane;
3. applies the existing `405 -> D/dD` contraction;
4. verifies exactly 65 zero `D` labels;
5. runs `recover_from_DdD` and checks `t_hat=t` and `[t_hat]P=Q`.

All 72 cases pass.  The zero-label count is `{65}` for every nonzero
target.

This supersedes the value-only interpretation in `s36`: the uniform-plane
target is scalar-bearing through its derivative channels and cannot be
dismissed from the value channel alone.

For comparison, the same value-channel contraction on the capped signed
weight gives only `{0,1}` zero `D` labels, and the `[0,64^11)^22` literal
box gives `{0,2}`.  Neither reaches the 65 zeros required by
`recover_from_DdD`; only the uniform target does.

## 3. Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s42_uniform_full405_recovery.py \
  --json-out reports/s42-uniform-full405-recovery.json
```

Artifacts:

- `scripts/s42_uniform_full405_recovery.py`
- `reports/s42-uniform-full405-recovery.json`
