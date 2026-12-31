# s36-target-weight-injectivity

**Status: in the value channel alone, the capped S133 signed weight is
target-injective (73/73 distinct), while the uniform plane weight has only
three distinct outputs (class sizes 17, 28, 28). The full 405 uniform
target is separately shown to be scalar-bearing in `s42`.**

## 1. Control

Using the actual p67 frame and the public four-form orbit

```text
L_i(t) = (av_i + t*bv_i, aw_i + t*bw_i),  t in Z_73,
```

the script evaluates the 81-coordinate value tensor for:

1. the production capped S133 weight
   `[0,63] - [129,192]`, `||x||² <= 90,112`;
2. the auxiliary uniform weight `1` on `[0,r)^2`.

## 2. Results

| Weight | Distinct 81-vectors over 73 targets |
|---|---:|
| capped S133 signed | **73 / 73** |
| uniform `[0,r)^2` | **3 / 73** |

The uniform classes have sizes `17, 28, 28`.  This proves only that the
value channel alone is insufficient for the uniform target; the four
derivative channels recover all 72 nonzero scalars in `s42`.

## 3. Consequence

This is a value-channel control, not a selector-convention decision.

## 4. Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s36_target_weight_injectivity.py \
  --json-out reports/s36-target-weight-injectivity.json
```

Artifacts:

- `scripts/s36_target_weight_injectivity.py`
- `reports/s36-target-weight-injectivity.json`
