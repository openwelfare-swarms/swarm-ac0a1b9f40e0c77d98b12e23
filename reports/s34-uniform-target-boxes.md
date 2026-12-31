# s34-uniform-target-boxes

**Status: the exact `[0,r)^2` scalar target is decomposed into 49 base-64
radix boxes and the corresponding uniform-weight p67 control recovers
`t_hat=3` with zero 405-coordinate mismatches. This fixes the target-weight
convention before the global p64 sum.**

## 1. Exact p64 radix partition

The eleven base-64 digits of `r` are

```text
[57, 60, 55, 26, 57, 5, 0, 0, 0, 0, 8].
```

The interval `[0,r)` partitions into seven disjoint digit boxes, and
`[0,r)^2` into their `7²=49` Cartesian products.  The sum of their integer
volumes is exactly `r`, and each of seven sampled residues lies in exactly
one box.

Thus, after reducing each box modulo `r`, the summed residue weight on the
plane is identically `1`.  This is a different object from the single
`[0,64)^22` box sampled in `s31`; that box has nontrivial residue
multiplicities.

## 2. p67 scalar control

For the p67/r73 table, the uniform-weight plane sum has 405 coordinates and
satisfies:

| Check | Result |
|---|---:|
| even-depth prepull coordinate parity | `0 / 405` |
| recovered scalar | `3` |
| `[3]P = Q` | `true` |

The p67 uniform value and four derivative channels are carried through the
same scalar readout, confirming that the uniform target is the one consumed
by scalar recovery.

## 3. Consequence

The global p64 target is the complete-period sum with weight one.  It is
not necessary to materialize the pseudo-random signed-cap weight sampled
in `s31` for every plane point.  The remaining optimization is to evaluate
this uniform plane sum (equivalently the 49 boxes) and feed it through the
verified p64 `K_D` consumer below the field-gate ceiling.

## 4. Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s34_uniform_target_boxes.py \
  --json-out reports/s34-uniform-target-boxes.json
```

Artifacts:

- `scripts/s34_uniform_target_boxes.py`
- `reports/s34-uniform-target-boxes.json`
