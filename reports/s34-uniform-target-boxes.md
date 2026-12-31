# s34-uniform-target-boxes

**Status: the `[0,r)^2` plane is decomposed into 49 base-64 radix boxes.
The uniform-weight p67 control recovers `t_hat=3` with zero 405-coordinate
mismatches, and `s42` extends this to all 72 nonzero p67 targets via the
four separate derivative channels.**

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
plane is identically `1`.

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

## 3. Scope

The uniform plane sum has only three distinct value-only tensors on p67,
but its full 405 vector includes the four derivative channels and is
scalar-bearing: `s42` recovers all 72 nonzero targets.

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
