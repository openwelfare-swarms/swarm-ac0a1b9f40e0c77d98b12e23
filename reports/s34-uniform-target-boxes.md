# s34-uniform-target-boxes

**Status: the auxiliary `[0,r)^2` plane is decomposed into 49 base-64 radix
boxes and the corresponding uniform-weight p67 control recovers `t_hat=3`
with zero 405-coordinate mismatches. This is not the production capped
S133 selector.**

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
plane is identically `1`.  This is a reference object; the production S133
c_R selector is the capped signed support sampled in `s31`:
`[0,63]-[129,192]` with `||x||^2 <= 90112`.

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

## 3. Scope of the auxiliary control

The uniform plane sum is useful as a normalization/reference control: it
has only six nonzero value coordinates on p67 and p313.  It must not be
substituted for the production capped S133 selector, whose residue weight
is nontrivial and carries the target information.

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
