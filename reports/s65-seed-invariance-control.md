# s65-seed-invariance-control

**Status: all 1,152 admissible p67 K-law seeds produce the identical
complete-period value vector. The four normalized forms satisfy the
orthogonal-design identity `sum_i L_i^T L_i = 0 mod r`, so the quadratic
frame gauge cancels from the fourfold sum.**

The executed p67 control evaluates every admissible seed frame from the
public K tensor and sums the fourfold tensor over all plane points.

Results:

```text
admissible seeds checked                      1,152
distinct complete-period value vectors       1
nonzero support values                        [27,13,13,13,13,33]
sum_i outer(L_i,L_i) mod r                    [0,0,0]
```

Changing the frame solution multiplies `F(x)` by a quadratic gauge
`d^(x^2)`.  Its fourfold product gains
`d^(L0(x)^2+L1(x)^2+L2(x)^2+L3(x)^2) = d^0 = 1` because the form
Gram sum vanishes.

The p64 normalized forms satisfy the same identity
`c^2+d^2=-1`, giving `2+2(-1)=0 mod r`. Consequently the three
independent complete-period **value** scalars depend only on K and the
forms, not on the seed.  The seed tangent still enters derivative
channels.

Reproduction:

```sh
PYTHONPATH=scripts:artifacts/prime-field-formal-source \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_seed_invariance_control.py
```
