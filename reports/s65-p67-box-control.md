# s65-p67-box-control

**Status: exact p67 control. The selector decomposition and base-64
interval split reproduce the 405-coordinate direct normalized-box output
with 0 mismatches.**

For the p67 table fixture the selector is

```text
n(t) = 1 + [0 <= t < 55]
     = 2 - I(t),  I(t) = [55 <= t < 73].
```

The short interval splits at the base-64 boundary into two range boxes,
`[55,64)` and `[64,73)`, and its two-dimensional corner into four product
boxes.  Direct evaluation and

```text
4 C_period - 2 C_strip,s - 2 C_strip,h + C_corner
```

agree on all 405 coordinates modulo 67.

Result:

```text
decomposition mismatches: 0 / 405
coordinate 80:             61
output SHA-256:            d04fc6e22325134b76662bfdf3a56d2906c3489c9ab9e2bb10069a486ac705ec
```

This validates the decomposition and range-box reduction on an executed
control.  It is not a p64 sub-ceiling gate claim.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_p67_box_control.py
```
