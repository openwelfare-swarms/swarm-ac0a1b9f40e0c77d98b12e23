# s65-p64-selector-contract

**Status: the p64 final-output selector has been reduced exactly to one
constant complete-period term, two equal short-strip terms and one short
corner box. The remaining correction uses six base-64 digits per axis.**

After the auxiliary cancellation, the final two-axis weight is

```text
n(s)n(h),  n(t) = 7 + [0 <= t < B],
B = 64^11 - 7r = 9,223,371,992,530,388,337.
```

Equivalently, with `I(t)=[r-Delta <= t < r]`,

```text
n(s)n(h) = 64 - 8 I(s) - 8 I(h) + I(s) I(h),
Delta = r - B = 50,656,442,824.
```

The deficit is

```text
Delta = 8 (r - 2^63)
      = 50,656,442,824
      = 8 + 39*64 + 63*64^2 + 22*64^3 + 11*64^4 + 47*64^5.
```

Only six base-64 digits occur. Hence the final 405-coordinate vector splits
as

```text
64 * C_period - 8 * (C_strip_x + C_strip_y) + C_corner,
```

where both strips have thickness `Delta` and the corner is
`[r-Delta,r)^2`.

The normalized p64 forms and alignment were also checked directly:
`(c,d)=(3554029309073493841,8637297809212148540)`,
`c^2+d^2=-1 mod r`, and the 24-element signed/scalar stabilizer remains.

No sub-ceiling gate claim is made yet. The exact remaining object is the
six-digit transfer for the short strip and corner together with the
constant complete-period term.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_p64_selector_contract.py
```
