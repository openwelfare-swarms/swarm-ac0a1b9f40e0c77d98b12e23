# s65-short-box-decomposition

**Status: Verified decomposition of the p64 correction interval into 190
disjoint mixed-radix boxes, and the corner into 36,100 product boxes.**

The short interval is `[0, Delta)` with

```text
Delta = 50,656,442,824 = [8,39,63,22,11,47]_64.
```

Write a number by its highest digit at which it first falls below `Delta`.
That digit has one fixed value from `0` through `d_q-1`, and every lower
digit is free in `[0,64)`.  This gives exactly

```text
8 + 39 + 63 + 22 + 11 + 47 = 190
```

disjoint boxes covering `[0, Delta)`.  Their volumes sum exactly to
`Delta`; the ordered prefix intervals have no gap or overlap.

Consequently the two-dimensional corner has an exact cover by
`190^2 = 36,100` product boxes.  Every box still has at most six active
base-64 positions per axis; no coefficient matrix or kernel is formed.

This is a structural reduction, not a sub-ceiling gate claim.  The next
step is to contract these mixed-radix boxes directly with the K-law.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_short_box_decomposition.py
```
