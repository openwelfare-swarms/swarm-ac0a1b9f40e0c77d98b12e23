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

A coarser, equally exact cover uses one range box per nonzero base-64
position:

| leading position | fixed prefix | leading range | free lower digits |
|---:|---:|---:|---:|
| 5 | 0 | `[0,47)` | 5 |
| 4 | 50,465,865,728 | `[0,11)` | 4 |
| 3 | 50,650,415,104 | `[0,22)` | 3 |
| 2 | 50,656,182,272 | `[0,63)` | 2 |
| 1 | 50,656,440,320 | `[0,39)` | 1 |
| 0 | 50,656,442,816 | `[0,8)` | 0 |

Thus the corner needs only `6^2 = 36` range boxes.  The sum of the
radix-width statistics `2^q` over these six boxes is `63`.

This is a structural reduction, not a sub-ceiling gate claim.  The next
step is to contract these mixed-radix boxes directly with the K-law.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_short_box_decomposition.py
```
