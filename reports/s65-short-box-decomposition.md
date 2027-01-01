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

For the formal two-coordinate shrinking recursion, the six side lengths
give:

| box length | shrinking steps `l` | variables `m=1+2(l+1)` | final bound |
|---:|---:|---:|---:|
| 50,465,865,728 | 7 | 17 | 416 |
| 184,549,376 | 7 | 17 | 300 |
| 5,767,168 | 6 | 15 | 342 |
| 258,048 | 5 | 13 | 375 |
| 2,496 | 3 | 9 | 373 |
| 8 | 0 | 3 | 16 |

Thus no compact correction box requires more than seven shrinking steps
or 17 formal variables. This is the first bounded interface for the
direct K-law contraction; it is not yet a complete gate ledger.

### Support-directed mask ledger

The base-64 expansion of `r` is

```text
r = [57,60,55,26,57,5,0,0,0,0,8]_64.
```

Using the same compact prefix decomposition, `[0,r)` has seven range
boxes, with active-digit counts `11,6,5,4,3,2,1`.  If a box has `a`
active base-64 coordinates, its support mask has at most `2^a`
possibilities.  The exact sums over the six support-directed halving
levels (`64 -> 32 -> ... -> 1`) are:

| Component | Masks per level | Mask-level records over 6 levels |
|---|---:|---:|
| short axis | 126 | 756 |
| full `r` axis | 2,174 | 13,044 |
| corner | 15,876 | 95,256 |
| strip | 273,924 | 1,643,544 |
| complete period | 4,726,276 | 28,357,656 |

These are exact addressing-interface counts, not yet field-gate counts.
They show that the compact cover removes the previous multi-billion mask
materialization scale.

After expanding the selector decomposition
`64*period - 8*strip_s - 8*strip_h + corner`, the total is exactly

```text
per support level:  4,726,276 + 2*273,924 + 15,876 = 5,290,000
all six levels:     6 * 5,290,000              = 31,740,000
```

mask-level records.  Against the p64 ceiling, after charging the dense
405 readout (`19,845` gates), this leaves an average allowance of
`35,875088...` field gates per mask-level record.  That is the concrete
per-record budget the direct contraction must meet; it is not yet proved.

A one-scalar-array Walsh transform over the active mask bits is charged
exactly by summing `a*2^a` over boxes with `a` active bits.  After the
selector decomposition (`period + 2 strips + corner`), it costs:

| Component | Walsh gates per level | Six levels |
|---|---:|---:|
| Corner | 161,784 | 970,704 |
| One strip | 4,315,128 | 25,890,768 |
| Period | 100,743,160 | 604,458,960 |
| **Total** | **109,535,200** | **657,211,200** |

Charging that transform and the dense readout leaves
`481,464,116` gates, or `15.169001...` gates per mask-level record, for
all K-law feature construction, scalar products, selector feeding and
accumulation.  This assumes a single scalar mask array per support level;
proving that one array suffices is part of the remaining contraction.

For comparison, one dense 22-bit Walsh sweep costs

```text
22 * 2^22 = 92,274,688 gates.
```

The full ceiling is only `12.340276...` dense sweeps.  Twelve sweeps plus
the dense readout leave `31,379,060` gates; the archived 13-sweep route
costs `1,199,570,944`, exceeding the ceiling by `60,875,783`.  Thus the
direct graph must eliminate at least one full 22-bit sweep, and fit all
remaining coefficient setup into the 31.4m-gate margin.

The exact mask-popcount distributions per level are:

```text
short axis : [6,21,35,35,21,7,1]
full axis  : [7,32,90,200,351,469,463,330,165,55,11,1]
corner     : [36,252,861,1890,2947,3416,3001,2002,1001,364,91,14,1]
```

The strip has 18 popcount classes from 0 through 17; the complete period
has 23 classes from 0 through 22.  The largest individual period class is
popcount 11 with `742,572` masks per level.

This is a structural reduction, not a sub-ceiling gate claim.  The next
step is to contract these mixed-radix boxes directly with the K-law.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_short_box_decomposition.py
```
