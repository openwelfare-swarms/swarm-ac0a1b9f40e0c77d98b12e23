# s65-sparse-top-state-count

**Status: exact top-interface state count for the compact sparse-Walsh
radix route.**

The compact selector boxes have Walsh support size at most four. Summed
over the support-size census:

| component | frequency records |
|---|---:|
| short axis | 10 |
| full axis | 11 |
| corner | 100 |
| one strip | 110 |
| complete period | 121 |

After the final selector decomposition
`64*period - 8*strip_x - 8*strip_y + corner`, one support level has

```text
121 + 2*110 + 100 = 441
```

character records are available at each support level. The frequency
choice is retained across all six levels, so a box with Walsh support
size `s` has `s^6` combined character leaves:

```text
period: 9*1^6 + 24*2^6 + 16*4^6 = 67,081
strip:  6*1^6 + 20*2^6 + 16*4^6 = 66,822
corner: 4*1^6 + 16*2^6 + 16*4^6 = 66,564
```

After `64*period - 8*strip_x - 8*strip_y + corner` the exact combined
record count is

```text
67,081 + 2*66,822 + 66,564 = 267,289 records.
```

With the verified 81-entry value-state reduction, the top interface
therefore carries

```text
267,289 * 81 = 21,650,409 field entries,
```

instead of the dense D=64 companion tensor's 1,358,954,496 entries.
This leaves **1,117,044,752 gates** after the top value interface for
all K transition arithmetic, character setup, addressing and readout.

This resolves the dense-state memory obstruction at the top level. The
remaining task is to charge and execute the sparse K transitions between
these character records.
