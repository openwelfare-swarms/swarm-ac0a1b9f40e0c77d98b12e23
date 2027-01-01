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

character records. There are six support-directed levels:

```text
441 * 6 = 2,646 records.
```

With the verified 81-entry value-state reduction, the top interface
therefore carries only

```text
2,646 * 81 = 214,326 field entries,
```

instead of the dense D=64 companion tensor's 1,358,954,496 entries.
This leaves 1,138,480,835 gates after the top value interface for all
K transition arithmetic, character setup, addressing and final readout.

This resolves the dense-state memory obstruction at the top level. The
remaining task is to charge and execute the sparse K transitions between
these character records.
