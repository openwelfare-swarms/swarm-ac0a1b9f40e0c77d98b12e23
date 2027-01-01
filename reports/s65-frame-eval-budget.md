# s65-frame-eval-budget

**Status: one p64 frame value+tangent pair from K and the public seed can
be evaluated in 18,816 gates by a bit-specialized Lucas ladder. The
remaining 4,423,756-gate setup margin covers at most 235 distinct frame
points.**

The supplied p64 K has 48 nonzeros.  A fixed output-column slice costs:

```text
column 0: 39 gates
column 1: 39 gates
column 2: 40 gates
```

Doubling uses column 2 because `F(0)=(0,0,1)`.  Adjacent-index addition
uses any nonzero pivot column of `F(1)` (at most 40 gates), then extracts
the first factor from the rank-one column using the shared inverse of
the pivot.

Per bit of a bit-specialized Lucas ladder:

| Stage | Gates |
|---|---:|
| `V(F)`, `dV(F,dF)` for two adjacent states | 42 |
| Six K-column contractions (value + two derivative calls, once for doubling and once for addition) | 240 |
| Rank-one extraction with known `F(1),dF(1)` | 12 |
| **Per bit** | **294** |

The index has 64 bits, so one frame value+tangent pair costs

```text
64 * 294 = 18,816 gates.
```

With a 1,000-gate shared-inverse allowance, the remaining 4,423,756-gate
setup margin covers

```text
floor((4,423,756 - 1,000) / 18,816) = 235
```

distinct frame points.

This closes frame preparation if the final direct contraction addresses
at most 235 distinct permutation/symmetry representative rows.  It does
not yet prove that bound; 236 or more distinct rows would require a
cheaper row-evaluation schedule or a larger WHT saving.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_frame_eval_budget.py
```
