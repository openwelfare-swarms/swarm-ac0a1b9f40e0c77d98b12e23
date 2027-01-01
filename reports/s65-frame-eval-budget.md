# s65-frame-eval-budget

**Status: one p64 frame value+tangent pair from K and the public seed can
be evaluated in 16,320 gates by a bit-specialized Lucas ladder using
the second-factor reflection symmetry. The remaining 4,423,756-gate
setup margin covers at most 271 distinct frame points.**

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

The K tensor obeys

```text
K(x,y)[i,j] = J_j K(y,x)[i,j],   J=(-1,-1,+1).
```

Consequently the two derivative contractions for doubling are equal in
column 2 (`J_2=+1`).  Per bit of a bit-specialized Lucas ladder:

| Stage | Gates |
|---|---:|
| `V(F)`, `dV(F,dF)` for two adjacent states | 42 |
| Five K-column slices: doubling value+one derivative, adjacent value+two derivatives | 200 |
| Doubling scale by 2 | 1 |
| Rank-one extraction with known `F(1),dF(1)` | 12 |
| **Per bit** | **255** |

The index has 64 bits, so one frame value+tangent pair costs

```text
64 * 255 = 16,320 gates.
```

With a 1,000-gate shared-inverse allowance, the remaining 4,423,756-gate
setup margin covers

```text
floor((4,423,756 - 1,000) / 16,320) = 271
```

distinct frame points.

This closes frame preparation if the final direct contraction addresses
at most 271 distinct permutation/symmetry representative rows.  It does
not yet prove that bound; 272 or more distinct rows would require a
cheaper row-evaluation schedule or a larger WHT saving.

The compact-box scalar-WHT route already recorded in the earlier ledger
provides that larger saving:

| Budget line | Gates |
|---|---:|
| Compact-box scalar WHT | 657,211,200 |
| Dense readout | 19,845 |
| Five terminal K channels | 26,954,775 |
| Remaining setup | **454,509,341** |

At 16,320 gates per frame, after the shared inverse this supports

```text
floor((454,509,341 - 1,000) / 16,320) = 27,849
```

distinct frame points.  Thus the tight 235-row limit applies only to the
minimal one-sweep fusion budget; the compact-box route leaves enough
room for roughly 28k independently evaluated frame rows before further
optimisation.

Sensitivity against the norm-slice rank ceiling `90,113`:

| Required frame rows | Allowed gates per row | Current 16,320 fits? | Required speedup |
|---:|---:|---|---:|
| 18 | 25,250,463 | yes | 1× |
| 81 | 5,611,214 | yes | 1× |
| 235 | 1,934,078 | yes | 1× |
| 6,561 | 69,274 | yes | 1× |
| 27,849 | 16,320 | yes | 1× |
| 90,113 | 5,043 | no | **3.236×** |

Thus the direct graph is already covered if it needs at most 27,849
rows.  Hitting the full `90,113` norm-slice bound requires lowering the
frame charge from 16,320 to at most 5,043 gates per value+tangent pair.

### Consecutive-row blocks

Once two adjacent frames `F(x-1),F(x)` and tangents are known, the next
frame `F(x+1)` costs one value K slice, two derivative slices and one
extraction:

```text
40 + 80 + 12 = 132 gates.
```

A block of `B` consecutive frame rows therefore starts with one 16,320
gate Lucas pair and extends by `B-1` additions at 132 gates each:

| Block size `B` | Block gates | Gates/frame |
|---:|---:|---:|
| 2 | 16,452 | 8,226.0 |
| **4** | **16,716** | **4,179.0** |
| 8 | 17,244 | 2,155.5 |
| 16 | 18,300 | 1,143.75 |
| 256 | 49,980 | 195.23 |

At block size 4 the per-frame charge is already below the 5,043-gate
threshold for covering all 90,113 norm-slice rows.  Therefore the full
bound is covered whenever the required rows can be partitioned into runs
of at least four consecutive indices; isolated rows remain at 16,320
gates each.

Scheduling all `90,113 = 4*22,528 + 1` rows as runs of four plus one
isolated row gives:

| Block size | Total for 90,113 rows | Fits 454,508,341? |
|---:|---:|---|
| 2 | 741,277,632 | no |
| 4 | **376,594,368** | **yes, 77,913,973 margin** |
| 8 | 194,252,736 | yes |
| 16 | 103,081,920 | yes |
| 256 | 17,609,280 | yes |

Thus even modest four-consecutive-row runs leave 77.9m gates after
covering the complete norm-slice row ceiling.  The remaining structural
question is whether the active residue rows supplied by the coefficient
factorization form such runs (or can be ordered into blocks by a cheap
symmetry).

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_frame_eval_budget.py
```
