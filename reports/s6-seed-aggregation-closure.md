# Seed aggregation closure on the actual formal maps

**Status: actual-map parity and the fixed-`F_67` schedule projection are
Verified; the generic 256-bit-field readout remains outside this closure.**

The advisor recurrence in `/tmp/advisor-seed-aggregation-result.md`
(SHA `8ced6e5e...`) was implemented on the actual `L_raw` rows of the
p67/p313/p15 fixtures.  The key structural observation is that the formal
variables are

```text
(y_0,y_1,w_0,...,w_11,z_*),
```

and the original argument is `x=y+a z_*`.  The twelve auxiliary `w`
variables therefore have **zero columns** in the actual index map.  Each
`L_raw` row `(a,b)` gives the M row

```text
(a, b, 0, ..., 0, c),
```

where `c` is the endpoint offset.  This is why the actual map is far
smaller than the advisor's worst-case diagnostic.

## Exact recurrence checks

The implementation contains two exact paths:

1. The advisor folded recurrence for `W=1`;
2. A phase-aware coupled transition tracking `u_0` so the accepted
   `check_formal` cross terms
   `(u_0+2u_1)^2+(u_last-u_0)^2` are preserved per sign seed.

For every fixture, both `m=3` and `m=15`, all four actual `L_raw` rows, and
an endpoint control:

| Fixture | Map cases | Max folded width | Max symmetric width | Max layer rank | Max `P` rank | Max coefficient support | Value / variation-1 / variation-2 mismatches |
|---|---:|---:|---:|---:|---:|---:|---:|
| p67 | 9 | `6` | `21` | `6` | `6` | `966` | `0 / 0 / 0` |
| p313 | 9 | `14` | `105` | `8` | `8` | `2,548` | `0 / 0 / 0` |
| p15 | 9 | `14` | `105` | `8` | `8` | `7,252` | `0 / 0 / 0` |

Each map case was checked at `D=1,2,4,8`.  The direct comparison uses the
active signed subsets and combinatorial zero-profile aggregation, not a
`2^m` mask table.  The advisor unweighted recurrence equals the direct
expansion on all 27 cases.  The accepted phase recurrence also matches the
direct expansion on all coefficients, values, and separate variations.

The phase-dependent `C` supports are larger than the unweighted supports
because the accepted quadratic phase varies with the sign seed.  The
largest executed supports are:

| Fixture | Max extended states | Transition M | Transition A | T layers | Coefficient support |
|---|---:|---:|---:|---:|---:|
| p67 | `9,477` | `37,992` | `34,839` | `30` | `966` |
| p313 | `9,477` | `37,992` | `34,839` | `30` | `2,548` |
| p15 | `26,973` | `88,536` | `79,551` | `222` | `7,252` |

The phase-aware path is deliberately charged more than the unweighted
advisor recurrence.  A phase mutation from `2` to `3` is detected.

## `m=15` and `m=67` schedule projections

The growing-family projection uses the actual structural bound: at box
dimension `d`, only the `d` initial coordinates and `z_*` can be nonzero.
Thus the folded scalar address count is at most
`(3^(d+1)+1)/2`, independently of the auxiliary `w` columns.

| Schedule | Active M columns | Folded width bound | Symmetric state bound | Transition bound | Fixed-`F_67` readout bound | Total field ops | Total words | Below `2^128` |
|---|---:|---:|---:|---:|---:|---:|---:|:---:|
| `m=15, D=2^24` | `3` | `14` | `903` | `28,525,770` | `28,191,759,169` | `28,220,284,939` (`2^34.716`) | `18,826,402` | YES |
| `m=67, D=2^102` | `7` | `1,094` | `5,387,403` | `10,225,245,379,269,216,114` | `176,102,301,347,329` | `10,225,421,481,570,563,443` (`2^63.149`) | `5,652,429,747,484,114` | YES |

The `m=15` row corresponds to the accepted p67/p313/p15 `d=2` formal
schedule.  The `m=67` row corresponds to the formal `d=6` schedule.  The
readout bound uses the advisor's compact reduced-value `F_67` library
(`18,409,167` stored entries and `1,351,193,683` readout operations), with
the actual map's `G` support charged separately.  The transition bounds
charge every state/bit branch and the phase-aware state width.

The missing qualification is explicit: for a generic 256-bit prime field
with `D=2^102 < p-1`, the reduced-monomial collapse of `F_67` is not
available.  An explicit `V_D⊗V_D` readout still has `b_D^2` entries, whose
log2 is about `408`.  Therefore this closure passes the **state and
fixed-field schedule gate**, but does not by itself beat rho for an
unreduced 256-bit field.

## Files and verification

- `scripts/s6_seed_aggregation_closure.py`
- `reports/s6-seed-aggregation-closure.json`
- `.workflow-probes/probe_seed_aggregation_closure.py`
- direct p67/p313/p15 replay: `0` mismatches on values and both variations;
- negative phase control: detected;
- replica probe: `WORKFLOW_COST=0`, `ACTUAL_M_ADDRESS_WIDTH=14`,
  `PROJECTED_M67_LOG2=63.149`.

No dense mask table, dense `K_D`, or dense `M` rank relabeling was used.
