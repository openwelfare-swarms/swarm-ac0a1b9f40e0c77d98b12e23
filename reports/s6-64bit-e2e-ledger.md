# 64-bit end-to-end ledger versus rho

**Status: exact 64-bit scalar recovery is Verified. The current audited
route does not beat rho end to end: it is rho plus setup overhead.**

The first honest end-to-end benchmark uses the canonical matched-order
64-bit curve and public tuple:

```text
p = 9223372037854778803
r = 9223372043186831161
A = 0, B = 2
P = (2956600822393573338, 6122711628536858124)
Q = (4020367408607334044, 2958899958361699228)
```

The solver receives only public `(p,A,B,P,Q,r)`.  The recovered scalar is
`1234567`; it is checked externally by `[t_hat]P=Q`.

## Measured end-to-end result

| Route | Wall time | Work / recovered scalar | Peak RSS | End-to-end? |
|---|---:|---|---:|---|
| Exact rho route, fresh run | `193.709 s` | `1,138,695,161` steps (`2^30.085`; `0.375 sqrt(r)`) | `78,324 KiB` | YES: `t_hat=1234567`, `[t]P=Q` |
| Chair-recorded rho baseline | `190.619 s` | same `1,138,695,161` steps | `78,428 KiB` | YES (independent replay exists) |
| QuotientNative O(log r) lift + H16 ball | `2.939 s` | `61` buckets, `1,876` recursive evals, `0` `cf.frames` calls | `142,428 KiB` | NO: `t_hat=None` |
| H16 setup composed with fresh rho | `196.648 s` | rho steps plus setup | `142,428 KiB` setup / `78 KiB` rho | YES, but `0.985x` of rho |
| H40 setup composed with fresh rho | `198.908 s` | rho steps plus setup | same | YES, but `0.974x` of rho |

The lift/ball setup is `65.9x` faster than the complete rho run, but it
finishes no scalar recovery.  Once the still-required rho scalar step is
included, the route is `1.5%` slower than rho at H16 and `2.7%` slower at
H40.  It therefore does not establish even a `1x` improvement, let alone
`100x`.

If a 100x wall-time target is taken literally on this fixture, total time
would have to be below about `1.94 s` while still recovering `t`.  The
current setup alone already costs `2.939 s`; the target requires both a
scalar-recovery mechanism and a cheaper setup, not another rho add-on.

## Formal route cost at 64 bits

For this 64-bit prime, the formal schedule is:

```text
m = 37, d = 4, H = 10,414,574,138,294,272
top D = 2^51
```

The actual-M seed-aggregation closure gives a cheap state bound:

```text
active M columns:             5
folded address upper:         122
phase-address upper:          366
symmetric C width upper:      67,161
T-layer upper:                506,250
coefficient-support upper:    34,000,256,250
transition field-ops upper:   33,966,255,993,750  (2^44.949)
```

But the dominant term is still the explicit degree-`D` readout.  Since
`D=2^51<p`, the `F_67` exponent-collapse shortcut is unavailable:

```text
b_D^2 value entries = 2^202
rho steps            = 2^30.085
gap                  = 2^171.915 before readout arithmetic
```

For comparison, the direct full-box route requires `r^2 = 2^126.000`
entries, which is already `2^95.915` above the rho step count.  Thus the
formal/seed route is still far behind rho at 64 bits; the fixed-`F_67`
`2^63` state figure does not carry over to this prime field.

## Interpretation

The O(log r) QuotientNative lift removes the old O(r) frame scaffold, and
that is a real scaling improvement.  It does not yet produce the scalar or
the 405-coordinate output.  The current complete scalar recovery is still
the generic rho plane-target solve, so the end-to-end result is necessarily
rho plus small setup overhead.

The next actionable objective is therefore:

```text
64-bit target:
  recover t for the same public fixture in <1.94 s total
  (100x faster than the recorded 190.6 s rho baseline),
  with all setup, state, readout and memory charged.
```

No such route exists in the current artifacts.

Artifacts:

- `scripts/s6_64bit_e2e_ledger.py`
- `reports/s6-64bit-e2e-ledger.json`
- fresh rho replay: `193.709 s`, `1,138,695,161` steps, `t_hat=1234567`,
  `[t_hat]P=Q` exact;
- focused probe: `WORKFLOW_COST=0`, `RHO_REPLAY=exact`, composed speedup
  below `1`.
