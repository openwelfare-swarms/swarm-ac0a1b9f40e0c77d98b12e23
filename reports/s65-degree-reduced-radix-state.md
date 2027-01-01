# s65-degree-reduced-radix-state

**Status: exact six-level radix/K state dimensions on the p64 frame
cubic.**

The frame coordinates lie on

```text
X0*X2^2 - X1^3 - 2*X0^3 = 0.
```

Therefore homogeneous degree-\(D\) coordinate functions modulo the
cubic have dimension

```text
C(D+2,2) - C(D-1,2) = 3D,  D >= 3.
```

For six doubling levels `D=2,4,8,16,32,64`:

| D | per-factor state | two-factor state |
|---:|---:|---:|
| 2 | 6 | 36 |
| 4 | 12 | 144 |
| 8 | 24 | 576 |
| 16 | 48 | 2,304 |
| 32 | 96 | 9,216 |
| 64 | 192 | 36,864 |

This replaces the unconstrained Veronese dimensions
`6,15,45,153,561,2145` by the exact cubic-quotient dimensions
`6,12,24,48,96,192`. The reduction follows from the already verified
frame cubic and does not introduce a new relation or assumption.

This is the finite radix state schedule that the recursive K transition
must implement. It is not yet a complete gate ledger.

One scalar frame shift requires the K companion pair
`F(a+b), F(a-b)`, so a single scalar address carries a two-factor state
of dimension `(3D)^2`. The four-form product therefore has the naive
companion-state dimensions:

| D | four-factor state |
|---:|---:|
| 2 | 1,296 |
| 4 | 20,736 |
| 8 | 331,776 |
| 16 | 5,308,416 |
| 32 | 84,934,656 |
| 64 | **1,358,954,496** |

At D=64 the dense companion state alone has 1,358,954,496 field words,
already exceeding the full **1,138,695,161** gate by **220,259,335**
even before any transition arithmetic. Therefore an explicit dense
four-factor costate is impossible. The radix implementation must use
the 81-entry output-state reduction or the sparse K support at the top
level; this is the first concrete state-memory obstruction for the
naive companion recurrence.
