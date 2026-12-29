# s11-seed-multiplier-referee

## Verdict

**The 1,620 multipliers are uniquely identified once the seven public ordered
seeds are available.**  The public direct construction from `K`, the endpoint
weights, `L0..L3`, and the seven seed vectors reproduces all 2,835
`(M00,M11)` pairs (5,670 scalar diagonals) with **0 mismatches**.

This is a uniqueness/identifiability result, not a budget win: the direct
public schedule now costs `16,604,622` field operations using only the two
independent seed rows `(1,6)`.  It is below the advisor's `19,678,662`-gate
construction and `11.17x` below the previous `185,431,680`-operation
seven-row replay, but it still does not reach `253,538` or `46,571`.

## Exact rank equations

For each output `c = 81*channel + coordinate` and each diagonal sign
`s in {0,1}`, write the seed-law as

```text
T[c,s](v) = U[c,s] * z(v) + V[c,s] * h[(e(c),k(c))](v)
```

for the seven seeds `v in {1,6,19,25,48,54,67}`, where

```text
z(v)       = x2(v) - 38
h[(e,k)](v) = [1, d0(v)^2, d0(v), f0(v), f1(v), d2(v)]_{3e+k}
```

and `(e(c),k(c))` is the verified parity/phase type of the output.  The
coefficient equation is the `7 x 2` system

```text
[ z(v)   h[(e(c),k(c))](v) ] [U[c,s]] = T[c,s](v).
                               [V[c,s]]
```

The rows are indexed by the seven seeds.  The rank/nullity table is:

| Type `(e,k)` | 7-seed rank | nullity | 6-rotation rank | nullity | minor rows `(1,6)` |
|---|---:|---:|---:|---:|---:|
| `(0,0)` | 2 | 0 | 1 | 1 | `6` |
| `(0,1)` | 2 | 0 | 1 | 1 | `47` |
| `(0,2)` | 2 | 0 | 1 | 1 | `9` |
| `(1,0)` | 2 | 0 | 1 | 1 | `19` |
| `(1,1)` | 2 | 0 | 1 | 1 | `38` |
| `(1,2)` | 2 | 0 | 1 | 1 | `14` |

Every full seven-seed matrix has rank 2 and nullity 0.  The two-row minor
using unit seeds `1` and `6` is `6*h(6)`, nonzero for every type, so the
`U,V` pair is unique for every output and both diagonals.

The **six rotation seeds alone** (`19,25,48,54,67` plus `6`) all have
`z=0`; their matrix has rank 1 and nullity 1.  The null vector is
`(1,0)`, i.e. `U[c,s]` is arbitrary from the rotations alone.  The unit-1
seed is therefore essential for a unique public construction.

## Construction and independent check

`scripts/s11_seed_multiplier_referee.py` constructs `F,dF` from `K` and
each seed, forms the four product combinations

```text
A(u,t) = f0(L0(u,t)) f2(L2(u,t))
B(u,t) = beta_t f1(L1(u,t)) f3(L3(u,t))
```

with `N=128`, `L=64`, `n(u)=1+[u<55]`, and zero-padded endpoint weights,
then computes both diagonal values

```text
M00 = 1/2 sum alpha_u (A0+A1)(B0+B1)
M11 = 1/2 sum alpha_u (A0-A1)(B0-B1)
```

for all 405 output coordinates and all seven seeds.  It never reads a
reference output to form `U,V`.  The optional `matrices.tsv` comparison
matches all 2,835 reference rows with zero mismatches.  Solving the
unit-1/unit-6 rows and replaying all seven seeds gives zero mismatches.
There are 1,620 `(U,V)` multipliers; 796 `U` values and 795 `V` values
are nonzero.

## Budget comparison

The optimized public construction evaluates only the two rows needed by the
rank-two system and shares the four pair tables across the value and four
variation channels.  It also uses the exact endpoint support: the `t+64`
branch is nonzero only for `t=0..8`, so the remaining `55` shifts evaluate
only the two `B0` products.  These are algebraically identical terms, not
approximations.

The previous seven-row direct schedule used

```text
13,245,120 loop iterations
105,960,960 multiplications
 79,470,720 additions
185,431,680 field operations
```

The optimized seven-row replay costs `58,116,177` field operations
(`3.19x` faster), while the two-row `U,V` construction costs

```text
 8,362,602 multiplications
 8,242,020 additions
16,604,622 field operations
```

(`11.17x` below the old seven-row schedule and `1.19x` below the advisor's
`19,678,662`-gate construction).  It still exceeds both `253,538` and
`46,571`.  The published `221,250`-gate
`p67.bin` circuit computes only the trace `a+d` for one seed; it does not
separate `M00` and `M11`, and running it twice still costs more than
`253,538` and does not by itself recover the two diagonals.  The
`p67-seed-law` conditional evaluation of an already known 1,620-entry
coefficient table is `1,469 M + 811 A` plus literal/address overhead, but
that is conditional on the coefficient construction.  Thus:

```text
unique public identification:       yes, 0 mismatches
optimized two-row construction:     16,604,622 field operations
253,538-gate public construction:   not reached
46,571-gate public construction:    not reached
```

## Artifacts

- `scripts/s11_seed_multiplier_referee.py`
- `reports/s11-seed-multiplier-referee.json`

Run:

```sh
PYTHONPATH=scripts:artifacts/prime-field-formal-source \
  OMP_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s11_seed_multiplier_referee.py
```
