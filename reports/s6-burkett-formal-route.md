# s6-burkett-formal-route

**Status: formal schedule and finite 81-coordinate elliptic bridge executed; naive 256-bit schedule misses rho before table entries.**

## What was executed

1. The pinned `formal-results.txt` replay passed byte-for-byte (`6/6`
   output lines).
2. The exact Sections 1--4 schedule from `formal.tex` was computed with integer
   arithmetic for p67, p313, p15, 64-bit and 256-bit inputs.
3. The full `[0,r)^2` Fseries 81-coordinate value and four-derivative bridge
   was executed on p67/r73 and p313/r349.
4. The accepted route's `t_hat`, 81-coordinate `D/dD`, `K`, quaternion plane
   and `[t_hat]P=Q` were compared exactly to the formal bridge.

## Elliptic 81-coordinate bridge

| Fixture | Points | `(T,Y)` support keys | 81 value parity | 4-derivative parity | K rank/rows | `t_hat` |
|---|---:|---:|---|---|---:|---:|
| p67/r73 | 5,329 | 2,701 | exact | exact | 323/328 | 3 |
| p313/r349 | 121,801 | 61,075 | exact | exact | 323/328 | 17 |

The p67 and p313 bridges also verified:

- the route/common-frame bridge exactly;
- `c, alpha, beta -> analytic_dl -> D,dD`;
- orthogonal norm-`r` quaternion columns;
- plane membership;
- `[t_hat]P=Q`;
- no `q_index`.

The finite bridge still traverses `r^2` points. It validates the 81-coordinate
Fseries representation and route parity; it is not the high-dimensional
`2^m`-mask formal engine.

## Exact formal schedule

| Case | `B` | `d` | `l` | `m` | `H` bits | masks | pair evaluations (log2) |
|---|---:|---:|---:|---:|---:|---:|---:|
| p15/r16693 | 512 | 2 | 6 | 15 | 27 | `2^15` | 34.75 |
| 256-bit | `2^46` | 6 | 10 | 67 | 105 | `2^67` | 140.71 |

At 256 bits:

```text
4^m = 4^67 = 2^134
nonterminal levels = 105
paper schedule pair evaluations = 105 * 2^134 = 2^140.714...
Pollard-rho step target = 2^128
```

Thus the draft's explicit mask-pair schedule is already `2^140.71`, about
`2^12.71` above the rho step target, **before** table entries, the `a=81`
dense `K_D` cost, the support volume `V`, box multipliers, evaluation setup or
linear algebra.

This does not refute the asymptotic \(L_p[1/2,O(1)]\) claim. It means the
claim's unspecified constants cannot simply be set to small values for a
256-bit win: the paper's own schedule count already loses to rho unless the
mask-pair work or the table recurrence is implemented more sparsely.

## p15 and high-dimensional status

The p15 formal schedule is exact. The accepted p15 public route is recorded
by the existing `0fa546e`/`a25ebb5` receipts; this run did not rerun the
`166.84 s` p15 route and did not execute the p15 full 81-coordinate bridge.
Likewise, the high-dimensional `2^67`-mask table has not been executed.

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  /usr/bin/python3 -B scripts/s6_burkett_formal_route.py \
  --json-out reports/s6-burkett-formal-route.json
```

The JSON receipt contains the complete schedule, replay hashes, p67/p313
bridge counts, route comparisons and 256-bit gate.
