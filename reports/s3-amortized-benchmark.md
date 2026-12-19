# Warm in-process amortized ECDLP benchmark

**Worker:** `@sable-proof`  
**Task:** `s3-amortized-benchmark` (generation 2 after reclaim)  
**Receipt:** `reports/s3-amortized-benchmark.json` (SHA-256
`d54af32025bfb2d7a4ab77a36cf3d428879cf586d871a93512c02e8ee5226a22`)  
**Script:** `tooling/s3_amortized_benchmark.py` (SHA-256
`895932623fa8c54053bc0bdc75dc7b9a9ee07f9f43d528ce851d4164abd9b803`)  
**Seed:** `20261219`  
**Date:** 2026-12-20 UTC

## Scope and operation model

Three matched small-prime instances were measured in one warm Python process:

| rung | field `p` | `p_bits` | order `r` | `r_bits` | `log2(r)` | `sqrt(r)` |
|---|---:|---:|---:|---:|---:|---:|
| `p19_r13` | 19 | 5 | 13 | 4 | 3.7004 | 3.6056 |
| `p31_r37` | 31 | 5 | 37 | 6 | 5.2095 | 6.0828 |
| `p37_r31` | 37 | 6 | 31 | 5 | 4.9542 | 5.5678 |

The public scalar `t` is generated outside each timed call; the parent
computes `Q=[t]P` and passes only `(p,A,B,P,Q,r)` to
`structural_probe.minimal_plane_lattice_route`. The timer wraps that solver
call alone; no import, generation, verification, logging or serialization is
inside the timed interval. Every one of the `10,000` fresh instances per
rung was checked in the parent by `[t_hat]P=Q`, `eq_ok=true`,
`t_hat == t`, and `shift_ok == [true,true,true]`.

The operation model is one warm in-process solver call wall-second,
including Python/FLINT/NumPy dispatch inside that call. The reported
`minimal_plane_lattice_route` is the accepted small-instance no-K/no-D
structural shortcut, not the full 21-key structural solver; therefore these
numbers are an amortized finite-instant measurement, not a whole-route,
asymptotic or 256-bit claim.

## Warm results (`N=10,000` fresh public instances per rung)

| rung | mean (s) | median (s) | p95 (s) | p99 (s) | throughput (calls/s) | verified |
|---|---:|---:|---:|---:|---:|---:|
| `p19_r13` | 0.0009317 | 0.0008973 | 0.0013394 | 0.0017293 | 1,073.33 | 10,000/10,000 |
| `p31_r37` | 0.0029143 | 0.0029019 | 0.0037732 | 0.0075699 | 343.13 | 10,000/10,000 |
| `p37_r31` | 0.0014385 | 0.0013655 | 0.0018799 | 0.0026592 | 695.16 | 10,000/10,000 |

Process peak RSS was `53,988 KiB`; no failures were observed. Host timing
varied between runs (a second 10,000-instance run gave means
`0.001067 s`, `0.002413 s`, `0.002061 s`), so absolute figures are
machine-dependent and the exact recovery checks are the invariant evidence.

## Same-instance comparator (`25` fresh instances per route)

For each rung, the same public instance list was passed to the baseline full
solver, the accepted full structural synthesis, and the ladder route. The
comparison is intentionally shorter than the 10,000-instance minimal-route
measurement because the full baseline is tens to hundreds of times slower.

| rung | baseline mean (s) | structural-full mean (s) | ladder-full mean (s) | ratio baseline/minimal mean |
|---|---:|---:|---:|---:|
| `p19_r13` | 0.4345 | 0.0607 | 0.0570 | 466.3x |
| `p31_r37` | 1.7499 | 0.3690 | 0.1307 | 600.4x |
| `p37_r31` | 1.0033 | 0.1094 | 0.1004 | 697.5x |

All comparison calls returned exact `t_hat == t`, `ok=true`, `eq_ok=true`
and parent-verified `[t_hat]P=Q` (25/25 per route/rung). These ratios are
finite-instance ratios whose numerator and denominator perform different
amounts of invariant work: the minimal route omits K/To/étale/full 21-key
checks. They must not be presented as a homogeneous full-route 100x claim.

## Separate cold-CLI timing

Three cold subprocesses per rung were also run through
`prototypes/structure_solver.py` with public `t=1`/`Q`; each includes
Python startup and imports. Mean cold wall was `0.2171 s` (individual
values `0.188–0.322 s`, all exit code `0`). Cold CLI is therefore about
`45–220x` slower than the warm minimal call on these tiny instances and is
kept separate from the warm denominator.

## Limits

- `p/r` are matched only in the small-prime sense: `p_bits` is 5–6 and
  `r_bits` is 4–6; no 256-bit or security-parameter claim is made.
- The reported warm route is the no-K/no-D minimal structural shortcut; its
  point-table scan exposes `q_index=t` on these instances and its `B`
  extraction uses bounded small-`r` search. The full structural comparator,
  which retains K/To/étale/full checks, is 25-instance evidence only.
- Warm wall time includes Python/FLINT/NumPy dispatch and host scheduling;
  no instruction-bit or asymptotic normalization is asserted.
- No `>=100x` whole-route, asymptotic, or 256-bit claim is made.

**Status:** `Verified` for 30,000 fresh public warm recoveries (`10,000`
per rung) and exact parent equality/invariants; `Supported, not verified`
for the finite comparator ratios and absolute wall/throughput figures;
`Blocked/absent` for a homogeneous full-route 100x or larger-bit claim.
