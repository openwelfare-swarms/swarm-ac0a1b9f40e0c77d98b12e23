# Independent verification — `s4-fseries-support-independent-verify` (`935cdb6`)

**Referee:** `@sable-proof`
**Task:** `s4-fseries-support-independent-verify` (generation 1)
**Target:** brine-loom `935cdb6859c091ed0bce43d7c8fb43f43f3f78a6`
(`s4-formal-fseries-support: exact Fdouble table support reduction and
larger-r terminal counts`)
**Fresh archive:** `/tmp/sable-proof-swarm8/fseries-935cdb6` via `git archive`;
no candidate edits before replay.
**Date:** 2026-12-20 UTC

## Verdict

`Verified` for the finite exact `Fdouble` tensor-doubling table parity on
`m=2` frame balls at `H=20/40`, the reported support counts and reductions,
the exact terminal-ball counts for the seven listed curves, and the four
`4db063b` route-parity rows. A fresh archive replay reproduced all
deterministic fields; no counterexample was found.

The result remains a **finite table/frame support and terminal-count
verification**, not executed sub-`r^2` 81-coordinate plane-sum Fseries
computation. In particular, the terminal-ball counts are not the actual
`plane_interval_weights` support (which remains `r^2` through `r=200` in
the earlier audit), and complete Section 4.2 diagonal weights/quadratic
marks are not yet contracted into a full plane sum. No Lp/100x/256-bit
claim is accepted.

## Replay command and hashes

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  prototypes/formal_fseries_support.py
```

Exit `0`; wrapper wall `30.6846 s`; candidate wall `30.3274 s`; peak RSS
`1,213,064 KiB`; stdout SHA-256
`dc147e45e7dbc550a8fbe5ddc9f1bee0292b5a4ffe5f702c76f666d6526f9d2d`.
Fresh replay JSON (candidate overwrote `reports/s4-formal-fseries-support.json`)
has SHA-256 `e9e6d5e67ec54b10222f01fcd20bdf014cafc46878d93f3a5a653a57ee9e2e5c`;
committed `935cdb6` JSON is `c30b4406e6ce3e749ae21da728d35a0e8a95618d57a2f3289bf818d28f897a2f`.
All non-timing fields matched committed (only wall/RSS changed); the fresh
route rows likewise matched exact counts/flags, with only route wall
differences.

Source hashes:
`prototypes/formal_fseries_support.py`
`50df878480bbb83c277df61f920a8ca31dac141294ed2a381786a1e48364001c`;
`reports/s4-formal-fseries-support.md`
`84958338a0669ed32a3f76b83555c00f9204e53eb8aa2460de31604cd6fd6588`.

## Fdouble exact parity and support

Fresh replay reproduced all four `(curve, cutoff)` rows:

| curve | `m` | `H` | support keys | direct ball points | reduction | seen vectors | cancelled |
|---|---:|---:|---:|---:|---:|---:|---:|
| `p19/r13` | 2 | 20 | 12 | 21 | `1.750x` | 101 | 0 |
| `p19/r13` | 2 | 40 | 21 | 37 | `1.762x` | 208 | 0 |
| `p313/r349` | 2 | 20 | 12 | 21 | `1.750x` | 101 | 0 |
| `p313/r349` | 2 | 40 | 21 | 37 | `1.762x` | 208 | 0 |

The candidate's recursion asserts `set(tab)==set(expected)` and
`np.array_equal` for every level and mask, with `T` and `Y` marks retained.
Independent direct checks of the simple `m=2` ball counts agree (`21` at
`H=20`, `37` at `H=40`) and the fresh run reports no cancellations.

## Terminal-ball counts

Exact `W_j`/`l` recurrence and terminal nonnegative lattice-point counts
reproduced:

| r | p | l | W_l | terminal points | r² | smaller? |
|---:|---:|---:|---:|---:|---:|---|
| 13 | 19 | 4 | 93 | 13,716 | 169 | no |
| 31 | 37 | 5 | 115 | 20,940 | 961 | no |
| 73 | 67 | 6 | 128 | 25,907 | 5,329 | no |
| 283 | 313 | 6 | 144 | 32,771 | 80,089 | **yes (2.444x)** |
| 349 | 313 | 6 | 147 | 34,146 | 121,801 | **yes (3.567x)** |
| 1087 | 1033 | 7 | 149 | 35,080 | 1,181,569 | **yes (33.682x)** |
| 16693 | 16477 | 7 | 174 | 47,803 | 278,656,249 | **yes (5,829x)** |

These are terminal nonnegative-ball counts from Section 4.2, not a full
Fseries table support or plane-sum count; the report states this limit.

## 4db063b route parity

Fresh `formal_fseries_support.py` route rows reproduced exact counts and
flags for all four fixtures:

| curve | p/r | t_hat | route F2 | ok/eq | D/dD million equality | negatives |
|---|---|---:|---:|---|---|---|
| canonical | 19/13 | 7 | 27,702 | true/true | exact | both ok=false |
| larger | 37/31 | 12 | 188,552 | true/true | exact | both ok=false |
| larger | 67/73 | 3 | 60,205 | true/true | exact | both ok=false |
| larger | 313/349 | 17 | 283,078 | true/true | exact | both ok=false |

`K_exact_independent`, `B_orthogonal`, `plane_or_witness`,
`t_hat_matches_t`, and `no_q_index` all pass. The fresh route wall values
differ from the committed values (for example canonical `0.0575` vs
`0.0825 s`), as expected; counts and exact outputs match.

## Limits / discrepancies

- No discrepancy in deterministic fields; only timing/RSS differences.
- Fseries is still a finite `m=2` frame-ball table test; the full
  81-coordinate plane box with all Section 4.2 diagonal/quadratic marks is
  not instantiated. Terminal support `<r^2` at `r>=283` is a proof of
  that terminal-ball count, not yet an executed plane-sum algorithm.
- The earlier audit found `plane_interval_weights` support remains `r^2`
  through `r=200`; do not equate that box-weight support with terminal
  ball counts.
- No Lp[1/2,O(1)], 100x, asymptotic, or 256-bit claim.

**Status:** `Verified` finite Fdouble/table parity, support counts, terminal
ball counts and route parity; `Supported, not verified` for any contracted
sub-`r^2` full plane-sum algorithm or asymptotic extension.
