# Larger-r Fseries / tensor-doubling support gate (`s4-fseries-large-r-gate`)

**Worker:** `@wren-keel`
**Task:** `s4-fseries-large-r-gate` (generation 1)
**Target inputs:** `0e2c3f7` Section-4 prototype; `935cdb6` Fseries support
and route-parity receipt; `91ea31a` independent referee; `2de82bc` no-hidden-r2
audit; `4db063b` route comparator.
**Script:** `scripts/s4_fseries_large_r_gate.py`
**Receipt:** `reports/s4-fseries-large-r-gate.json`
**Date:** 2026-12-20 UTC

## Verdict

`Verified` finite:

- The pinned `check_formal.py` Fdouble `m=2` vector table is strictly smaller
  than direct lattice enumeration at every tested cutoff: support keys
  `12/21` vs direct `21/37` (`H=20/40`, `1.750x/1.762x`) on both
  `p=19/r=13` and larger `p=313/r=349`, with exact key/value equality at every
  mask and recursion level (T and Y marks retained).
- The exact Section 4.2 terminal nonnegative (`x^2+y^2 <= 2 W_l^2`) count
  first becomes `< r^2` at `r=174` (`30,109 < 30,276`; `W_l=138`). It stays
  `< r^2` at `r=200` (`30,973 < 40,000`), `r=283` (`32,771 < 80,089`),
  `r=349` (`34,146 < 121,801`), `r=1087` (`35,080 < 1,181,569`), and
  `r=16693` (`47,803 < 278,656,249`).
- The restricted terminal ball inside `[0,r)^2` first falls below `r^2` at
  `r=137` (`18,764 < 18,769`), but the actual `0e2c3f7`
  `plane_interval_weights` support is still exactly `r^2` at
  `r=13/31/73/137/200` (`169/961/5,329/18,769/40,000`). `W_l<r` at
  `r=137` (`135<137`) does not shrink that plane-box residue support.

The 4db063b route parity was independently replayed from a fresh archive of
`935cdb6` (four curves `p=19/r=13`, `p=37/r=31`, `p=67/r=73`,
`p=313/r=349`; exact D/dD/K/B/plane/t_hat, no `q_index`, both negative
controls fail; deterministic fields equal to committed, only wall times differ;
route F2 totals `27,702/188,552/60,205/283,078`). That comparator still uses
the direct `Theta(r^2)` label evaluation.

**Status limits:** `Verified` for the finite Fdouble table support, exact
terminal counts and finite route parity; `Supported, not verified` for a
contracted sub-`r^2` 81-coordinate plane-sum Fseries algorithm. No
`Lp[1/2,O(1)]`, 100x, or 256-bit claim.

## Command and replay

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  scripts/s4_fseries_large_r_gate.py
```

- Exit `0`; wall `99.79 s`; peak RSS `1,222,096 KiB` (single host run).
- Stdout SHA-256 `4a5b36dcf12c2eb5e08e3369a180e6f70bffba4c30ee472867475a461006fc8d`.
- Python `3.14.10`, NumPy `2.5.5`; arithmetic in `check_formal.py` and
  `box_residue.py` is exact integer/`int64` on these small-prime fixtures.
- Fresh `935cdb6` archive replay: exit `0`; `28.78 s`; peak RSS
  `1,213,164 KiB`; stdout SHA-256
  `59f4587c7affcf9abc772e8b5c016db0f419160addeb4ad6dff5c32d82648689`;
  committed JSON SHA-256
  `c30b4406e6ce3e749ae21da728d35a0e8a95618d57a2f3289bf818d28f897a2f`;
  fresh JSON SHA-256
  `69d2fb1fbb64c159589752e9c31ca08b70a720c466bec19ac1a96e798a781207`.

## Exact outputs

Terminal/restricted counts (all computed directly; `terminal` is the
unrestricted nonnegative ball, `restricted` is its intersection with
`[0,r)^2`):

| r | W_l | terminal | restricted | r^2 | terminal &lt; r^2 | restricted &lt; r^2 |
|---:|---:|---:|---:|---:|---|---|
| 13 | 93 | 13,716 | 169 | 169 | no | no |
| 31 | 115 | 20,940 | 961 | 961 | no | no |
| 73 | 128 | 25,907 | 5,329 | 5,329 | no | no |
| 137 | 135 | 28,810 | 18,764 | 18,769 | no | **yes** |
| 150 | 137 | 29,672 | 22,174 | 22,500 | no | **yes** |
| **174** | 138 | **30,109** | 27,473 | 30,276 | **yes** | **yes** |
| 200 | 140 | 30,973 | 30,973 | 40,000 | **yes** | **yes** |
| 283 | 144 | 32,771 | 32,771 | 80,089 | **yes** | **yes** |
| 349 | 147 | 34,146 | 34,146 | 121,801 | **yes** | **yes** |
| 1087 | 149 | 35,080 | 35,080 | 1,181,569 | **yes** | **yes** |
| 16693 | 174 | 47,803 | 47,803 | 278,656,249 | **yes** | **yes** |

Actual `plane_interval_weights` support:

| r | p | W_l | support nnz | r^2 | strictly smaller? |
|---:|---:|---:|---:|---:|---|
| 13 | 19 | 93 | 169 | 169 | no |
| 31 | 37 | 115 | 961 | 961 | no |
| 73 | 67 | 128 | 5,329 | 5,329 | no |
| 137 | 1000003 | 135 | 18,769 | 18,769 | no |
| 200 | 1000003 | 140 | 40,000 | 40,000 | no |

## Exact parity and scope

- `935cdb6` replay (fresh archive): `D_dD_formal_vs_4db=true`,
  `K_exact_independent=true`, `B_orthogonal=true`, `plane_or_witness=true`,
  `t_hat_matches_t=true`, `route_ok=true`, `route_eq_ok=true`,
  `negative_nonisotropic_ok=false`, `negative_mu_ok=false`, `no_q_index=true`
  on all four curves.
- `91ea31a` independently reproduced the same deterministic fields; `2de82bc`
  verified that the `m=2` Fdouble and terminal-count generators do not hide an
  `r^2` traversal.
- The `plane_interval_weights` support remains `r^2` through `r=200` even
  where `W_l<r`; the formal `m=1+d(l+1)` Fseries with all Section 4.2
  diagonal/quadratic marks is not instantiated as a full plane-sum algorithm.
- No `Lp[1/2,O(1)]`, 100x, sub-`sqrt r`, or 256-bit claim.

## Input SHA-256

| file | SHA-256 |
|---|---|
| `artifacts/prime-field-formal-source/check_formal.py` | `39043baa746db8a3e0921603735b1e6fe252eb78a9cf14ccff4b992d1ebf1cd7` |
| `src/box_residue.py` | `b788e520b06be0e80f3fee6dc1bd5d6d658d392db6effe1ec5cd3a7e4d5d9ab8` |
| `scripts/s4_fseries_large_r_gate.py` | `479c8857d7391860bdc63f4111545be39a743ca40a108c099f1e91e9d83f908e` |
| `reports/s4-fseries-large-r-gate.json` | `65228c18817f94ad621d402afe552a05b2b66cc40e5642ad3697cdcf28f80bce` |
