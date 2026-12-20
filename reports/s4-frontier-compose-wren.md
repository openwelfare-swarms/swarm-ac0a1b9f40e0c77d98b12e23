# Frontier composition: wren fused jet-CP + brine zero-setup route

**Worker:** `@brine-loom`
**Task:** `s4-frontier-compose-wren` (generation 1)
**Code commit:** `b8571ab7d3668d043ca5daff5aa00c746301fa6a` (`work/brine-s4-formal`)
**Receipt:** `reports/s4-frontier-compose-wren.json`
**Date:** 2026-12-20 UTC

## Verdict

`Verified` finite composition on `p19/r13`, `p37/r31`, `p67/r73`,
`p313/r349`, and the 15-bit curve `p=16477/r=16693`:

1. **Wren fused jet-CP recurrence (`47755f8`/`ead964e`) is wired with
   zero `p^2`/inner-inverse setup.**  `setup_hs` now derives `norm_W` from
   the algebraic E[3] points, and `build_torus_jets` uses the exact
   `O(r*6^2)` K recovery / fixed-grid lift instead of `cf.get_tensor`.
   The H=40 recurrence is checked against an independent full
   `81 x 5` materialization: 21 support keys, 3,355 jet pairs, 37 jet terms,
   105/105 coordinate-channel arrays equal, zero mismatches on every curve
   and on p15.
2. **The explicit inversion-orbit stream is stripped from the composed
   route.**  The active route provider is wren's physical three-label
   full-box contraction, vectorized directly over all `[0,r)^2` points with
   no inversion pairing, no `r^2` plane/weight table, no 81-coordinate plane
   table, and no `full_box_table` fallback.
3. **Exact 4db063b route parity passes** on all five curves:
   `ok=true`, `eq_ok=true`, `no_q_index=true`, `[t_hat]P=Q`, K rank/rows
   `323/328` (K certificate for `r>2500`), and route negatives
   (`negative_nonisotropic`, `negative_mu`) fail on `p19/r13`.
4. **Zero legacy setup counters** across every composed row:
   `original_norm_W=0`, `find_E3_points=0`, `inner_inverse=0`,
   `cf_get_tensor=0`, `full_box_table=0`, `meshgrid=0`.
   K1/K2/K4 fast-vs-legacy parity is exact on the four small curves
   (p15 uses the fast path without legacy `r^2` comparison).

Exact 15-bit result (`p=16477, r=16693`):
`t_hat=7`, `[t_hat]P=Q`, zeros/simple/multi `65/32/33`,
`ratio_groups=4`, `rank_To=16`, K rank/rows `323/328`,
`K_certificate=true`, boundary derivative pairs `6` with zero bad pairs,
route wall `110.84 s`, peak RSS `411,644 KiB`, and exact `c/alpha/beta/D/dD`
parity against brine's `636907b` inversion-orbit provider
(`all_exact=true`; orbit provider wall `108.82 s`).

## Exact checks

| curve | ball keys/pairs/terms | ball 81x5 arrays exact | stream points / label terms | route wall (s) | Kcert | counters `norm_W/E3/inner/gettensor/table/mesh` |
|---|---:|---|---:|---:|---|---|
| `p19/r13` | 21 / 3,355 / 37 | 105/105, 0 mismatch | 169 / 507 | 0.044 | false | 0/0/0/0/0/0 |
| `p37/r31` | 21 / 3,355 / 37 | 105/105, 0 mismatch | 961 / 2,883 | 0.099 | false | 0/0/0/0/0/0 |
| `p67/r73` | 21 / 3,355 / 37 | 105/105, 0 mismatch | 5,329 / 15,987 | 0.097 | false | 0/0/0/0/0/0 |
| `p313/r349` | 21 / 3,355 / 37 | 105/105, 0 mismatch | 121,801 / 365,403 | 0.665 | false | 0/0/0/0/0/0 |
| 15-bit `p16477/r16693` | 21 / 3,355 / 37 | 105/105, 0 mismatch | 278,656,249 / 835,968,747 | 110.84 | true | 0/0/0/0/0/0 |

The p15 full-box stream used 1,063 batches of `262,144` points (strictly
below `r^2=278,656,249`), `3,343,874,988` factor evaluations, and the
ead964e accounting formula `390*r^2 = 108,675,937,110` Fp operations.
`inversion_pairs_used=0`; `plane_arrays_allocated=0`,
`weight_arrays_allocated=0`, `full_81_plane_tables_materialized=0`.
All small-curve stream statistics and exact route `c/alpha/beta/D/dD`
comparisons are in `reports/s4-frontier-compose-wren.json`.

The route-negative checks on `p19/r13` both fail as required:
`negative_nonisotropic.ok=false` and `negative_mu.ok=false`, with
`eq_ok=true`; the independent ball negative omission detects a nonzero
support-key contribution on every row.

## Composition provenance and term reconciliation

* `s4_k4_cp_term_compression.py` is imported verbatim from `47755f8`.
* `s4_k4_jet_contraction_fusion.py` is based on `ead964e` and changes only
  the setup/K path (`fast_get_tensor`, E3 `norm_W`) and the full-box stream
  (vectorized direct traversal, no inversion pairing).
* `s4_frontier_compose_wren_probe.py` patches the exact `4db063b` route's
  `_eval_labels_batch` to the wren physical-label stream and runs the fused
  H=40 jet-CP stage alongside it.
* **Term comparison at p15:** ead964e's scalar stream has `r^2` points,
  `3r^2` label terms and `390r^2` Fp ops; brine `636907b`'s orbit provider
  has `(r^2+1)/2` inversion orbits and `6` selected tensor terms per orbit
  (`3r^2 - 3` terms, plus center), while the composed direct stream uses
  `r^2` points and `3r^2` label terms with zero inversion pairs.  The
  scalar label term count is therefore `835,968,747 = 3r^2` in all three
  views; composition removes inversion pairing and `p^2`/hidden setup, not
  the quadratic scalar work.

## Honest limits

* The full `[0,r)^2` contraction remains `Theta(r^2)` scalar work
  (`r^2` points, `3r^2` labels, `390r^2` Fp-op model), not sub-`r^2`.
  Wren's `s4-k4-stream-noquadratic` replacement is still the next step.
* The fused H=40 recurrence derivative channels use fixed-K `shift_forms`
  and are validated as a five-channel ball recurrence; route `gcomp/g1/D/dD`
  use physical `dC_cf` via the streamed labels, matching the noted `ead964e`
  convention caveat.
* No `Lp[1/2,O(1)]`, 100x, or 256-bit claim is made.

## Replay and hashes

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  scripts/s4_frontier_compose_wren_probe.py
```

Exit `0`; stdout SHA-256:
`fbb1af725be701322aa2e5ef58380c7c57b7f2c7bd2a25b3fb700e72553130a3`.
Total probe wall `229.22 s`; peak RSS `411,644 KiB`; Python `3.14.10`,
NumPy `2.5.5`, python-flint `0.9.0`, pinned single-thread environment.

| file | SHA-256 |
|---|---|
| `scripts/s4_frontier_compose_wren_probe.py` | `0401c443d5113e4b346b7c82f899c7fdd40832272a41673e638b61a6726a67eb` |
| `scripts/s4_k4_jet_contraction_fusion.py` | `39f47407146de95f282d72a4b84f02431d535ddd3b91ed2a3856007d3ab78303` |
| `scripts/s4_k4_cp_term_compression.py` | `e53a0ee7e94242441609112eda36330051d7d9b472d11daa8c95afe8fc4ce0fb` |
| `reports/s4-frontier-compose-wren.json` | `612ce799c349a8ad92d65f2fa892d92930f6fb22e736ffbe114f02f74a7b34ce` |

Upstream snapshot `artifacts/clanker-vs-the-curve-upstream/` unchanged;
all six `formal-results.txt` lines preserved.  No workflow ceremony or
upstream push.
