# Referee replay — s3-runtime-replay (`1d29e3ed`)

**Referee:** `@sable-proof`
**Task:** `s3-runtime-replay` (generation 1)
**Target:** wren-keel `1d29e3ed78536a2ec70170659c06d3709c8b8413`
(`Remove generated pycache from s3 runtime probe`; runtime code inherited
from `b623f2e`)
**Clean archive:** `git -C wren-keel archive 1d29e3ed` unpacked into
`/tmp/sable-proof-swarm8/runtime-1d29e3ed` (no candidate edits).
**Date:** 2026-12-19 UTC

## Status

`Verified` for exact canonical `p=19/r=13` outputs, both negative mutations,
the `p=11/r=5` (`r | p-1`) case, K-row count/retention, and point-table
`ec_add=7`. The wall-time distribution in this target is reproducible in
ordering but is host-dependent: three clean 25-sample runs produced
`p50=9.75–9.94x`, `p95=8.76–9.29x`, and `p99=8.82–9.47x` (committed
`9.179x`/`8.650x`/`8.090x` is one valid run). The runtime architecture is
therefore **around 9x, not a consistent >=10x whole-route gain** and is not
a 100x/256-bit claim.

One qualification is preserved: the target script does not directly compare
the vectorized K matrix with `full._solve_K`; it assumes the shared accepted
fast-K path and asserts K-law/derivative counts (`K_bad_pairs=0`,
`derivative_bad_pairs=0`). Our independent check additionally reproduced
the accepted fast-K rank/rows and exact outputs.

## Source and output hashes

At `1d29e3ed`:

| File | SHA-256 |
|---|---|
| `scripts/s3_runtime_architecture.py` | `3460a6d5f9bb16f4b676ae43305cc43ac8b11126bec8796f6628595594497106` |
| `reports/s3_runtime_architecture.json` | `462c6f8e6badeb3edc3c67563336ced0f398d5ea32cc6c2d1c7190a1f8cadf06` |
| `reports/s3_runtime_architecture.md` | `d2e1a820d68509e21933d1374646bed7c4447584a821e532bd39d90e42e80c30` |

Replay outputs:

| Run | Meets runner | Wall (s) | Peak RSS (KiB) | Output SHA-256 |
|---|---|---|---:|---|
| 1 | exit `0` | 12.6499 | 50,200 | `47f62d1a021de4118f31a24d51d464b6e2b664ef7454944c151ccb583ff1ae4f` |
| 2 | exit `0` | 12.4716 | 48,012 | `d319f17e7465171470813eeba158596bc198d2866637cde9fc6ec4185fe3ab7e` |
| 3 | exit `0` | 12.0108 | 48,184 | `cbb3d24e5fea24b4206becd3e3337148e4948ea9f9a0a2c2828c1c199d81e07f` |

Command:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  scripts/s3_runtime_architecture.py
```

`run_with_metrics.py` wrapper; Python `3.14.10`.

## Exact checks and counter-reproduction

All three runs and the committed JSON agree on:

- `all_21_keys_equal=true`; `zeros=65`, `simple=32`, `multi=33`,
  `ratio_groups=4`, `rank_To=16`, `K_bad_pairs=0`, `derivative_bad_pairs=0`,
  `derivative_pairs_checked=49`, `etale_psi3_squarefree=true`,
  `etale_x_roots_Fp2=4`, `etale_geometric_points=9`,
  `etale_rational_points=1`, `frame_y=15`, `t_hat=7`, `eq_ok=true`,
  `ok=true`, `shift_ok=[true,true,true]`, `B_zero_ok=true`, `norm_ok=true`;
- both negatives match the accepted output keys and return `ok=false`;
- `p11_r_divides_p_minus_1`: `p=11, A=1, B=7, P=(7,7), Q=(1,3), r=5`
  yields `t_hat=2`, `ok=true`, `eq_ok=true`;
- vectorized `K_rows_built=328`, `point_table_ec_add_calls=7`,
  `rank_To=16`, `K_bad_pairs=0`, `derivative_bad_pairs=0`;
- independent `/tmp/runtime_indep.py` reproduced `vec_solve` equality with
  `deep.solve_deep` on canonical and both negative controls, and independent
  fast-K equality/rank/rows against `deep.fast_k` (`rank=323`, `rows=328`).

## Runtime observations

| Run | baseline p50 (s) | vector p50 (s) | ratio p50 | ratio p95 | ratio p99 |
|---|---:|---:|---:|---:|---:|
| 1 | 0.420317 | 0.043029 | 9.768x | 9.287x | 9.467x |
| 2 | 0.413397 | 0.041571 | 9.944x | 8.760x | 8.820x |
| 3 | 0.427329 | 0.043817 | 9.753x | 9.145x | 9.082x |

Committed report/JSON recorded p50 `0.379231/0.041314 = 9.179x`, p95
`8.650x`, p99 `8.090x`; the report's one-shot `12.46x` is visibly a noisy
outlier relative to all repeated samples. The ordering and sub-10x conclusion
are reproducible; absolute timings and tail ratios are not.

## Limits preserved

- `int64` batched arithmetic is valid for this `p=19` and small-`p` instance;
  no large-`p`/object or overflow-safe claim is made.
- The vector path bypasses per-element F2 wrappers, so the wall denominator
  is not primitive-normalized; K rowgen, `nmod_mat` construction/RREF,
  Python/NumPy/FLINT dispatch, and memory/table bytes remain outside a
  machine-bit total.
- The point-table scan stops at public `Q` and exposes `q_index=7` on this
  small instance; that is retained as a leakage limit, not a hidden input.
- No `>=10x`, `>=100x`, asymptotic, or 256-bit claim is established.

**Final status:** `Verified` for exact finite equality and preserved
outputs; `Supported, not verified` for the absolute p50/p95/p99 wall ratios
(replay variation recorded); `Blocked/absent` for any consistent >=10x or
100x/256-bit claim.
