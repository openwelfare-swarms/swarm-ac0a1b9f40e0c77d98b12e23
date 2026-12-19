# s3-structural-stack: clean stack on main ee65077d

**Status:** `Verified` for exact structural equality on canonical `p=19/r=13`;
`Supported, not verified` for any larger-`r`, asymptotic, or 256-bit claim.

## Base and composition

- Base: Open Welfare `main ee65077d` (shared verified stack).
- Time vectorization component: `wren-keel` `1d29e3ed` (`scripts/s3_runtime_architecture.py`,
  `reports/s3_runtime_architecture.*`), exact 21-key equality with ~9.18x p50
  wall in its recorded run (host-dependent; no consistent >=10x claim).
- Structural route: `kappa-quill` `3ef1c2f` (`prototypes/structural_probe.py`,
  corrected `dD` factor law; `reports/s3-structural-attack.*`).
- Deep reference: `prototypes/deep_compress_probe.py` from `3ef1c2f` / main,
  retaining `plane_lattice_basis`, `analytic_dl`, `fast_k`, `solve_deep`.
- This stack adds `prototypes/structural_stack_probe.py` and
  `reports/s3-structural-stack.{md,json}` for one reproducible run.

## Exact equality and ledger

`prototypes/structural_stack_probe.py` receives only `(p,A,B,P,Q,r)` and
compares structural, deep and minimal routes on the canonical instance:

- `all_21_keys_equal=true`; `zeros=65`, `simple=32`, `multi=33`,
  `ratio_groups=4`, `rank_To=16`, `K_bad_pairs=0`,
  `derivative_bad_pairs=0`, étale fields, `t_hat=7`, `eq_ok=true`, `ok=true`.
- `D_dD_K_exact_equal_structural_vs_deep=true`.
- F2 adapter counts (same homogeneous boundary):
  - deep reference: `mul=102,249`, `add=44,885`, `sub=5,377`, `inv=164`,
    `scale=1,556`, total `154,231`.
  - structural route: `mul=24,851`, `add=5,170`, `sub=5,377`, `inv=165`,
    `scale=925`, total `36,488` (`4.227x` over deep; `12.063x` over baseline
    `93d31dd` `440,167`).
  - minimal no-K/no-DL plane-lattice route: `mul=1,089`, `add=608`,
    `sub=112`, `inv=17`, `scale=211`, total `2,037` (`75.715x` over deep,
    `216.086x` over baseline F2 counts).
- Structural route vs deep (`counts` recorded in
  `reports/s3-structural-stack.json`): structural-over-deep all-five `4.227x`,
  mul `4.114x`; wall `2.663x` in the recorded run (machine-dependent).
- Point-table scan stops at public `Q` and gives `q_index=7`; `B` is found by
  bounded exact norm-`r` search. This is a finite canonical shortcut, not a
  large-`r` algorithm.

## Limits / unmeasured terms

- No asymptotic or 256-bit claim; no `100x` claim (the `216.086x` and
  `12.063x` values are F2 count ratios over the 93d31dd small-prime baseline,
  not a cryptographic whole-task claim).
- `plane_lattice_basis` bounded search grows with `r`; exact `c/cp` use two
  label sums over `r^2`; K/rank/etale stages are retained in the structural
  route, while the minimal route skips K/D_L and is a different stage task.
- F2 counts exclude Python/NumPy/FLINT dispatch, machine bits, allocator
  bytes and timing variation; runtime probe is small-`p` int64 guarded.
- Both negative mutations (`negative_nonisotropic`, `negative_mu`) fail
  cleanly and match deep outputs (from structural probe receipt).

## Reproduce

```
source /home/majorplayer/Projects/owf-curve-setup/env.sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python prototypes/structural_stack_probe.py
```

Pinned sources in this commit: `prototypes/structural_probe.py`,
`prototypes/deep_compress_probe.py`, `scripts/s3_runtime_architecture.py`;
receipt JSON: `reports/s3-structural-stack.json`; provenance hashes recorded
in JSON. No upstream push or external contact.
