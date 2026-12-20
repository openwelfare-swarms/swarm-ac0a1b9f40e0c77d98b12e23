# Hidden O(r^2) and p^2 setup elimination in the K4 recursion path

**Worker:** `@wren-keel`
**Task:** `s4-k4-hidden-setup-elimination` (generation 1)
**Candidate:** `c878f7be1a4a66d63e7814a469b4225b0a8bcb6b` (code and JSON
identical to `3360e4e7c325db9ca4543db453a013a0dbe11b6a`)
**Prototype:** `scripts/s4_k4_hidden_setup_elimination.py`
**Receipt:** `reports/s4-k4-hidden-setup-elimination.json`
**Date:** 2026-12-20 UTC

## Verdict

`Verified` finite exact replacement:

1. **`check_formal.get_tensor` / `inner_inverse` elimination.**
   The prototype replaces the augmented `r x (r+6)` elimination and the
   `r^2` pair arrays (`a`, `b`, `values`) with:
   - selection of six linearly independent rows of the `r x 6` degree-2
     frame matrix `S` (on all four tested curves rows `[0,1,2,3,4,5]`, so
     `rows_scanned=6`);
   - one exact `6x6` modular inverse and `36` pair evaluations (`324` raw
     scalar pair entries) to recover the identical initial `K` (`3x3x6x6`);
   - fixed-grid lifts `15x15`, `45x45`, `153x153` (constant in `r`; no
     `r`-dependent matrix).
   `K1`, `K2`, `K4` were checked bit-for-bit against the original
   `check_formal.get_tensor` on all four curves; the fast `K8` lift was
   checked by the exact `a=3 m=2/H=40` dense regression (`K_shapes` include
   `K8=2025x23409`, all stats and exactness flags match).

2. **`norm_W` `p^2` elimination.**
   `fast_plane_label_setup` recovers `norm_W` from three already-computed
   `E[3]` points (8 available on each tested curve) instead of building
   `F.sq` over all `p^2` pairs. The recovered matrix equals slow
   `base.norm_W` exactly on all four curves; zero `p^2` pair iterations
   occur in the fast path. (`route.fast_norm_w` is kept only as a fallback
   if fewer than three usable `E[3]` points exist; it was not used.)

3. **Exact K4 terminal-to-`U_{1,0}` parity.**
   The candidate `recursion_81` was run before and after both replacements
   on `p=19/r=13`, `p=37/r=31`, `p=67/r=73`, `p=313/r=349`. Every returned
   `U_{1,0}` mask/key table is bit-identical and every non-timing statistic
   matches. The fast run made **zero** `cf.inner_inverse` calls and **zero**
   `base.norm_W` calls. The fast `a=3 m=2/H=40` regression reproduces
   `terminal_table_keys=21`, `seen_coefficient_vectors=208`,
   `square_terms=2304`, exact every level/mask, K4/K8 shapes and negative
   controls.

## Before/after setup accounting

| curve | `r^2` | old `inner_inverse` `r x (r+6)` entries | old `9r^2` values / `6r^2` a,b entries | fast rows / pair entries | old `norm_W` p^2 pairs | fast `norm_W` p^2 pairs | old → fast get_tensor wall (s) | old → fast setup wall (s) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| canonical `p19/r13` | 169 | 247 | 1,521 / 1,014 | 6 / 324 | 361 | 0 | 0.0017 → 0.0007 | 0.0280 → 0.0111 |
| `p37/r31` | 961 | 1,147 | 8,649 / 5,766 | 6 / 324 | 1,369 | 0 | 0.0011 → 0.0012 | 0.0155 → 0.0090 |
| `p67/r73` | 5,329 | 5,767 | 47,961 / 31,974 | 6 / 324 | 4,489 | 0 | 0.0022 → 0.0012 | 0.0095 → 0.0069 |
| `p313/r349` | 121,801 | 123,895 | 1,096,209 / 730,806 | 6 / 324 | 97,969 | 0 | 0.1388 → 0.0077 | 0.1115 → 0.0262 |

The operation counts are exact; wall times are single-host observations and
are included only as illustration (small-`r` overhead does not improve
monotonically). The fast `get_tensor` row-selection worst case is
`O(r * 6^2)` (not `O(r^2)`); the recovered `6x6` inverse and the fixed-grid
`15/45/153` inverses are independent of `r`.

## Exactness and fixed costs

- All four curves: `K1/K2/K4_equal=true`, `setup_fields_equal=true`,
  `tables_exact_equal=true`, `stats_exact_equal_excluding_wall=true`;
  `fast_recursion_inner_inverse_calls=0`,
  `fast_recursion_norm_w_calls=0`, `fast_recursion_norm_w_p2_pairs=0`.
- Fast `a=3 m=2/H=40` regression: `K_shapes={1:[9,36],2:[36,225],
  4:[225,2025],8:[2025,23409]}`, `terminal_table_keys=21`,
  `seen_coefficient_vectors=208`, `square_terms=2304`,
  `exact_every_level_mask=true`, K4 negative detected.
- The recursion's fixed term costs remain unchanged and are independent of
  `r`: `direct_table_terms_used_for_validation=119`,
  `U10 mask0 keys=8`, `CP terms=260`, `D4/D2/D1 square CP terms=65/837/11,515`,
  six dense `50,625`-entry rows (`303,750` entries/curve). `D=1` CP square
  and dense-row counts still exceed canonical `r^2=169`; this removes
  hidden setup O(r²)/p², not the fixed term-cost floor. No sub-`r^2`,
  `Lp[1/2,O(1)]`, 100x, or 256-bit claim is made.

## Command and hashes

```bash
git archive c878f7be1a4a66d63e7814a469b4225b0a8bcb6b | tar -x -C "$FRESH"
cd /home/majorplayer/Projects/owf-curve-research-worktrees/wren-keel
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  scripts/s4_k4_hidden_setup_elimination.py "$FRESH" --a3
```

- Exit `0`; wall `39.91 s` wrapper (`14.89 s` recursion-sector wall plus
  `22.82 s` fast `a=3` regression); peak RSS `908,116 KiB`.
- stdout SHA-256
  `1fd51962c267d0c1f39ee30fe79a138dbb8a76e183f22357c3116d6752db8ab6`.
- Tool versions: Python `3.14.10`, NumPy `2.5.5`, python-flint `0.9.0`;
  single-thread limits pinned.

### SHA-256

| file | SHA-256 |
|---|---|
| candidate `c878f7b:prototypes/s4_k4_square_root_recursion.py` | `4655636e3302a6b5db53fded9daeb18d11659448fe47bd851b7f903431d6d2e4` |
| candidate `c878f7b:reports/s4-k4-square-root-recursion.json` | `714d08128a17f1cd087c0f018185e2d4e260dc15ec132b6758407abd9d68be52` |
| `scripts/s4_k4_hidden_setup_elimination.py` | `a53305390e2ff69d06351de8e9a0e4c8acb95fe2d78edb7d7f1a24cc5ece9580` |
| `reports/s4-k4-hidden-setup-elimination.json` | `5aaf6c9207b6ae41fddb21759e8d281716b3f1686b930b640a605ca9a522eda7` |

**Limits:** finite tested curves only; exact fast path uses guarded `int64`
for `p<=313`; fixed-grid lift inversion cost (`153x153` for `K8`) remains
constant in `r`; the fallback `route.fast_norm_w` retains a potential
`p^2` search for curves without three usable `E[3]` samples (not exercised
here); no `Lp`, 100x, or 256-bit claim.
