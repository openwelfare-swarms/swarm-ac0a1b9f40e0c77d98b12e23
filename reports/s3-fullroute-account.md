# S3 full-route accounting gate (`s3-fullroute-account`)

**Status:** `Verified` for exact same-task accounting on canonical `p=19/r=13`
(21/21 observable keys, K/`T_o`/étale/frame/checks/verification and both
negative mutations); no asymptotic, 256-bit, or `100x` claim. The `12.063x`
is an **exact F2 adapter-all-five count ratio on a same-task full route**, not
a wall-time or cryptographic-size claim.

## Instance and method

Canonical instance: `p=19`, `E: y^2=x^3+2`, `P=(4,3)`, order `r=13`,
`Q=(8,1)=[7]P`; inputs only `(p,A,B,P,Q,r)`.

The probe `prototypes/s3_fullroute_account_probe.py` runs the accepted baseline
`93d31dd` (`geom_e2e_full_93.solve_public`) and the accepted structural full
route (`structural_probe.solve_structural`, tree `feb8837`/published `529d3d7`)
in one pinned single-thread process with the same exact counters. One exact
`F2` adapter call (`mul/add/sub/inv/scale`) is one declared primary unit.
Below-`F2` helpers are counted exactly in their own classes and are *not* mixed
into the F2 total. Wall seconds include all Python/NumPy/FLINT internals.

## Full-route F2 accounting (same task, same 21 keys)

| route | mul | add | sub | inv | scale | total F2 | wall (s) |
|---|---:|---:|---:|---:|---:|---:|---:|
| baseline `93d31dd` | 312,981 | 82,126 | 12,392 | 1,565 | 31,103 | **440,167** | 0.681 |
| structural `529d3d7` | 24,851 | 5,170 | 5,377 | 165 | 925 | **36,488** | 0.104 |
| baseline/structural ratio | **12.594x** | **15.885x** | 2.305x | 9.485x | 33.625x | **12.063x** | 6.535x |

The `12.063x` F2 all-five ratio is exact and same-task: the structural route
computes the same `D` (81), `dD` (324), 65 zeros, 32 simple zeros, 33 multi,
4 ratio groups, `rank_T_o=16`, `K_bad_pairs=0`, `derivative_bad_pairs=0`,
étale checks, `B_j·B_j=r`, `[t_hat]P=Q`, `t_hat=7`, and both negative checks
that fail cleanly (`ok=false`, `t_hat=null` for `negative_nonisotropic`;
`negative_mu` fails both routes, with structural post-synthesis `dD[0]`
scaling recorded separately in JSON).

The earlier `216.086x` minimal no-K/no-DL result (`2,037` F2) remains a
**separate minimal recovery task** and is not a full-route comparator.

## Red-team missing stages accounted explicitly

All below-`F2` classes are recorded in `reports/s3-fullroute-account.json`:

- **Point table / plane index:** baseline `112 ec_add_fp`, `28 ec_mul_fp`
  (repeated scalar-mul construction) vs structural `7 ec_add_fp` sequential
  scan stopping at `Q`. `q_index=7=t` on this canonical instance; this is a
  public-computation shortcut and exposes `t` on the small instance.
- **K stage:** baseline incremental elimination examines 92 point pairs and
  attempts 736 rows (323 rank-increasing), `238,464` row entries, `1,059`
  NumPy `flatnonzero` calls (631 nonempty). Structural `fast_k` examines 41
  point pairs (`82 ec_add_fp`), builds 328 rows, rank 323, `106,272` row
  entries, 48 nonzero K entries; FLINT RREF in `~0.029 s` (recorded in JSON).
  K checks (49 derivative pairs, `bad_val=0`, `bad_der=0`) are retained in both.
- **Bounded B search:** `L=isqrt(13)+2=5`, search box `(2L+1)^4=14,641`
  vectors, `112` norm-`r` vectors, `in-plane=8`, `accepted=8` orthogonal
  bases; plane set `r^2=169`; two single-label plane evaluations
  (`2*169=338` plane terms) recover `c/cp`; 81 D and 324 dD are synthesized.
  The search has no large-`r` complexity proof and grows with `r`.
- **Other below-F2 exact counts (baseline → structural):** `ec_add_fp`
  529 → 160, `ec_mul_fp` 73 → 14, `_ec_mul` 33 → 2, direct `inverse`
  554 → 150, `pow` 16,647 → 12,856 (nonnegative exponent sum
  17,380 → 23,983; note structural uses larger exponents in the two label
  sums), `_monoms2` 621 → 519, `_basis_cols` 64 → 8, `compute_W` 2 → 1.
- **To / étale / checks / frame / verification:** both routes compute
  `To` 81×81 (`6,561` Fp2 entries, `256` nonzeros), rank 16, symmetric
  check, psi3 squarefree, étale x-roots 4 and 9 geometric points, frame
  `y=15`, and `[t_hat]P=Q`; all are included in the measured calls and walls.

## Tables, word model, and unmeasured terms

Declared 8-byte word lower bounds are recorded for `D` (1,296 B), `dD`
(5,184 B), K (2,592 B; 48 nnz), `To` (104,976 B; 256 nnz), frames (624 B),
baseline K rows (1,907,712 B), structural K rows (850,176 B) and B search
(14,641 candidate vectors). `p=19` has 5-bit modulus, 10-bit F2 elements and
10-bit pre-reduction modular products.

Unmeasured/explicit limits:

- per-primitive machine-bit/instruction cost (wall includes Python/NumPy/FLINT
  internals, no bit-operation count);
- allocator bytes above declared word lower bounds and dispatch overhead;
- host clock variability (single recorded process; wall ratio 6.535x is
  machine-dependent);
- no large-`r` complexity proof for the bounded B search (`14,641` search
  vectors at `r=13`);
- `q_index=t` exposure; no asymptotic or 256-bit bridge; no 100x claim;
- minimal no-K/no-DL `2,037` F2 is a different recovery task, kept separate.

## Reproduce

```
source /home/majorplayer/Projects/owf-curve-setup/env.sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python prototypes/s3_fullroute_account_probe.py
```

Artifacts: `prototypes/s3_fullroute_account_probe.py`,
`reports/s3-fullroute-account.json`, `reports/s3-fullroute-account.md`.
Recorded run: output tee `/tmp/s3_fullroute_account.out`, exit 0, wall
`3.117s` for the probe process (includes both routes, negatives, inventory
and JSON), peak RSS `51,008 KiB`; recorded route walls baseline `0.681s`,
structural `0.104s` (ratio `6.535x`), exact F2 totals `440,167` → `36,488`
(`12.063x`). No upstream edits.
