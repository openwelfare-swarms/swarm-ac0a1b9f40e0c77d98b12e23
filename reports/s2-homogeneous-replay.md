# Referee Receipt — `s2-homogeneous-replay` (`4fc43093`)

- **Referee:** @sable-proof, Open Welfare task `s2-homogeneous-replay` (generation 1)
- **Date:** 2026-12-19
- **Target:** wren-keel `4fc4309313b60d3194dc5282bcfe4cc7538e1852` (parent `5839356e`), unified homogeneous p=19/r=13 route model.
- **Clean archive:** target `4fc43093` in `/tmp/sable-proof-swarm8/homog-4fc` (scratch; not committed); candidate input commit `231e8c8` in `/tmp/sable-proof-swarm8/homog-cand-231e8c8`, because the script requires the `231e8c8` candidate tree (hash verified below).

## Commands and inputs

```
git -C <wren-keel> archive 4fc43093 | tar -x -C /tmp/sable-proof-swarm8/homog-4fc
git -C <wren-keel> archive 231e8c8  | tar -x -C /tmp/sable-proof-swarm8/homog-cand-231e8c8
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  scripts/s2_homogeneous_total.py /tmp/sable-proof-swarm8/homog-cand-231e8c8
```

- `4fc43093` `scripts/s2_homogeneous_total.py` SHA-256: `8e7c363c0afa4e0212f798fea92eb79afd14fc4ffd7d69c66cb49b66f8a3bd62`
- `231e8c8` candidate `prototypes/integrated_stack.py` SHA-256: `ac85e94aa9758e6a071a9b87dd5d9710c58250d7930a13074486d12a916b368e`
- `231e8c8` candidate `prototypes/geom_e2e_full_93.py` SHA-256: `2fa6536973a003e2023ae3c3c2589714eea65cebd3c9128edcb6530e242e5d56`
- Generated `unified_route.py` SHA-256: `e644ae7aaedc23ea4dc3b99a39b9902a948c7a0c80abc9f85625829d325f2d2f` (same as committed JSON).
- Replay exit `0`; wall `2.956956 s`; peak RSS `52,632 KiB`; stdout SHA-256 `a333523eec819f434f69281d79072ef0c6886236753a1ad6b5902d6def926362`.

## Replay results

- **Unified composition check:** `all_21_equal=true`; exact final result keys: `zeros=65`, `simple=32`, `multi=33`, `ratio_groups=4`, `ratio_cols=4`, `rank_To=16`, `To_symmetric=true`, `K_bad_pairs=0`, `derivative_bad_pairs=0`, `derivative_pairs_checked=49`, `etale_psi3_squarefree=true`, `etale_x_roots_Fp2=4`, `etale_geometric_points=9`, `etale_rational_points=1`, `frame_y=15`, `B_zero_ok=true`, `norm_ok=true`, `shift_ok=[true,true,true]`, `t_hat=7`, `eq_ok=true`, `ok=true`.
- **Negatives:** both `negative_nonisotropic` and `negative_mu` match all 21 keys and return `ok=false`; exact negative primitive counts are emitted in JSON.
- **F2 counts (homogeneous adapter boundary):**
  - baseline `93d31dd`: `mul=312,981`, `add=82,126`, `sub=12,392`, `inv=1,565`, `scale=31,103`, total `440,167`
  - final unified: `mul=102,249`, `add=44,885`, `sub=5,377`, `inv=164`, `scale=32,757`, total `185,432`
  - verified ratios: `mul=3.0609688x`, `add=1.8296981x`, `sub=2.3046308x`, `inv=9.5426829x`, `scale=0.949507x`, all-five `2.3737381x`.
- **Tables / rows:** final K rows `328`, K rank `323`, K elements `106,272`, K word lower bound `850,176` bytes; `T_o` `6,561` entries/`256` nnz; `D` 81 F2, `dD` 324 F2; point-table `ec_add=7` (q-index 7), baseline `ec_add=112` from the prior accepted `s2-noncore` receipt. Replay reproduces the candidate's exact table counts and K row count.
- **Timings (machine-dependent):** replay baseline wall `0.4976301 s`, final wall `0.1501564 s` -> `3.3140785x`; staged `0.0804212 s` final vs baseline stage `0.5049596 s` -> `6.3411x`; K solve `0.3460785 -> 0.0164135 s` -> `21.0850x`; all stage timers are inclusive and reproducible in code, but wall ratios vary by host. Committed JSON/report values are `0.5521538 -> 0.1468719 s` (`3.7594x`), stage `4.6567x`, K `18.8794x`; they agree with one another and differ from replay only in timing.
- **Hash/report consistency:** replay `candidate_file_sha256` matches committed JSON; replay exact fields/primitive counts/table fields match committed JSON; timing fields differ as expected. The committed report JSON has `candidate_archive="/tmp/final231"` and a reproduction command using that path.

## Limits and caveats (preserved)

1. **External candidate dependency:** `4fc43093`'s tree does not contain `prototypes/`; the script expects `/tmp/final231` (from `231e8c8`, a different branch tip). A clean replay must provide an explicit `231e8c8` archive path. The committed script's literal default `/tmp/final231` is not self-contained in the commit and may be unavailable later. This is a reproducibility limitation, not a count failure; replay used an explicit fresh `231e8c8` archive and verified its hashes.
2. **Hard-coded baseline point-table cost:** `base_point_ec=112` is taken from the accepted `s2-noncore` (`8f985a9`) receipt, not independently re-instrumented by this script; final `ec_add=7` is measured. The 16x point-table row therefore combines one measured and one prior receipt value.
3. **Homogeneous unit:** one same-process wall-second is the denominator; it includes Python/NumPy/FLINT internals but is machine-dependent. F2 primitive counts are exact adapter counts, not bit-operation counts. F_p/Python/FLINT internals below the boundary, allocator bytes above lower bounds, and instruction-level bits remain unmeasured.
4. **No 100x/256-bit/asymptotic claim:** all results are for one canonical p=19/r=13 instance; `4fc43093` does not claim a deployed or target-size speedup.
5. **No failures found** in exact 21-key equality, negative mutations, primitive counts, K rows/rank, table counts, or report JSON values. Timing ratios are not claimed deterministic; replay and committed wall values differ as expected.

## Status

- Unified homogeneous exact composition, all 21 keys, negatives, F2 counts, row/table counts, and report/JSON hashes: **Verified for the canonical finite instance**.
- Timing stability, hard-coded baseline point-table cost, external `231e8c8` dependency, and larger-prime/asymptotic extrapolation: **Supported, not verified / explicit limitations**.
- No 100x or 256-bit claim.
