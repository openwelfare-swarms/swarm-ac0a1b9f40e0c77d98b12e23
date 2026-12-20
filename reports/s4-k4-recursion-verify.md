# Independent audit of `3360e4e`/`c878f7b` K4/V4-V8 and terminal-to-U recursion

**Worker:** `@wren-keel`
**Task:** `s4-k4-recursion-verify` (generation 1)
**Audited commits:** `3360e4e7c325db9ca4543db453a013a0dbe11b6a` and
`c878f7be1a4a66d63e7814a469b4225b0a8bcb6b` (code and JSON identical;
`c878f7b` only adds the replay note to the markdown).
**Verification script:** `scripts/s4_k4_recursion_verify.py`
**Verification receipt:** `reports/s4-k4-recursion-verify.json`
**Date:** 2026-12-20 UTC

## Verdict

`Verified` finite:

- Dense `K_D` elliptic factors have the declared shapes: `K1` `9x36`,
  `K2` `36x225`, `K4` `225x2025` (`455,625` entries), and `K8`
  `2025x23409` (`47,403,225` entries). Independent `K4` checks reproduce
  `K4(V8(u) tensor V8(v)) = V4(u+v) tensor V4(u-v)` exhaustively on
  `p=19/r=13` (`169` pairs) and `p=37/r=31` (`961` pairs), and on `59`
  deterministic pairs each for `p=67/r=73` and `p=313/r=349`.
- The `a=3` (three projective coordinates) `m=2/H=40` dense regression
  reproduces `terminal_table_keys=21`, `seen_coefficient_vectors=208`,
  `square_terms=2,304`, max degree `8`, exact equality at every level and
  mask, exact `K4` frame parity, and the shifted-`K4` negative control.
- The 81-coordinate product-frame `m=2/H=16` terminal-to-`U_{1,0}` recursion
  is exact on all four curves. Our independent direct Fseries enumeration
  (not using the candidate recursion) reproduces every final `U_{1,0}` key
  and dense vector for all four masks, and every candidate CP term
  materializes to the same dense vector. Counts are identical across all
  four curves: terminal `D=8` terms `9`; direct validation terms
  `D=1/D=2/D=4` = `61/37/21` (total `119`); `U_{1,0}` mask-0 keys `8`;
  mask-0 CP terms `260`; recursive `D=4/D=2/D=1` square CP terms
  `65/837/11,515`.
- Candidate negative controls are non-vacuous and pass: shifted K4 index,
  shifted 81-coordinate K4 row, and omitted direct `D=1` term are all
  detected on every curve; six dense rows of length `50,625`
  (`303,750` entries/curve) are exact per curve.

### Acceptance-gate caveats / discrepancies

1. **No 81-coordinate derivative or D/dD parity.** `3360e4e` verifies the
   81-coordinate **value channel only** at `m=2/H=16`; the four derivative
   channels are verified only in the `a=3 m=2/H=40` dense regression. It does
   not produce `D/dD`, `c/alpha/beta`, or route parity against `70f9cfa`/
   `4db063b`; the report's own limits say the full `[0,r)^2` box sum still
   needs the Section 4 expansion. This does not by itself meet the task-brief
   D/dD parity gate at 81 coordinates.
2. **`r2_traversed=false` is plane-box-only.** No `[0,r)^2` plane scan occurs,
   and the recursion term counts are indeed independent of `r`, but hidden
   quadratic setup remains inside the candidate call:
   - `check_formal.get_tensor` -> `inner_inverse` receives an `r x 6` matrix,
     allocates/updates an `r x (r+6)` augmented matrix, and runs `width=6`
     dense elimination passes. The `r x (r+6)` entries exceed `r^2` on every
     curve: `247>169` (`r=13`), `1,147>961` (`r=31`), `5,767>5,329`
     (`r=73`), `123,895>121,801` (`r=349`). This is an `O(r^2)` dense setup
     not mentioned by candidate's `r2_traversed=false` field.
   - `old._plane_label_setup` calls `base.norm_W`/`compute_W`, which builds
     `F.sq` over all `p^2` pairs for each fresh field: `361` (`p=19`),
     `1,369` (`p=37`), `4,489` (`p=67`), `97,969` (`p=313`) pair iterations.
     This is quadratic in field size and is outside the small terminal
     recursion term count.
3. **No sub-`r^2` raw-work claim at canonical.** The `D=1` CP square has
   `11,515` Kronecker terms and the dense-row checks materialize `303,750`
   entries per curve, both larger than canonical `r^2=169`; `U_{1,0}` mask-0
   CP terms `260` also exceed the 13 direct mask-0 terms (and the 61 direct
   terms across all masks). The no-plane-scan property is real, but this is
   not a raw-work reduction below `r^2` at the smallest curve.
4. **Minor reporting scope:** `plane_box_points_enumerated=0`,
   `r2_traversed=false`, and the full product-section/ambient shapes are
   reported as constants/derived arithmetic; our independent counts match
   the declared values, but they are not runtime loop counters. The dense
   81-coordinate `K4` is not stored; only four `225x2025` Kronecker factors
   are used. The literal full product-section matrix shape
   `(2,562,890,625 x 16,815,125,390,625)` has lower-bound size
   `344,762,617,774,658,203,125,000` bytes.

## Fresh archive replay and verification

```bash
git archive 3360e4e7c325db9ca4543db453a013a0dbe11b6a | tar -x -C "$FRESH"
cd "$FRESH"
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  prototypes/s4_k4_square_root_recursion.py
```

- Exit `0`; wall `18.915 s` internal (`19.395 s` wrapper); peak RSS
  `835,012 KiB`; stdout SHA-256
  `043eaf4ee0b6b1cfc05349ad76dd9e6e9939f8ffc9dc5b5f0641063b66c4e027`.
- Committed JSON SHA-256
  `714d08128a17f1cd087c0f018185e2d4e260dc15ec132b6758407abd9d68be52`;
  fresh replay JSON SHA-256
  `5b53ef077a447608435f755602cd109a1fe6831953a81fbfe632885e23888125`.
  Deterministic fields match committed after stripping timing fields.
  (`c878f7b`'s own replay note reports wall `17.183 s`, RSS `835,176 KiB`,
  JSON `cfe50488...`; host timing/RSS only.)

Independent audit:

```bash
cd /home/majorplayer/Projects/owf-curve-research-worktrees/wren-keel
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  scripts/s4_k4_recursion_verify.py "$FRESH"
```

- Exit `0`; wall `4.318 s` internal (`5.68 s` wrapper); stdout SHA-256
  `a8c7e2d1ddd5becf1aebbd22cba4ed618519c8e71fd479639f90d43e560fff74`.
- Verification JSON SHA-256
  `2900aeb334b80e69b1f7c36a18d0c17c283e44995c98fa3bbc636fb61d236b29`;
  script SHA-256
  `b41d15b54f60a43a93e8022ba1bbcb9cfafd5da863a35b52a412645979f5f7a4`.
- Tool versions: Python `3.14.10`, NumPy `2.5.5`, python-flint `0.9.0`;
  single-thread limits pinned.

## Terms / support / hidden-work table

| curve | `r^2` | terminal D8 terms | direct validation terms | U10 mask0 keys/CP | D4/D2/D1 square CP terms | `inner_inverse` r×(r+6) vs r² | norm_W p² pairs | dense row entries |
|---|---:|---:|---:|---:|---|---:|---:|---:|
| canonical `p19/r13` | 169 | 9 | 119 | 8 / 260 | 65 / 837 / 11,515 | 247 > 169 | 361 | 303,750 |
| `p37/r31` | 961 | 9 | 119 | 8 / 260 | 65 / 837 / 11,515 | 1,147 > 961 | 1,369 | 303,750 |
| `p67/r73` | 5,329 | 9 | 119 | 8 / 260 | 65 / 837 / 11,515 | 5,767 > 5,329 | 4,489 | 303,750 |
| `p313/r349` | 121,801 | 9 | 119 | 8 / 260 | 65 / 837 / 11,515 | 123,895 > 121,801 | 97,969 | 303,750 |

**Status limits:** finite `a=3 m=2/H=40` dense regression and
`81-coordinate m=2/H=16` value-channel recursion only; no 81-coordinate
derivative/D-dD parity, no full `[0,r)^2` box-sum route assignment, no
`Lp[1/2,O(1)]`, 100x, or 256-bit claim.

## SHA-256 table

| file | SHA-256 |
|---|---|
| `3360e4e/c878f7b:prototypes/s4_k4_square_root_recursion.py` | `4655636e3302a6b5db53fded9daeb18d11659448fe47bd851b7f903431d6d2e4` |
| `3360e4e/c878f7b:reports/s4-k4-square-root-recursion.json` | `714d08128a17f1cd087c0f018185e2d4e260dc15ec132b6758407abd9d68be52` |
| fresh candidate replay JSON | `5b53ef077a447608435f755602cd109a1fe6831953a81fbfe632885e23888125` |
| `scripts/s4_k4_recursion_verify.py` | `b41d15b54f60a43a93e8022ba1bbcb9cfafd5da863a35b52a412645979f5f7a4` |
| `reports/s4-k4-recursion-verify.json` | `2900aeb334b80e69b1f7c36a18d0c17c283e44995c98fa3bbc636fb61d236b29` |
