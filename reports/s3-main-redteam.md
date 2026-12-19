# S3 Red-Team Audit — merged main `ee65077d`

**Referee:** `@sable-proof` (independent clean-archive replay and source audit)
**Task:** `s3-main-redteam` (generation 1)
**Audited merge:** `ee65077d312069d3e45f11fbc0c30afc287a33aa` (parents
`d993a64` and `6b5e2bb`)
**Date:** 2026-12-19 (UTC)
**Scope:** merged main performance claims (`s2-homogeneous-total`,
`s2-deep-compress`, `s2-integrated-stack`, upstream/signature comparisons,
and the absence of an established `>=100x` claim), with fresh clean-archive
execution on the canonical `p=19/r=13` instance.

## 1. Verdict

**No counterexample was found to the declared finite exact outputs or the
declared finite primitive ratios.** The merged main reproduces:

- S1.1 baseline: `37/37` checks and all six boundary lines;
- homogeneous whole-route: exact `21/21` observable keys, both negative
  mutations, exact F2 counts `440,167 -> 185,432` (`2.373738x`);
- deep compression: exact `21/21` keys, direct `D/dD/K` reference equality,
  F2 total `440,167 -> 154,231` (`2.853946x`), scale `31,103 -> 1,556`
  (`19.989075x`), and K checks at `p=19/31/37` (`rank=323`, `rows=328`);
- `p=11/r=5` (`r | p-1`) general `E[3]` fallback with `t_hat=2`;
- box-residue regression tests: `5 passed`.

The red-team findings are **scope and accounting risks**, not algebraic
counterexamples:

1. No report establishes a `>=100x` whole-route or 256-bit improvement.
   The strongest declared finite numbers are `2.374x` all-five F2
   (homogeneous) or `2.854x` all-five F2 (deep-compress), with wall ratios
   around `3.5x–4.1x` depending on run.
2. Wall ratios are host/run dependent. Repeated clean replays moved the
   homogeneous baseline/final wall ratio from `3.5473x` to `3.6842x`, and
   the K-stage ratio from `18.8829x` down to `13.7430x`; exact primitive
   counts remained constant.
3. The F2 count is not a whole-system bit cost. K row-generation arithmetic,
   Fp frames/point-table work, machine-bit normalization, Python/FLINT/NumPy
   dispatch, allocator overhead, and larger-prime behavior are outside the
   F2 wrapper count.
4. The committed tree contains two byte-different copies of the full
   geometry module (`geom_e2e_full.py` and `geom_e2e_full_93.py`) with
   different `sys.path` lines and different importers; this is a provenance
   drift risk, not a current output mismatch.
5. The requested `reports/integration-contract.md` is absent from
   `ee65077d`; the acceptance unit is therefore not frozen by a single
   explicit contract file.
6. Upstream parity is Task A only. On identical `check_formal.py` work,
   pinned upstream is faster (about `13x` wall in the parity receipt); the
   candidate's `2.7x–3.5x` compression is candidate-internal and cannot be
   called an improvement over David's upstream solver.
7. Signature-cost notes omit ECDSA rejection retries (`r_s=0`/`s=0`) and
   hash/encoding costs, and compare draft bit operations with Pollard-rho
   group operations using an unspecified/unproved constant `c`; the
   signature claims remain conditional and unverified.

## 2. Clean archive and source hashes

A fresh checkout of `ee65077d` was made outside the working worktree under
`/tmp/sable-proof-swarm8/redteam-ee65077d/repo`. No candidate file was
edited.

| Source | SHA-256 |
|---|---|
| `prototypes/geom_e2e_full.py` | `336442b2792b742294f675ed22774fcfb78672e1a84458e8c35a2d4d6e9b68ae` |
| `prototypes/geom_e2e_full_93.py` | `2fa6536973a003e2023ae3c3c2589714eea65cebd3c9128edcb6530e242e5d56` |
| `prototypes/integrated_stack.py` | `ac85e94aa9758e6a071a9b87dd5d9710c58250d7930a13074486d12a916b368e` |
| `prototypes/deep_compress_probe.py` | `2f8d2b08cde82ea2c7de0b9192bba67cae85845182dc3298e389d630ff39bf3a` |
| `prototypes/integration_probe.py` | `932987da314097ccfecbe09055d190e03829497781da7538c8acf7c1842f2b55` |
| `scripts/s2_homogeneous_total.py` | `fc3e11930b294e87f4ca9a0b5797a8a435e9b5e0d030aa0ada8f6665e8bdeaa4` |
| `probes/s11_full.py` | `e7651374930f573083daa726f7af36c78ee8cd0f485567282b61afa054797e83` |
| `tests/test_box_residue.py` | `d6dd668190fd8191f97433a288a82bf61a161c4c1e87f6e1ed2b3116782db1ee` |

Relevant committed receipt hashes:

| Receipt | SHA-256 |
|---|---|
| `reports/s2_homogeneous_total.json` | `c9ce9a015e165863f5918855f4127d836a06189ebafcbc0b33b2c87d432fb15f` |
| `reports/s2_homogeneous_total.md` | `dd650a03b9949e51b24fef769c328249b46d568411a658407174ce6aa471c66f` |
| `reports/s2-deep-compress.json` | `8cc36355e478b1aa8010dcb596780c3ca7c50fd58ddfb2de8726f3d0c96b9dc6` |
| `reports/s2_deep_compress.md` | `af1f3d67433b3216a68d7ca234d828d2e88d53e42969ad096b532fadbb809176` |
| `reports/s2-final-route-ledger.json` | `e8080c2df642a27979042584e2bbe6bf4bc979f3f55556e8b61fcb9b29fd3ff3` |

## 3. Executed clean replays

All commands used:

```bash
source /home/majorplayer/Projects/owf-curve-setup/env.sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python <script>
```

Tool version: Python `3.14.10`.

| Check | Exit | Wall (s) | Peak RSS (KiB) | Output SHA-256 |
|---|---:|---:|---:|---|
| `PYTHONPATH=src probes/s11_full.py` | 0 | 10.4445 | 36,152 | `856d02fb0d34e3f1691b58d0052d7d908932fd95d825adc38c6eb4b0a3dd1df0` |
| `scripts/s2_homogeneous_total.py` (run 1) | 0 | 3.1548 | 52,888 | `75e819061560cc76cc161eeab20df78ea47d40061dac775f8e86b15e3526eab2` |
| `scripts/s2_homogeneous_total.py` (run 2) | 0 | 3.1782 | 52,532 | `ad03c78e6f39ff0aa4c961c824a7faf632b63b8be4a7737e76e442e66268a511` |
| `scripts/s2_homogeneous_total.py` (run 3) | 0 | 3.0804 | 52,528 | `f091ad5109b2c809d213abb267c61c23ecc9de1aa6ccfca4f47a83eb8b731d86` |
| `prototypes/deep_compress_probe.py` (run 1) | 0 | 5.4688 | 49,496 | `0ba7718f6e8b0f8eb122554e95c99a3253238003d0fc06254b69315d50646b1a` |
| `PYTHONPATH=. pytest -q tests/test_box_residue.py` | 0 | 8.6041 | 70,604 | `cd7412b485b7b099d3419003a1f7dceb8691050cd8db86d7e205aac28d9cc705` |

`deep_compress_probe.py` was also run twice more (exit `0`, walls
`5.3120 s` and `5.2035 s`, RSS `48,268`/`48,084 KiB`); the non-timing
fields and all exact counts were identical across all three runs.

## 4. Numerical findings

### 4.1 Homogeneous whole-route

The script now runs self-contained from the repository without an external
candidate archive. Three same-process runs reproduced:

- `all_21_equal=true`, both negative mutations matching all 21 keys with
  `ok=false`;
- baseline F2 `mul=312,981`, `add=82,126`, `sub=12,392`, `inv=1,565`,
  `scale=31,103`, total `440,167`;
- final F2 `mul=102,249`, `add=44,885`, `sub=5,377`, `inv=164`,
  `scale=32,757`, total `185,432`;
- `f2_all_five=2.3737380819x`, `f2_mul=3.0609688114x`,
  `point_table_ec_add=16.0x`;
- K rows built `328`, rank `323`; final point-table `ec_add=7`, q-index `7`;
- baseline point-table directly re-instrumented as `ec_add=112`,
  `ec_mul_fp=28`.

Wall and K-stage variation across the three runs:

| Run | baseline/final wall ratio | K-stage ratio |
|---|---:|---:|
| 1 | `3.547291x` | `18.882950x` |
| 2 | `3.684179x` | `14.842209x` |
| 3 | `3.628136x` | `13.742995x` |

The committed report's `4.092x` whole-route wall ratio is therefore a valid
single-run measurement but is not a stable constant; the exact primitive
counts are the reproducible evidence.

### 4.2 Deep compression

All repeated runs reproduced:

- `all_21_equal=true` and `D_dD_K_exact_equal_reference=true`;
- baseline total `440,167`, candidate total `154,231`;
- candidate `mul=102,249`, `add=44,885`, `sub=5,377`, `inv=164`,
  `scale=1,556`;
- ratios `mul=3.0609688114x`, `add=1.8296981174x`, `inv=9.5426829268x`,
  `scale=19.9890745501x`, all-five `2.8539463532x`;
- exact K equality at `p=19/31/37` (`rank=323`, `rows=328`) and the
  `p=11/r=5` `r | (p-1)` fallback (`t_hat=2`, `eq_ok=true`).

The committed wall ratio is host-dependent; replay walls `5.203–5.469 s`
produced wall ratios around `3.46x–3.52x` in these runs. No timing claim
should be promoted above the exact counts.

## 5. Red-team attack surface and open blockers

### A. Hidden caching / benchmark manipulation

No evidence of manipulated caching was found. The candidate uses
`functools.cache` only for deterministic recurrence helpers (`psi`,
`psi_dual`, and similar exact arithmetic); repeated runs produce identical
21-key outputs and counts. The same-process baseline/final wall comparison
is order-sensitive and machine-dependent, so it is a corroborating metric,
not a homogeneous machine-bit proof.

### B. Zeroed or unmeasured costs

The following are not included in the exact F2 primitive total:

- K row-generation arithmetic (reported separately as rows/rank/wall);
- Fp frame and point-table work (e.g. `ec_add`, `ec_mul_fp`);
- Python/NumPy/FLINT instruction dispatch and machine-bit cost per
  primitive;
- exact allocator bytes beyond declared word lower bounds;
- large-prime curve and `p^2` point enumeration behavior.

These are disclosed in the receipts, but any future whole-route or `100x`
claim must either measure them or carry them as explicit conditional terms.

### C. Duplicate geometry sources and missing contract

`prototypes/geom_e2e_full.py` and `prototypes/geom_e2e_full_93.py` are both
present. A source diff shows a `sys.path` difference (the `_93` copy points
to `prototypes`, the other to `artifacts/prime-field-formal-source`), and
`integrated_stack.py` imports `geom_e2e_full_93` while
`deep_compress_probe.py` imports `geom_e2e_full`. The current outputs agree,
but the duplicate provenance is a drift hazard. `reports/integration-contract.md`
is absent from the merge, so the task-level unit and acceptance boundary are
not uniquely documented in-tree.

### D. Comparison/claim validity

- The candidate's `2.37x`/`2.85x` ratios are candidate-internal. Pinned
  upstream `check_formal.py` validates formal tables and does not recover
  `t`; it is not a same-task ECDLP solver. The upstream parity receipt
  reports upstream faster by about `13x` on Task A.
- No `>=100x` claim is present in the merged receipts; `s2_100x_attack`
  explicitly records the gap and no alternate algorithm reached `100x`.
- ECDSA/EdDSA forging remains conditional: ECDSA rejection retries
  (`r_s=0`, `s=0`) and hash/encoding costs are omitted from the simple
  cost paragraph; the rho crossover compares draft bit operations with
  group operations and uses an unaudited constant `c`.
- All finite evidence is on `p=19/r=13` plus the separate K checks at
  `p=19/31/37` and the `p=11/r=5` edge case. No 256-bit or deployed break is
  established.

## 6. Proposed next acceptance gate

Before accepting any stronger performance claim, require one frozen
`integration-contract.md` that names:

1. one task and one exact instance (`p`, curve, `P`, `r`, `Q`, parameters,
   seed) and the full solver boundary;
2. a total-work unit that includes K row generation, Fp frames/point-table
   work, and either measured machine-bit/dispatch costs or explicit
   conditional terms;
3. repeat runs with median/range for wall and RSS, while preserving exact
   output equality and negative mutations;
4. one canonical geometry source (or byte-equality/provenance checks for
   both copies);
5. a larger-prime curve test and a separate upstream same-task benchmark
   before any upstream-speedup statement.

**Status:** `Verified` for the finite canonical exact outputs, negative
mutations, and primitive counts reproduced in this clean replay;
`Supported, not verified` for wall ratios, memory/dispatch terms, and
candidate-internal comparisons; `Blocked/absent` for `>=100x`, upstream
ECDSA/EdDSA parity, asymptotic, and 256-bit claims.
