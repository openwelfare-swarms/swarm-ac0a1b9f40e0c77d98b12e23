# Dense K4/V4-V8 factor and terminal-to-U_{1,0} square-root recursion (`s4-k4-square-root-recursion`)

**Status:** `Verified` finite dense elliptic `K_D` factors (`K1`, `K2`, `K4`,
`K8`), exact `a=3` `m=2/H=40` terminal-to-`U_{1,0}` regression, and exact
81-coordinate product-frame `m=2/H=16` terminal-to-`U_{1,0}` recursion on
`p=19/r=13`, `p=37/r=31`, `p=67/r=73`, and `p=313/r=349`; **no**
`Lp[1/2,O(1)]`, `100x`, or 256-bit claim.

## What is instantiated

`prototypes/s4_k4_square_root_recursion.py` implements:

1. **Dense elliptic `K_D` factors** from
   `check_formal.get_tensor(cf.frames(...))(D)`:

   | `D` | `K_D` shape | entries |
   |---:|---|---:|
   | 1 | `9 x 36` | 324 |
   | 2 | `36 x 225` | 8,100 |
   | 4 | `225 x 2025` | 455,625 |
   | 8 | `2025 x 23409` | 47,403,225 |

   The 81-coordinate `K_D` tensor is the exact Kronecker product of four
   dense elliptic `K_D` factors: `K_D^E4 = K_D tensor K_D tensor K_D tensor
   K_D`. On the product-section basis `V_D(E^4) = tensor_i V_D(E)`, the full
   dense `K4` shape is

   ```
   (50,625^2, 4,100,625^2)
     = (2,562,890,625, 16,815,125,390,625).
   ```

   In the ambient 81-coordinate monomial basis it would be
   `(3,722,974,109,001, 4,131,521,869,665,093,687,729)`. A literal dense
   product-section `K4` matrix would occupy at least
   `344,762,617,774,658,203,125,000` bytes, so it is stored and executed as
   four dense `225 x 2025` Kronecker factors.

2. **Exact terminal-to-`U_{1,0}` square-root extraction** in the product
   basis: dense `V_D(E^4)` coefficient vectors are extracted from the
   Fdouble RHS by exact division by `A0` and cumulative subtraction of known
   `U_i tensor U_j` terms. The Fdouble RHS is kept as a Kronecker sum of
   four dense `V_D(E)` factor matrices (`K_D` applied factorwise). Dense
   coefficient vectors are accumulated only at the levels `D=4,2,1`
   (`dim = 50,625, 1,296, 81`).

3. **Explicit dense 81-coordinate `K4` rows:** for actual plane pairs, a
   row of the dense `V4 tensor V4` output is materialized (`50,625`
   entries) and compared against the direct `V4(F(x+y)) tensor V4(F(x-y))`
   values; a shifted-sum negative control is also checked.

## Exact regressions

### `a=3`, `m=2/H=40` dense regression

The elliptic `a=3` `m=2/H=40` terminal-to-`U_{1,0}` recursion (with the
first-derivative dual-number channel) uses dense `K1`, `K2`, `K4`, and
`K8`; the terminal level is `D=16` (precision `<4`) and the maximum connected
degree is `D=8`.

Results:

- `terminal_table_keys = 21` (matches the prior `935cdb6` support count),
- `seen_coefficient_vectors = 208`,
- `square_terms = 2,304`,
- exact equality at every level and mask (`exact_every_level_mask = true`),
- dense `K4` frame identity exact and shifted-index negative detected,
- wall `13.771 s`.

### 81-coordinate product-frame recursion, `m=2/H=16`

The 81-coordinate plane-frame recursion is run with map
`u_i(x) = v_i x_1 + w_i x_2` mod `r`, diagonal weights `(1,1)`, and cutoff
`H=16`: terminal `D=8` direct minimum terms (9 total), then `K4 -> K2 -> K1`
to `U_{1,0}`. Every generated level is compared against direct enumeration
of the same truncated Fseries (`D=4`: 21 terms, `D=2`: 37 terms, `D=1`: 61
terms; 119 validation terms total).

| curve | `p`/`r` | box points `r^2` | plane box scanned? | terminal `D=8` terms | `U_{1,0}` mask-0 keys | `U_{1,0}` CP terms | D4/D2/D1 square terms | exact all masks | wall |
|---|---:|---:|---|---:|---:|---:|---|---|---:|
| canonical | 19/13 | 169 | no | 9 | 8 | 260 | 65 / 837 / 11,515 | true | 0.896 s |
| larger | 37/31 | 961 | no | 9 | 8 | 260 | 65 / 837 / 11,515 | true | 0.792 s |
| larger | 67/73 | 5,329 | no | 9 | 8 | 260 | 65 / 837 / 11,515 | true | 0.839 s |
| larger | 313/349 | 121,801 | no | 9 | 8 | 260 | 65 / 837 / 11,515 | true | 1.138 s |

`r2_traversed = false` and `plane_box_points_enumerated = 0`: the recursion
never scans `[0,r)^2`. The `U_{1,0}` table is generated from terminal minimum
terms and dense `K_D` factors. All 6 materialized dense `K4` rows per curve
(`50,625` entries each, `303,750` entries per curve) are exact and their
shifted-sum negative controls are detected.

## Negative controls

- Dense `K4` elliptic frame identity shifted by one sum index is detected on
  every curve.
- Materialized dense 81-coordinate `K4` row shifted by one factor index is
  detected on every curve.
- Omitting one direct `D=1` term makes the direct coefficient disagree with
  the recursive `U_{1,0}` coefficient on every curve
  (`negative_omitted_direct_term_detected = true`).
- `a=3` `m=2/H=40` dense regression checks exact equality at every level and
  mask with the shifted `K4` negative detected.

## Explicit limits and hidden exponents

- The 81-coordinate `K4` is stored as four dense `225 x 2025` Kronecker
  factors; the literal dense `K4` matrix has shape
  `(2,562,890,625, 16,815,125,390,625)` and is not stored contiguously.
- The 81-coordinate recursion verifies the value channel at `m=2/H=16`; the
  four tangent derivative channels are verified in the `a=3` `m=2/H=40`
  dense regression, not yet at 81 coordinates.
- `r^2` is not traversed, but the CP-expanded `D=1` square has `11,515`
  Kronecker terms, which is **larger** than `r^2 = 169` on canonical
  `p=19/r=13`. Thus this is a no-plane-scan table generator, not yet a
  raw-work reduction below `r^2` at the smallest curve.
- The generated table is the truncated Fseries `U_{1,0}` (`T <= 16`), not
  the full `[0,r)^2` box sum; obtaining the full box sum still requires the
  Section 4 interval/box expansion.
- No `Lp[1/2,O(1)]`, asymptotic, `100x`, or 256-bit claim is made.

## Receipt

- Script: `prototypes/s4_k4_square_root_recursion.py`
- Machine receipt: `reports/s4-k4-square-root-recursion.json`
- Command:
  ```
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
    /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python prototypes/s4_k4_square_root_recursion.py
  ```
- Exit `0`; wall `17.450 s`; peak RSS `834,688 KiB` on this run.
- Fresh-archive replay of commit `3360e4e`: exit `0`; wall `17.183 s`; peak
  RSS `835,176 KiB`; all assertions passed. The replay JSON SHA-256 is
  `cfe50488...` (timing fields differ from the committed `714d0812...` run).
- Tool versions: Python `3.14.10`, NumPy `2.5.5`, python-flint `0.9.0`.
- Input SHA-256s in JSON:
  - `artifacts/prime-field-formal-source/formal.tex` `ef3a31eb...`
  - `artifacts/prime-field-formal-source/check_formal.py` `39043baa...`
  - `prototypes/formal_fseries_full_box.py` `25fa0aae...`
- Output JSON SHA-256 on this run:
  `714d08128a17f1cd087c0f018185e2d4e260dc15ec132b6758407abd9d68be52`.
