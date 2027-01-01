# S2 non-core attack (after accepted integrated stack / rowgen K)

- **Task:** `s2-noncore-attack`, holder `kappa-quill`
- **Canonical instance:** `p=19`, `E: y^2=x^3+2`, `P=(4,3)` order `r=13`, `Q=(8,1)=[7]P`
- **Scope:** non-K, non-D_L stages: E[3] construction, point-table/plane construction, frames, setup, and remaining post-K/D_L terms.
- **Probe:** `prototypes/noncore_attack.py`; receipt `reports/s2-noncore-attack.json`

## Result

| Stage | Baseline (93d31dd route) | Attack | Exactness | Speedup |
|---|---:|---:|---|---:|
| E[3] point construction | `find_E3_points` brute `F_p2^2` scan: `1.45e-3 s` min, `2.71e-3 s` mean | algebraic `psi_3` roots + F_p2 y-axis: `1.34e-5 s` min, `1.52e-5 s` mean | exact same 8 points, x-roots `{0,5,16,17}` | **108.4x min / 178.7x mean wall** |
| Point-table / plane construction | repeated `ec_mul` + `point_of_linear`: **112 `ec_add`**; `4.53e-5 s` min / `4.80e-5 s` mean | sequential P-additions stopping at `Q=[t]P`, then direct quaternion index formula: **7 `ec_add`**; `4.90e-6 s` min / `5.39e-6 s` mean | identical `vmod=[7,3,4,11]`, `wmod=[10,7,11,9]` and table equivalence | **16.0x `ec_add` counts**, 9.24x min / 8.91x mean wall |

Both attacks are exact-equal on the canonical instance and meet the `>=10x` stage target:
- E[3] meets >=10x on wall time against the 93d31dd baseline.
- Point-table meets 16.0x on the homogeneous `ec_add` primitive count (112 -> 7); wall is ~9x because the stage is only tens of microseconds and Python loop overhead dominates.

## Full-route ranking after accepted optimizations

From the accepted integrated stack `77352a2` + K rowgen `5839356e`:
- K solve/rowgen is the largest remaining wall term (~0.25 s in `solve_K_flint` before rowgen; `5839356e` gives `16.44x` on K).
- D_L/sign-orbit term is the next dominant F2-wrapper term (`102,249` mul / `44,885` add in the accepted stack).
- Non-core stages after those are tiny: E[3] <0.1 ms, point table <0.05 ms, frames <0.1 ms, setup <0.1 ms; the largest remaining non-K/non-D_L subterms are `rank(T_o)` detection loop and assertion bookkeeping, not the four named construction stages.
- Therefore even a perfect compression of the named small non-core stages cannot materially move the full-route ratio; the >=10x result is a stage win, not a whole-route 100x claim.

## Stackability

- Algebraic E[3] is already present in the accepted integrated stack (`77352a2` via `aa151f9/638172c`), so it stacks with the accepted stack and yields no further incremental speedup there; it is a >=108x exact speedup relative to the canonical `93d31dd` baseline.
- Sequential point-table construction is orthogonal to K and D_L: it only replaces the P-multiple table and `point_of_linear`; we verified exact equality of all `D`/`dD` and all 17 observable keys after substituting it into `integrated_stack.solve_integrated` (`5b27fdb` probe), so it is stackable.
- The point-table stage remains below >=10x on wall (9.24x min, 8.91x mean) and therefore is reported with both the 16x primitive-count win and the wall obstruction; no unsupported wall claim is made.

## Unmeasured / limits

- No 100x or 256-bit/asymptotic claim.
- Wall measurements are single-process Python timings with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1`; machine-bit cost and Python/NumPy/FLINT dispatch remain unmeasured.
- Table byte allocation is not separately instrumented (only process RSS, 32,644 KiB for the probe).
- Algebraic E[3] uses O(p) x-scan plus O(p) per root y-axis scan (O(p) at fixed degree), while baseline is O(p^2) F2 square map; this is finite-instance exact verification only.
