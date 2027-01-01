# s15 p67 boundary four-term circuit

**Worker:** `gln-scout`  
**Task:** `s15-p67-boundary-four-term`  
**Instance:** `reports/s12-p67-instance.json`

## Result

For `C={55,...,72}` the exact `N=128` weight is

```text
n(s)n(t) = 4 - 2 I_C(s) - 2 I_C(t) + I_C(s)I_C(t).
```

All four terms were evaluated separately and the sum matches direct
`N=128` evaluation on all seven unit orderings and all 405 outputs with
**0 mismatches**.

The two stripe terms are related exactly by the stabilizer reflection
`R(s,t)=(t,-s)`:

```text
stripe_t = U_{R^{-1}} stripe_s,
U_{R^{-1}} has 198 coordinates multiplied by -1 and 207 copies,
with 0 non-unit scalar multiplications.
```

Thus stripe_s is computed once and stripe_t costs only the 198 sign flips.

### Charged direct four-term circuit

The optimized fixed-`s` inner loop shares the `t` work between stripe_s and
rectangle:

| Stage | M | A | Gates |
|---|---:|---:|---:|
| `18` boundary `s` x `73` `t` x `135` inner M | 177,390 | 0 | 177,390 |
| Full-inner accumulation | 0 | 139,968 | 139,968 |
| Rect-inner accumulation | 0 | 33,048 | 33,048 |
| Outer `5*81` products for full + rectangle | 14,580 | 14,580 | 29,160 |
| `-2` coefficient preparation | 0 | 108 | 108 |
| **Boundary direct core** | **191,970** | **187,704** | **379,674** |
| Uniform term core (`s13`, 70 sources) | 26,758 | 15,562 | 42,320 |
| Reflection stripe_t (`198` sign flips) | 0 | 198 | 198 |
| **Projection core total** | **218,728** | **203,464** | **422,192** |
| Shared p67 `through_check` + feeder (`2,158+892`) | — | — | 3,050 |
| **Total charged circuit** | — | — | **425,242** |

The direct four-term circuit is therefore **1.677x above 253,538** and
**9.13x above 46,571**. It is verified exact, but does not beat either
target.

The p37-style full-405 matrix extension is also recorded: **849,216 gates**
(`447,959 M + 401,257 A`; 3.349x above 253,538).

## Exact rank/coverage obstruction

Using the separate-term projections:

- **stripe_s**: 219 exact matrices, average rank **375.648** (min 218,
  max 405), 85,537 unique rows, 278,196 unique-row terms;
- **stripe_t**: same rank/row statistics; avoided by the reflection cost;
- **rectangle**: 96 active matrices (the 41-representative zero matrix is
  free), average rank **369.021** (min 280, max 405), 37,076 unique rows,
  67,747 unique-row terms.

The uniform p67 term collapses to rank 19 and 31 rows, but neither stripe
nor the rectangle does. Splitting the boundary therefore leaves nearly
full-rank matrix coverage; the best exact four-term circuit remains
`425,242`, while the only sub-`46,571` object is the complete-period
uniform term (`45,370`).

## Scaling in r

The fixed-`s` stripe/rectangle circuit costs `O(|C| r)` point evaluations
with a 135-M inner block (at `R=18, r=73`), while the uniform term still
visits `(r^2-1)/24` orbit representatives and the matrix projection has
`O(r^2)` representatives. No sub-quadratic exponent is claimed.

## Command

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python3 scripts/s15_p67_boundary_four_term.py
```

Observed: `ALL_CHECKS_PASSED`. Full data is in
`reports/s15-p67-boundary-four-term.json`.
