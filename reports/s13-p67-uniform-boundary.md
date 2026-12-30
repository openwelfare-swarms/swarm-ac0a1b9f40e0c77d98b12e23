# s13 p67 complete period and N=128 boundary split

**Worker:** `gln-scout`  
**Task:** `s13-p67-uniform-boundary`  
**Instance:** `reports/s12-p67-instance.json`

## Result

### Complete-period p67 projection: **45,370 charged gates**

Using the 24-element signed/scalar stabilizer and the supplied p67 row-stage
ledger:

- 222 nonzero plane orbits;
- uniform projection matrix: **31 distinct rows**, rank **19**,
  **118 row terms**, **70 source coordinates**;
- pair-product source plan: `25` A-pairs + `25` B-pairs + `70` products =
  **120 M per representative**;
- projection cost:
  - `M = 222*120 + 118 = 26,758`
  - `A = 221*70 + (118-31) + 5 = 15,562`
  - **core = 42,320 gates**;
- add the measured p67 `through_check` stage `2,158` and feeder `892`
  (the same row-generation/check infrastructure used by the one-leg
  circuit): **45,370 gates**.

This is **below 46,571** by 1,201 gates and **5.588x below 253,538**.
The seven unit orderings all match direct complete-period summation on all
405 coordinates (`0` mismatches).

### N=128 boundary correction

Write the `N=128` receiver weight as

```text
n(t) = 2 - 1[t in C],   C = {55,...,72}, |C|=18
S_128 = 4*S_uniform + C_boundary.
```

The exact boundary matrices retain nearly full rank:

- **219** exact oriented matrices;
- average rank **367.735** (min 193, max 405);
- average distinct rows **385.356**;
- **288,152** unique-row terms and **87,966** nonzero destination rows.

Charged p37-style boundary extension:

| Stage | M | A | Gates |
|---|---:|---:|---:|
| Full 405 `T(rep)` for 222 reps | 101,898 | 0 | 101,898 |
| Duplicate-matrix pair sums | 0 | 1,215 | 1,215 |
| Apply boundary matrices | 288,152 | 291,725 | 579,877 |
| **Boundary total** | **390,050** | **292,940** | **682,990** |

The boundary correction alone is **2.694x above 253,538**; sharing the
uniform source sum with this T table gives **698,670** gates for the full
uniform-plus-boundary circuit before row generation. Thus the complete
period meets both headline targets, but the N=128 boundary correction does
not: the exact obstruction is the loss of the rank/row collapse on the
boundary matrices.

## Seven-seed proof

For each unit in `(1,6,19,25,48,54,67)` the script checks:

```text
uniform direct vs orbit:                 0 / 405 mismatches
4*uniform + exact boundary vs direct:   0 / 405 mismatches
```

The boundary is evaluated with its exact 219 matrices, not inferred from
the direct answer. Output is in `reports/s13-p67-uniform-boundary.json`.

## Remaining scaling in r

The complete-period circuit still visits the `(r^2-1)/24` nonzero orbit
representatives: at `r=73` that is 222 reps, each with `120 M + 70 A` in
the uniform source plan, plus one `118 M + 87 A` projection. Thus it is
still **quadratic in r** asymptotically, although at `r=73` the constant
and the 70-source projection make it 45,370 gates. The nonuniform boundary
also has `O(r^2)` orbit work and has a nearly full-rank correction matrix;
no sub-quadratic scaling is claimed.

## Command

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python3 scripts/s13_p67_uniform_boundary.py
```

Observed: `ALL_CHECKS_PASSED`.
