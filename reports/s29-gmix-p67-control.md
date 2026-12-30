# s29-gmix-p67-control

**Status: the tagged mixed-child `G^mix` construction is Verified on a
p67 control, including the `pi` push, ordered `K^{tensor 4}`, and
single-leg recovery for value plus all four separate first variations.**

## 1. Executed construction

The p67 control uses:

```text
p = 67, r = 73
m = 2 grouping bits
weights = [1, 1]
T cutoff = 4
```

The actual p67 frame, tangent, and four linear forms are used.  For each
grouping mask `delta`, the scalar formal series `a_delta(address;T,Y)` is
constructed directly.  The mixed-child tensor is then assembled with the
tagged child substitutions:

```text
G^mix_{2d,delta}(u,v)
  = sum_gamma T^(2(mu(delta^gamma)+mu(gamma)-mu(delta)))
      a_{delta^gamma}(u;T^2,Y^2) a_gamma(v;T^2,1).
```

No frame factor is inserted in `G^mix`.

## 2. Checks

The executable verifies three layers:

1. `pi_* G^mix = a_delta a_delta^T` coefficient-by-coefficient.
2. Ordered `K_d^{tensor 4}` maps the value and variation terminals to
   the corresponding two-leg products.
3. The square-root recurrence

   ```text
   R_e = C_e - sum_{0<f<e} A_f tensor A_{e-f}
   A_e = R_e e_j / a - A_0 (R_e)_{jj}/(2a^2)
   ```

   recovers the single leg and its four separate variations.

| Check | Result |
|---|---:|
| `pi_* G^mix` identity | 0 mismatches |
| Ordered `K^4` matrix parity | 0 mismatches |
| Series keys recovered | 3 |
| Value/four-variation components checked | 1,215 |
| Recovered component mismatches | 0 |
| Unit pivot | coordinate 80 |

## 3. Scope

This is a real p67 execution of the corrected mixed-child formula, not the
earlier bare field-valued matrix interpretation.  It establishes the
implementation of the `G^mix` one-step algebra and the value-plus-four-
variation single-leg extraction.

The next step is to instantiate the same builder with the S133 `c_R`
history weights, 22-digit addresses, and the chosen K_D depth, then charge
the complete path against `1,138,695,161`.

## 4. Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s29_gmix_p67_control.py \
  --json-out reports/s29-gmix-p67-control.json
```

Artifacts:

- `scripts/s29_gmix_p67_control.py`
- `reports/s29-gmix-p67-control.json`
