# s65-full-period-support

**Status: the p64 complete-period 405-vector has at most 70 nonzero
coordinates in 19 independent stabilizer orbits: 6 value entries in 3
orbits and 64 derivative entries in 16 orbits. The executed p67 control
has the same support and orbit counts, with all 70 actual coordinates
nonzero.**

The 24 signed/scalar stabilizer acts on all five channels:

- value frame scaling is `diag(sign, sign*rho^e, 1)`;
- derivative scaling is `diag(rho^-e, 1, -rho^-e)` for `sign=-1`;
- a form permutation also permutes the derivative slot.

Results:

| Quantity | p64 bound | p67 actual |
|---|---:|---:|
| Value nonzero entries | 6 | 6 |
| Value independent orbits | 3 | 3 |
| Derivative entries, four channels combined | 64 | 64 |
| Derivative independent orbits | 16 | 16 |
| Total nonzero entries | 70 | 70 |
| Total independent scalars | **19** | **19** |

The p67 direct full-plane server output has channel supports
`[6,16,16,16,16]`, exactly matching the stabilizer prediction.

Therefore the complete-period 405-vector is determined by only **19
scalar values** (`3 value + 16 derivative`), a `405/19 = 21.32x`
representation reduction and `70/19 = 3.68x` among its nonzero
coordinates.  This is the complete-period component only; the short
strip/corner corrections still need their own graphs.

Reproduction:

```sh
PYTHONPATH=scripts:artifacts/prime-field-formal-source \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_full_period_support.py
```
