# s58-p64-gmix-subplane-control

**Status: the actual p64 S133 weight and frame assemble through `G^mix`
and ordered `K₁^{⊗4}` on a nontrivial ordered `2×2` plane subgrid with
zero mismatches.**

The control uses

```text
left  = {(0,0), (1,0)}
right = {(0,0), (0,1)}
```

For each ordered pair `(x,y)`, it forms

```text
u = (x+y)/2,  v = (x-y)/2,
G^mix(u,v) = g(x)g(y).
```

The four mixed-child records are assembled into the full ordered
`B₂(G^mix)` matrix using the real p64 frames, including each of the
four separate first-variation matrices.  Ordered `K₁^{⊗4}` applications
produce

```text
T_left ⊗ T_right
T'_left ⊗ T_right + T_left ⊗ T'_right
```

with `T_left` and `T_right` computed independently from the two
one-leg sums.

| Measure | Result |
|---|---:|
| Mixed-child records | 4 |
| Weight mismatches | 0 |
| Terminal entries | 6,561 |
| Terminal mismatches | 0 |
| Variation entries | 26,244 |
| Variation mismatches | `0,0,0,0` |

This checks the mixed-child assembly and ordered contraction on real
p64 values.  It is a subgrid control, not the global `r²` S133 feeder.

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s58_p64_gmix_subplane_control.py \
  --json-out reports/s58-p64-gmix-subplane-control.json
```
