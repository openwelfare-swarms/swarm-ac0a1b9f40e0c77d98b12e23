# s57-selector-triangle

**Status: on p67, only the constant complete-period selector has the
ten-dimensional decoder-compatible image. Both the literal box
`n(s)n(h)` and the signed S133 selector have rank 73 and full support.**

| Selector | Exact rank | Support union | `D` zero counts |
|---|---:|---:|---|
| Complete-period uniform | 10 | 70 | `{65}` |
| Literal box `n(s)n(h)` | 73 | 405 | `{0,2}` |
| Signed S133 / `c_R` | 73 | 405 | `{0,1}` |

For p67, `64^11 = 1,010,780,497,189,564,472 * 73 + 8`, so the literal
selector has `n(t)=q+1` on eight residues and `n(t)=q` elsewhere.
Even this separable box weight does not reproduce the 65-zero decoder
pattern.

Thus an assumption that every “ordinary box” selector can feed
`recover_from_DdD` is false.  The scalar decoder must either be applied
to the complete-period target or replaced by a zero-free S133 decoder.

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s57_selector_triangle.py \
  --json-out reports/s57-selector-triangle.json
```
