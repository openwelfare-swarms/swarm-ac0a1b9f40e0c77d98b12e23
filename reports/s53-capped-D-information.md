# s53-capped-D-information

**Status: the capped S133 full `D` vector is information-complete on the
p67 control, but the legacy zero-label decoder recovers none of its
nonzero targets.**

| Quantity | Value |
|---|---:|
| Targets checked | 73 |
| Distinct full `D` vectors | 73 |
| Distinct vectors from the first `D` component alone | 73 |
| Distinct base-field `D_0` values | 27 |
| Capped `D`-zero counts | `{0,1}` |
| `recover_from_DdD` nonzero recoveries | `0 / 72` |

The capped weight therefore no longer suffers information loss at the
`D` stage.  The failure is specifically the current decoder's zero-label
assumption: it needs 65 zero labels, while the capped selector has at most
one.  Any 64-bit completion of the S133 path needs a zero-free decoder or
an explicit conversion to the uniform target.

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s53_capped_D_information.py \
  --json-out reports/s53-capped-D-information.json
```
