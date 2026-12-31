# s51-uniform-ten-scalar-interface

**Status: every uniform 405 readout is determined by ten scalar values.
The 70-coordinate support has a fixed field-multiple pattern, and the
compressed readout still recovers all 72 nonzero p67 scalars.**

## Exact interface

The ten representatives are

```text
0, 80, 86, 88, 100, 134, 136, 152, 158, 160.
```

Every other nonzero coordinate is either that representative, its negative,
or (for the four coordinates `13,31,37,39`) a fixed field multiple of
coordinate `0`.  The first group's multiplier is `-2` on the three
`p = 3 mod 4` controls and `-10` on p313.  All other multipliers are `±1`.
Thus the 405-vector expands exactly from ten words with no fitted table.

`scripts/s51_uniform_ten_scalar_interface.py` verifies:

| Control | Coordinates checked | Mismatches |
|---|---:|---:|
| p67, all 73 targets | 29,565 | 0 |
| p313, 20 targets | 8,100 | 0 |
| p379, 8 targets | 3,240 | 0 |

After expanding the ten values back to 405 coordinates, the archived p67
decoder recovers all **72/72** nonzero targets and verifies `[t_hat]P = Q`.

For the p64 instance (`p = 3 mod 4`) the fixed group-0 multiplier is
`p-2`.  Therefore the remaining 64-bit feeder interface is ten field
values, not 70 or 405.

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s51_uniform_ten_scalar_interface.py \
  --json-out reports/s51-uniform-ten-scalar-interface.json
```
