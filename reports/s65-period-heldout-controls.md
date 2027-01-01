# s65-period-heldout-controls

**Status: three additional non-split period controls executed and retained
as an out-of-sample validation set.**

| p | r | L | M | S0000 | S0111 | S2222 |
|---:|---:|---:|---:|---:|---:|---:|
| 3853 | 3739 | -113 | 9 | 1980 | 3746 | 1926 |
| 3739 | 3853 | 115 | 9 | 2233 | 3012 | 1869 |
| 2797 | 2887 | 91 | 11 | 2292 | 1010 | 1398 |

Each row was obtained by rebuilding the frame from the exact signed p64 K
tensor, checking `S0111=-2*S0000 mod p`, and finding a nondegenerate
orthogonal form witness. The script also records both cubic-period
Fourier branches `(omega, B, N=B^3, x/(omega-omega^2))`; they were not
used to select the witness.

These controls were held out from the earlier low-degree and monomial
fitting checks. Any proposed map from cubic-period data to `S0000` must
reproduce them before it can be used at p64.

The earlier lattice-kernel claims for affine-character and higher
polynomial/rational fits are **retracted**: that construction omitted
the target term and checked a targetless nullspace rather than
`polynomial = x`. The held-out rows remain valid, and the brute-force
monomial and fixed-coordinate exclusions recorded elsewhere are
unaffected. A corrected affine/lattice fit is still open.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_period_heldout_controls.py
```
