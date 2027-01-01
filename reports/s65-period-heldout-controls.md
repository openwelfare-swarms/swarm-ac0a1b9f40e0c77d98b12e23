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

The held-out rows also reject the affine-character ansatz

```text
x = (a + b(L-1) + cN + d*rho) /
    (1 + e(L-1) + fN + g*rho),
```

on the ten-prime training block. Thus the missing coefficient row is not
a low-complexity rational function of the two branch norms and the
quadratic Frobenius character alone; the actual K/forms frequency action
must be retained.

Higher period-only fits were tested against the same three held-out rows:
polynomials of degrees 7, 8 and 9 in `N_other`, and rational functions of
degrees `(4,4)`, `(5,4)` and `(5,5)`, all reconstructed from the ten-prime
training block. None reproduces all three held-out outputs. Thus this is
not a missing low-degree polynomial/rational interpolation in a single
period norm.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_period_heldout_controls.py
```
