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

The earlier targetless lattice construction was corrected by including
an explicit denominator column `d`:

```text
sum(c_j f_j) - d*x - p_i*k_i = 0.
```

For `f=(1,L-1,N_other,rho)`, the corrected affine-character lattice test
has training primes `67,139,163,541,571,613,661,757,787,877` and no LLL
basis vector matches the held-out primes `3853,3739,2797`. This restores
the affine-character exclusion on a valid construction.

The same corrected construction was applied to polynomials of degrees
7, 8 and 9 in `N_other`, and rational functions of degrees `(4,4)`,
`(5,4)` and `(5,5)`. None survives the held-out controls. Those
period-only exclusions are therefore restored on valid evidence.

Finally, total-degree one and two polynomials in
`(L-1,N_other,rho)` were fitted on the ten training primes. Neither
matches the three held-out outputs. Thus the failure does not come
from using only one period norm; low-degree multivariate public-parameter
laws in these three quantities are also excluded.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_period_heldout_controls.py
```
