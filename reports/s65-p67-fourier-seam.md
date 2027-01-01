# s65-p67-fourier-seam

**Status: executable frequency-field seam for the actual p67 frame.**

Over \(\mathbb F_{67}\), the cyclotomic polynomial \(\Phi_{73}\) factors
into two irreducibles of degree 36. Evaluating the three frame
coordinates at all 72 nonzero frequencies in one degree-36 factor gives:

| Quantity | Result |
|---|---:|
| Cyclotomic factor degrees | 36, 36 |
| Nonzero Fourier vectors | 72 / 72 |
| Frequency ratios in \(\mathbb F_{67}\) | 0 / 72 |

Thus no frequency vector is a base-field scalar multiple of a fixed
coordinate vector. The actual frequency field is genuinely degree 36,
and it—not only the degree-3 Gaussian-period subfield—is needed for the
K/forms coefficient row.

The Fourier-domain K-law equation was also executed:

```text
Fhat_i(k) Fhat_j(l)
  = sum_{m,n} K_ij,mn Qhat_m(k+l) Qhat_n(k-l),

Qhat_ab(u) = (1/r) sum_t Fhat_a(t) Fhat_b(u-t).
```

At p67 it matches on all **45/45** sampled frequency/coordinate pairs,
including zero, wrap-around and large frequencies. This is the concrete
frequency-row interface that must now be lifted from p67 to p64.

This is the first seam on the post-period-exclusion route. Extending it
to the K-law functional equation and then to the p64 frequency orbit is
the next construction step.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_p67_fourier_seam.py
```
