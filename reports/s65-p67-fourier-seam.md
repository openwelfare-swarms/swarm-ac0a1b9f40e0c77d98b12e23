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

This is the first seam on the post-period-exclusion route. Extending it
to the K-law functional equation and then to the p64 frequency orbit is
the next construction step.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_p67_fourier_seam.py
```
