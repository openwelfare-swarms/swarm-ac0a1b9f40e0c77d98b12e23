# s65-p313-fourier-seam

**Status: second-scale Fourier-field and K-equation control.**

At `(p,r)=(313,349)`:

- \(\Phi_{349}\) factors into **12** irreducibles of degree **29**;
- the p313 frame K tensor is uniquely recovered from 55 value-law pairs
  (linear-system rank 324, exactly 48 nonzero entries);
- the Fourier-domain equation
  \(\widehat F_i(k)\widehat F_j(l)=
   K(\widehat Q(k+l),\widehat Q(k-l))\)
  matches on **9/9** output-coordinate checks at the wrap-around sample
  `(k,l)=(348,1)`.

Compared with p67 (`2` factors of degree `36`), this confirms that the
frequency field splits into

```text
(r - 1) / ord_r(p)
```

factors and that the K frequency equation is field-size independent.
For p64, `ord_r(p)=(r-1)/4`, so the target frequency algebra has
exactly four Frobenius orbits.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_p313_fourier_seam.py
```
