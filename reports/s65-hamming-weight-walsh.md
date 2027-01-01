# s65-hamming-weight-walsh

**Status: exact closed form and control for the 22-equal-weight parity
selector. Its Walsh transform depends only on Hamming weight, so setup
is 23 polynomials with 529 coefficients, not an array of `2^22` values.**

With `m=22` and equal T weight one,

```text
w(delta) = T^(-2|delta|).
```

At a Walsh frequency `xi` of Hamming weight `h`,

```text
What_h = (1 + T^-2)^(m-h) (1 - T^-2)^h.
```

The 6-bit control compares this closed formula against direct polynomial
WHT over all 64 masks and all seven coefficient degrees: zero mismatches.

The 22-bit table has 23 rows and 23 coefficients per row, 529 entries in
total, of which 500 are nonzero modulo the p64 prime.  Table SHA-256:
`4fdbeba27d2382703c6005f5148cb87f326bbd5d879eadd2448a790b062e1e51`.

Charging a conservative `23^2=529` setup gates replaces the previous
`2^22-1=4,194,303` tensor-product setup:

```text
archived 13 sweeps                 = 1,199,570,944
saving (one sweep minus setup)     =    92,274,159
route total                        = 1,107,296,785
margin before readout              =    31,398,376
margin after 19,845-gate readout   =    31,378,531
```

This is exactly the 12-full-sweeps margin plus the 529-coefficient setup.
The remaining ordered K-law feature and record accumulation must still
fit within 31.38m gates.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_hamming_weight_walsh.py
```
