# s65-p13-corner-frequency-control

**Status: executed two-axis selector-corner control in the actual p13
frequency field.**

At `(p,r)=(13,19)`, with nondegenerate forms `(c,d)=(1,6)` and
`0 <= s,h < 5`:

```text
direct weighted fourfold S2222    = 12
Fourier weighted fourfold S2222   = 12
matched frequency-quadruple orbits = 7,241
```

The Fourier sum is

```text
1/r^4 sum_(k0,k1,k2,k3)
  Fhat2(k0) Fhat2(k1) Fhat2(k2) Fhat2(k3)
  What(-k0-c*k2-d*k3)
  What(-k1-d*k2+c*k3),
```

grouped under simultaneous multiplication by `p` and evaluated by
trace. It matches direct enumeration.

The post-period route now has executed controls for all three
selector-frequency primitives:

| Primitive | Control |
|---|---|
| complete period | p613 four-orbit contraction |
| one-axis strip | [0,10) at p67 |
| two-axis corner | [0,5)^2 at p13 |

The remaining task is lifting these validated weighted contractions to
the p64 degree and charging their setup, frequency addressing and output
readout.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_p13_corner_frequency_control.py
```
