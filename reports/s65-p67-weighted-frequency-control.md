# s65-p67-weighted-frequency-control

**Status: executed one-axis selector-correction control in the actual p67
frequency field.**

Use the nondegenerate p67 form pair `(c,d)=(7,60)`, the weight
`w(s)=[0<=s<10]` and `w(h)=1`, and target coordinate 80:

```text
direct weighted S2222   = 63
Fourier weighted S2222  = 63
matched frequency-triple orbits = 10,807
```

The Fourier evaluation sums

```text
1/r^3 sum_(k0,k2,k3)
  Fhat2(k0) Fhat2(-d*k2+c*k3) Fhat2(k2) Fhat2(k3)
  What(-k0-c*k2-d*k3),
```

grouping triples under simultaneous `p` multiplication and evaluating
each orbit by field trace. The explicit negative sign in the weight
argument is required by the chosen forward DFT convention.

This validates a real one-axis interval correction—not just a
complete-period sum—in the post-period frequency route. The two-axis
corner is the analogous four-frequency sum.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_p67_weighted_frequency_control.py
```
