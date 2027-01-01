# s65-wht-functional-fusion

**Status: exact control passed. A final linear functional absorbs the
inverse Walsh sweep whenever its own Walsh transform is precomputed or
shared.**

For XOR convolution `G = A *_xor B` and final functional `w`,

```text
<w,G> = 2^-m <What, What(A) . What(B)>.
```

The executable 6-bit p64-field control matches separate
`forward(A), forward(B), inverse, dot(w)` against the fused expression
with 0 mismatches.

Gate counts at 6 bits:

```text
forward + inverse + separate dot : 1,343
fused with precomputed What      :   959
saved                            :   384 = 6 * 2^6
```

At 22 bits, the saving is exactly one full sweep:

```text
22 * 2^22 = 92,274,688 gates.
```

This is precisely the amount needed to turn the archived 13-sweep
`1,199,570,944` route into twelve sweeps `1,107,296,256`, leaving
`31,379,060` gates after the dense readout.

The condition is material: charging a fresh `What` sweep for every final
functional cancels the saving.  The next calculation must show that the
405-coordinate final functional's Walsh transforms are shared or derived
below that margin.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_wht_functional_fusion.py
```
