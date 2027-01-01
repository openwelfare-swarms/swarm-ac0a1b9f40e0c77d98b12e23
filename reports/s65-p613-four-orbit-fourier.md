# s65-p613-four-orbit-fourier

**Status: executable small-prime control with the same four-orbit
Frobenius frequency type as p64 and the same signed K tensor.**

At `(p,r)=(613,661)`:

```text
ord_r(p) = 165 = (r - 1) / 4
(r - 1) / ord_r(p) = 4 Frobenius frequency orbits
each cyclotomic factor has degree 165.
```

The four sample frequency pairs—including zero, wrap-around and large
frequencies—test all 36 coordinate combinations of the Fourier-domain
K equation. It passes **36/36** with zero mismatches.

This closes the orbit-type gap between the earlier controls:

| p | r | Frobenius orbit count |
|---:|---:|---:|
| 67 | 73 | 2 |
| 613 | 661 | **4** |
| 313 | 349 | 12 |

The p613 control uses the exact signed K tensor of the p64 target, so
the four-orbit frequency equation needed at p64 is now validated in a
tractable field of the same orbit structure.

The complete-period contraction was then executed end to end. For the
nondegenerate normalized form pair `(c,d)=(11,62)`:

```text
simultaneous Frobenius orbits of (frequency2,frequency3): 2649
direct S2222:                                             306
Fourier-orbit S2222:                                      306
```

The Fourier sum uses

```text
S_i0i1i2i3 = 1/r^2 sum_(a,b)
  Fhat_i0(-c*a-d*b) Fhat_i1(-d*a+c*b) Fhat_i2(a) Fhat_i3(b),
```
grouped under `(a,b) -> (p*a,p*b)` and evaluated by the field trace.
This is the first executed full-period frequency contraction with the
same four-orbit Frobenius type as p64.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_p613_four_orbit_fourier.py
```
