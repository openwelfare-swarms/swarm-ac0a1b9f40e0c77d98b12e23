# Generalized alignment for the actual 64-bit four-form frame

**Task context:** retargeting the p67 complete-period transform to the
actual 64-bit normalized forms  
**Status:** generalized alignment **Verified**; the S133 nonuniform
selector/cut-45 reduction is the remaining step.

The p67 construction used the special choice
`(lambda,mu)=(omega,omega^2)`.  That choice fails on the actual 64-bit
forms.  The general condition is

\[
1+\lambda\mu+(\lambda-\mu)d=0.
\]

For any normalized pair
\[
L_2=(c,d),\qquad L_3=(d,-c),\qquad c^2+d^2=-1
\pmod r,
\]
the choice

\[
\lambda=1,\qquad \mu=-\frac{1+d}{1-d}\pmod r
\]

is valid whenever `d != 1` and the resulting determinant is nonzero.
With

\[
u=\frac{L_0+\lambda L_3}{2},\quad
v=\frac{L_0-\lambda L_3}{2},\quad
w=\frac{L_1+\mu L_2}{2},\quad
z=\frac{L_1-\mu L_2}{2},
\]

the exact identities are

\[
u=A z,\qquad z=Bv+Cw,\qquad
A=-\frac{\lambda c}{1-\mu d},\qquad
\det(v,w)=\frac{1+\mu}{2}.
\]

This gives the two-K-law-contraction form

\[
C_{bc}(z)=\sum_{Bv+Cw=z}f_b(v)f_c(w),\qquad
M_{abcd}=\sum_z f_a(Az)f_d(z)C_{bc}(z).
\]

For the actual 64-bit frame:

```text
p = 9223372037854778803
r = 9223372043186831161
c = 3554029309073493841
d = 8637297809212148540
mu = 628227859903282382
A = 728655056015485400
B = 8866324728676138411
C = 4877814389355427171
det(v,w) = 4925799951545056772
```

All are nonzero, and `u=A z` and `z=B v+C w` were checked directly.  The
normalized forms also retain a 24-element signed/scalar stabilizer.
The recovered p67 case is

```text
lambda=8, mu=64, d=60, mod 73
1 + 8*64 + (8-64)*60 = 0 mod 73.
```

Thus the algebraic obstruction to the 56-convolution form is removed.
The remaining S133 work is not the rotation: it is the nonuniform
selector/box weight and its cut-45 quotient.  The complete-period
rotation alone does not supply the selector weights; those must be
folded into `C_{bc}` or a weighted moment before claiming a cut-45
reduction.

## Reproduction

```sh
python3 -B scripts/s15_64bit_alignment.py
```

Machine-readable receipt:
[`reports/s15-64bit-alignment.json`](s15-64bit-alignment.json).
