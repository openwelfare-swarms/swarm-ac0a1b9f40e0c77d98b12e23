# s61-uniform-mu-nonlinearity

**Status: multiplying targets by the curve endomorphism `μ=1−λ` does
not induce a linear operator on the ten-dimensional uniform output
span, even on p67.**

On p67/r73, `λ=64` is the curve automorphism and `μ=10` has order 8.
The uniform ten-scalar family has rank 10.  For every one of its ten
output columns, adjoining the corresponding `μ`-permuted column raises
the rank from **10 to 11**:

```text
joined ranks = [11,11,11,11,11,11,11,11,11,11]
```

Thus no `10×10` matrix `U` satisfies

```text
Y(μt) = U Y(t)
```

on the complete p67 family.

This rules out promoting the rank-10 compression to a multiplicative
recurrence or character action merely from its rank.  The uniform
family's low rank does not by itself provide a local endomorphism
evaluation shortcut.

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s61_uniform_mu_nonlinearity.py \
  --json-out reports/s61-uniform-mu-nonlinearity.json
```
