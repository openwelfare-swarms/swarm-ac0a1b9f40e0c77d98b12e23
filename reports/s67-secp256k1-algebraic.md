# s67-puzzle70-secp256k1-algebraic

**Status:** partial public-input algebraic diagnosis, **Supported, not verified**
for the full scalar-recovery route. The exact secp256k1 public lift, K6/dual
K-law controls, interval endpoint arithmetic, six-member diagonal orbit
identity, and public-plane 405 value/four-variation tensor are **Verified**
components. A sub-`r^2` global `H0` aggregation is still open.

## Public instance

`p` and `r` are the real secp256k1 256-bit values; `G` and `Q` are public.
The scalar interval is `[2^69,2^70)`. The known scalar is not passed to the
solver or included in the public input object.

## Exact positive components

- Public O(log r) K-law frame/derivative lift: `K6` has 48 nonzeros, 16 in
  each slice; K-law and dual-number controls pass.
- Public-plane point `(1,0)` evaluates all 405 value + four first-variation
  outputs. JSON-list SHA-256:
  `8cba5d53a3ec437931d0af9cff7ac2392564fcf07e91d899333c692eba8c7122`.
- Public diagonal symmetry group `H` has order 6 (`lambda`, `-1`, `lambda^2`);
  the full linear-form symmetry group `G` has order 24. Burnside orbit count
  is `(r^2+23)/24`; 6-member orbit contraction matches direct evaluation
  with 0 mismatches, SHA-256
  `8cbf2f03f54dcb4b34b2438ee19597d3b9dcae86385bb7eea515e59a0a81edb7`.
- Exact interval selector:
  `[2^69,2^70)=[8*64^11,16*64^11)`, a single base-64 digit range. The
  post-`H0` character-tree charge is 1,553,167 field operations
  (`2^20.567`), below the plain-affine collision baseline.
- Endpoint multiples of `G` are on curve and the interval arithmetic is
  exact.

## Exact boundary

The explicit global interval sum over `I x I`, `I=2^69`, has `I^2=2^138`
ordered pairs. The matched plain-affine Puzzle #70 baseline is
20,958,540,544 updates (`2^34.287`), so the explicit full sum is
`2^103.713` above the update budget unless a sublinear `H0` provider is
constructed. The current public 405 tensor is a single public-plane point,
not scalar recovery; no claim of beating the collision baseline is made.

## Reproduce

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s67_secp256k1_algebraic.py \
  --json-out reports/s67-secp256k1-algebraic.json
```
