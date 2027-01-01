# s65-moment-compression-control

**Status: p67 exact support/rank control. Equal-character scalar symmetry
cuts the 1,296-entry degree-two moment tensor to at most 217 candidate
coordinates (193 nonzero in the p67 control); each pair unfolding has
rank 25.**

The full-period moment tensor is

```text
M[a,b,c,d] = sum_(s,h) product_i V2(F3(L_i(s,h)))[component_i].
```

Each quadratic component has a `Z/2 x Z/3` character grade.  Only
quadruples with total grade `(0,0)` can survive the scalar symmetry.
There are **217** such quadruples among 1,296.  In the executed p67
full-plane control exactly **193** are nonzero.

All three pairings into `6^2 x 6^2 = 36 x 36` unfoldings have rank
**25**, further below their full matrix rank limit.

Thus the full-period quadratic moment can be compressed structurally by
at least `1296/217 = 5.97x` from symmetry alone, and by `1296/193 =
6.71x` at the p67 control.  This is a representation reduction; the
direct graph must still derive the surviving coordinates.

## Exact 24-element orbit replay

The 24 signed/scalar stabilizer matrices were applied directly to the
normalized p67 forms:

```text
grade candidates               217
orbits                          64
linear-character surviving     199
actual p67 nonzero entries     193
orbit-relation failures          0
```

Every actual moment entry equals the predicted character multiple of
its orbit representative.  One six-entry orbit vanishes beyond the
linear-character rule (`199 - 193 = 6`), but all surviving orbit
relations are exact.

## Executed reconstruction into the terminal output

Keeping one scalar per surviving nonzero orbit, reconstructing the full
p67 moment and replaying the fourfold K contraction gives:

| Stage | Result |
|---|---:|
| Independent nonzero representatives | 52 |
| Reconstructed nonzero moment entries | 193 |
| Multiplications to reconstruct moment entries | 54 |
| Reconstructed terminal mismatches | **0 / 6,561** |

Thus the complete-period terminal output is executable from only the
independent orbit scalars through a short reconstruction followed by one
charged fourfold K contraction.  For p64 the corresponding upper bound
is 55 representative scalars, 199 reconstructed entries, and at most 144
reconstruction multiplications (`199 - 55`).

## What the rank-25 unfolding does and does not save

An invertible 25×25 RREF pivot minor was extracted from the p67 36×36
pair unfolding.  That minor alone touches:

```text
40 independent orbit parameters
54 orbit-character coefficient instances
```

Thus rank 25 does not reduce the moment input to 25 scalar unknowns.  A
rank factorization saves terminal evaluation work but still requires
40 of the 52 actual nonzero orbit scalars even for the chosen pivot
block.  This rules out the tempting “rank = number of inputs” shortcut.

Reproduction:

```sh
PYTHONPATH=scripts:artifacts/prime-field-formal-source \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_moment_compression_control.py
```
