# s65-derivative-linear-rank

**Status: structural reduction. Once the value frame `F` and fixed origin
tangent `dF(0)=(0,1,0)` are supplied, every derivative frame and every
first-variation output is affine-linear in the three coordinates of
`dF(1)`. The four complete-period derivative channels therefore lie in
the image of one map from `F_p^3`, of dimension at most three.**

This uses only the supplied separate first-variation K identities:

```text
dK(V(a),V(b); dV(a),0) and dK(V(a),V(b); 0,dV(b))
```

are bilinear in `VF` and linear in the chosen variation. Starting with
the already fixed `dF(0)` and the three unknown entries of `dF(1)`, the
ordered doubling/addition identities determine every `dF(x)` by affine
linear operations. Substitution into the fourfold sum preserves
affineness. Hence there is a fixed matrix `T` of shape `324 by 3` so
that

```text
complete_period_derivatives = particular + T * dF(1).
```

The 16 stabilizer orbits are therefore coordinate copies of at most
three underlying response scalars, not 16 independent parameters. This
does not assert that those response scalars are cheap: the missing
coefficient row still has to construct `T` and the particular response
from public K, forms and the p64 frame seed.

The analogous statement holds for the selector-corrected derivative
outputs, because multiplying by the selector weight and summing is
linear.
