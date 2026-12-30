# s20-nonlinear-row-transport

**Status: the nonlinear row transport is Verified on all p67 plane pairs
(`5,329/5,329`, zero mismatches), and the 36-witness fixed-bilinear-K
obstruction is repaired by a degree-five monomial feature family on those
36 witnesses. The degree-five single-terminal large-ring circuit is not yet
below the charged operation ceiling; the exact missing interface is the
aggregation of the point transport, not the local K identity.**

## 1. What the transport does

The fixed bilinear map on six Veronese coordinates cannot produce

```text
H(v_w,v_z) = F(w+z) tensor F(nu(w-z)),       nu = 62 mod 73
```

The FLINT replay of the 36 signed witnesses confirms:

```text
rank X     = 6
rank [X|Y] = 15
```

The exact nonlinear transport instead starts from the nine entries of
`K(v_w,v_z)=F(w+z) tensor F(w-z)`, recovers both projective frame factors,
canonicalizes them with the finite-ring frame section, advances the second
point by `nu`, and returns

```text
F(w+z) tensor F(nu(w-z)).
```

It is a nonlinear map on the nine K-output entries, not another bilinear
map on the six lifts.

## 2. Executed p67 verification

The transport was executed for every ordered pair `(w,z)` in `Z_73^2`:

| Check | Result |
|---|---:|
| Plane pairs | 5,329 |
| Value mismatches | 0 |
| Canonical frame points | 73 |
| `nu` scalar additions in the control | 52,560 |
| FLINT rank witness | `(6,15)` |

The p67 scale is shared by caching the 73 distinct canonical frame points;
the full 64-bit ring cannot use an `O(r)` cache without paying the
transport at each point.

## 3. Degree-five feature test

The 55 monomials of total degree up to five in the three frame coordinates
repair the 36 signed witnesses:

```text
rank X_36       = 36
rank [X|Y]_36   = 36
```

The same 36-witness repair was verified on the **actual supplied large
finite-ring frame** using `QuotientNativeFrameLift`: the six-lift rank is
`(6,15)`, while degree-five monomials give `(36,36)`. This is a real
large-ring finite witness repair, not a p67-only rank fit.

The corresponding large-ring single-terminal aggregate was also executed
from the 55 summed features: FLINT finds **324 nonzero coefficients**, and
all 9 aggregate coordinates match the direct 36-row sum. Its charged upper
bound is `324 + 36*55 = 2,304` field operations on the witness support.

FLINT also constructs the explicit 55-by-9 coefficient map for these 36
witnesses; it has **319 nonzero coefficients** and reproduces all 36
9-coordinate targets with zero mismatch.

The corresponding single-terminal aggregate
`sum_t w_t Y(t)` was executed from the 55 summed features in exactly
`319` multiplications plus the feature accumulation; all 9 aggregate
coordinates matched the direct 36-row sum.  This is a real degree-five
single-terminal circuit for the repaired finite witness set, but it is not
yet the uniform large-ring circuit.

They do **not** repair the complete p67 ring:

```text
rank X_73       = 45
rank [X|Y]_73   = 54
```

Degree eight monomials repair the complete p67 ring (`rank 72/72`,
164 monomials), confirming that the bounded-degree correction grows with
the ring and cannot simply be replaced by the 55-feature degree-five
witness map.

Combining both K outputs `P=K(v_w,v_z)` and
`Q=K(v_{νw},v_{νz})` in the same 18-coordinate degree-two feature space
still fails pointwise: on all 5,329 p67 pairs,
`rank X=172` and `rank [X|Y]=181`, so all nine target columns remain
outside the span.

The fixed feature family still fails at degree three on the same pairs:
1,330 monomials, `rank X=978`, `rank [X|Y]=987`, again all nine target
columns outside the span.  At degree four the p67 row count alone is below
the 7,315-column feature count, so a finite p67 fit is underdetermined; it
does not establish a uniform large-ring map.

Thus the 36-witness certificate cannot be silently promoted to a uniform
bounded-degree feature theorem. The point transport is required for the
uniform map.

## 4. Charged large-ring transport lower bound

For the supplied large ring, `nu` has 62 bits and an affine scalar
multiplication needs at least `124` point additions.  Each point addition
needs one base-field inversion; for `p=9223372037854778803`, the
inverse exponent has a charged multiplier lower bound of `81`.  This gives:

| Quantity | Value |
|---|---:|
| Fields ops per point transport, lower bound | 10,044 |
| Point transports for a full `r` table | 9,223,372,043,186,831,161 |
| Full-table lower bound | 92,639,548,801,768,532,181,084 |

The full-table bound is the reason the next circuit cannot enumerate all
`r` transport points.  It must fold the transport into the degree-five
single-terminal zero-frequency aggregation or replace the point map with a
charged nonlinear feature circuit.

## 5. Artifacts

- `scripts/s20_nonlinear_row_transport.py`
- `reports/s20-nonlinear-row-transport.json`
- `artifacts/advisor-context/s15-alignment-evaluation/{PROOF.md,results.json}`

Reproduction:

```sh
PYTHONPATH=scripts:artifacts/prime-field-formal-source \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s20_nonlinear_row_transport.py \
  --json-out reports/s20-nonlinear-row-transport.json
```
