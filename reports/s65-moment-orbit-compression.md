# s65-moment-orbit-compression

**Status: the p64 24-element signed/scalar stabilizer acts linearly on
the full-period quadratic moment and reduces its 1,296 entries to 199
possible entries in 55 independent orbits. Local covariance was executed
on three p64 plane points for all 24 stabilizer elements with zero
failures.**

The character of `F(omega*x)` on the p64 frame is

```text
F(omega*x) = diag(1,rho,1) F(x),
rho = 2,041,472,731,235,713,554 mod p.
```

Reflection contributes `J=diag(-1,-1,+1)`.  Combining these actions with
the 24 linear maps that permute/sign/root-scale the four normalized
forms gives 24 character-weighted permutations of the quadratic-moment
indices.

Results:

| Quantity | Count |
|---|---:|
| Raw moment entries | 1,296 |
| Total-grade candidates | 217 |
| Symmetry-forced zeros | 18 |
| Surviving entry upper bound | **199** |
| Independent moment orbits | **55** |
| Orbit sizes | `1^3, 2^8, 4^44` |

The local covariance checks use the actual p64 K and seed frame via a
Lucas ladder, for every stabilizer matrix at three independent plane
points.  Every comparison matches.

Thus the full-period moment has at most **55 independent scalar values**
(with 199 entries reconstructed by known signs/roots), a
`1296/55 = 23.56x` reduction.  Deriving these 55 values from the public
inputs is now the isolated full-period coefficient problem.

The JSON receipt contains the explicit **55-orbit table**: each entry
lists its representative four-component monomial index and all members
with the exact field multiplier that reconstructs them.  The table has
199 member records total, so it is directly consumable by the final
coefficient circuit without recomputing the stabilizer action.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_moment_orbit_compression.py
```
