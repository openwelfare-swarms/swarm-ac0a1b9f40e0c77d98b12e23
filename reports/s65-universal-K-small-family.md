# s65-universal-K-small-family

**Status: executed four-prime control. For the exact signed K tensor used
by the p64 target, the complete-period value vector has three cubic
classes. Their three vectors sum coordinatewise to zero; the two
nondegenerate classes have `S_2222=(p-1)/2`, and the degenerate class has
`S_2222=1`.**

The controls reconstruct the frame from the public signed K tensor, check
the period and value laws, and sweep every normalized orthogonal form pair
`(c,d)` with `c^2+d^2=-1 mod r`. The complete-period plane sums are exact
integer tensor contractions.

| p | r | class vectors `(S0000, S0111, S2222)` |
|---:|---:|---|
| 61 | 61 | `(0,0,1)`, `(50,22,30)`, `(11,39,30)` |
| 67 | 73 | `(0,0,1)`, `(27,13,33)`, `(40,54,33)` |
| 139 | 163 | `(0,0,1)`, `(56,27,69)`, `(83,112,69)` |
| 163 | 139 | `(0,0,1)`, `(43,77,81)`, `(120,86,81)` |

In every row each column sums to zero modulo `p`, and
`S_2222=(p-1)/2` in both nondegenerate classes. The p64 normalized
`(c,d)` has four distinct forms and is in the nondegenerate family, so
the control predicts

```text
S_2222(p64) = (p-1)/2 = 4611686018927389401.
```

The two nondegenerate vectors are negatives, and every one satisfies

```text
S_0111 = -2 S_0000 mod p.
```

Thus the complete-period value part reduces to one scalar:

```text
(S_0000, S_0111, S_2222) = (x, -2x, (p-1)/2).
```

This also corrects the scope of the earlier p15 counterexample. The p15
fixture has a different recovered K tensor; it refutes a law over all
admissible K tensors, not over the exact signed K tensor used at p64.

Only the scalar `x=S_0000` remains in the complete-period value part. The
derivative channels and short selector correction still have to be
derived. Thus this result collapses the three value scalars to one and
identifies the finite three-class algebra, but is not yet the charged
final-output circuit.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_universal_K_small_family.py
```
