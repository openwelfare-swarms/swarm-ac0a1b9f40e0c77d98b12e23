# s65-p313-moment-control

**Status: independent p313/r349 full-plane replay confirms every
compression count: 193 actual nonzero moment entries, 199
symmetry-compatible entries in 55 independent orbits, 0 orbit-relation
failures.**

The p313 fixture is not derived from p67.  Its normalized frame has
`rho=98`, and the same 24 stabilizer action was applied to its
349²-point full-plane moment.

```text
actual nonzero entries       193
grade candidates             217
orbits                        64
linearly surviving entries   199
surviving orbits              55
orbit-relation failures        0
```

This reproduces the p67 result exactly, including the single six-entry
orbit that vanishes beyond the linear-character rule (`199 -> 193`).
It therefore confirms the p64 upper-bound structure independently at a
larger prime.

Among the 55 linearly surviving orbit representatives, exactly three
are zero in the actual p313 moment; the other 52 are nonzero.  Their
zero orbits cover six of the 199 candidate entries, leaving the observed
193.  Thus both p67 and p313 have 52 actual nonzero orbit scalars,
while 55 is the linear-symmetry upper bound relevant to p64.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_p313_moment_control.py
```
