# s65-p15-coordinate80-counterexample

**Status: executed counterexample. At the p15 fixture
`(p,r)=(16477,16693)`, the complete-period value vector is exactly the
coordinate-80 basis vector, and coordinate 80 is `1`, not `(p-1)/2 = 8238`.**

The direct full-plane sum over all \(16693^2=278,656,249\) plane points
was executed in vectorized row shots. Coordinate 80 is the all-`F2`
product:

```text
S_80 = 1 mod p
(p-1)/2 = 8238 mod p
```

The executed sweep also evaluated all ten universal support candidates.
Only the all-`F2` pattern `(2,2,2,2)` is nonzero:

```text
patterns
  0000 0111 1011 1101 1110 0202 0220 2002 2020 2222
values
     0    0    0    0    0    0    0    0    0    1
```

Therefore the p67/p313 observation `S_80=(p-1)/2` is not a law over all
admissible K tensors: p15 has a different recovered K tensor and its
complete-period value support has collapsed to one coordinate. The
separately executed `s65-universal-K-small-family` controls hold the exact
signed p64 K tensor fixed and recover `S_2222=(p-1)/2` in both
nondegenerate cubic classes.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_p15_coordinate80_counterexample.py
```
