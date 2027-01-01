# s65-p15-coordinate80-counterexample

**Status: executed counterexample. At the p15 fixture
`(p,r)=(16477,16693)`, complete-period coordinate 80 is `1`, not
`(p-1)/2 = 8238` .**

The direct full-plane sum over all \(16693^2=278,656,249\) plane points
was executed in vectorized row shots. Coordinate 80 is the all-`F2`
product:

```text
S_80 = 1 mod p
(p-1)/2 = 8238 mod p
```

Therefore the p67/p313 observation `S_80=(p-1)/2` is fixture-specific,
not a universal two-prime law over all admissible frames.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_p15_coordinate80_counterexample.py
```
