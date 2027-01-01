# s65-complete-period-values

**Status: two-prime executed control. Complete-period value support is
exactly six coordinates, and coordinate 80 equals `(p-1)/2 = -1/2` at
both p67 and p313.**

| Coordinate | p67 value | p313 value |
|---:|---:|---:|
| 0 | 27 | 309 |
| 13,31,37,39 | 13 | 40 |
| 80 | **33** | **156** |

Both coordinate-80 values satisfy

```text
33  = (67-1)/2
156 = (313-1)/2,
```

so this fixes the singleton orbit `(2,2,2,2)` and leaves only **two**
unknown complete-period value-orbits.

The six-point support and fourfold stabilizer characters match exactly
at both primes.  This is an executed two-prime law and reduces the
complete-period value problem to the remaining two scalars:

```text
value(S_(0,0,0,0)) and value(S_(0,1,1,1)).
```

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_complete_period_values.py
```
