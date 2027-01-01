# s65-frequency-orbit-scaling

**Status: exact scaling audit after validating all three frequency
contractions.**

For Frobenius index `d=(r-1)/ord_r(p)`, simultaneous orbit counts are:

```text
period pairs       = (r^2 - 1)/ord + 1
strip triples      = (r^3 - 1)/ord + 1
corner quadruples  = (r^4 - 1)/ord + 1.
```

Executed controls reproduce the counts exactly:

| control | period | strip | corner |
|---|---:|---:|---:|
| p67, index 2 | 149 | **10,807** | 788,841 |
| p613, index 4 | **2,649** | 1,750,333 | 1,156,969,457 |
| p13, index 1 | 21 | 382 | **7,241** |

At p64, `ord_r(p)=(r-1)/4` and these become:

```text
period pairs      =  36,893,488,172,747,324,649
strip triples     = 340,282,367,388,161,681,890,062,167,087,629,756,333
corner quadruples = 3,138,550,874,157,400,735,675,617,576,131,272,014,726,628,882,389,654,661,457.
```

Even the complete-period pair count is about `3.24e10` times the entire
gate; strip and corner are larger by `10^29` and `10^48`.

Thus direct frequency-orbit enumeration cannot be the p64 circuit. The
validated frequency equations are correct primitives, but they must be
contracted recursively with the radix/K-law so individual pair, triple
and quadruple orbits are never materialized.
