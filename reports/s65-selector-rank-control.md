# s65-selector-rank-control

**Status: exact p67 rank control and p64 active-row consequence. The
collapsed selector is rank one but has every residue row active, so
rank-one factorization does not reduce the frame-row count.**

The `c_R`-collapsed selector is

```text
G(s,h) = n(s)n(h).
```

For p67:

| Object | Rank |
|---|---:|
| Collapsed `n n^T` | 1 |
| Original signed S133 weight | 73 |

Both have 73 active rows because every `n(t)` is nonzero.

For p64,

```text
n(t) = 8 on [0,B),  n(t) = 7 on [B,r),
active rows = r = 9,223,372,043,186,831,161.
```

Thus the rank-one factorization `n n^T` still has a dense factor vector:
every one of the `r` rows is active.  The 90,113 norm-slice rank bound
does not bound the number of active frame rows.  Enumerating frame rows
independently cannot cover them, even in four-row blocks; the direct
graph must aggregate the frame sequence algebraically across the whole
cyclic group.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_selector_rank_control.py
```
