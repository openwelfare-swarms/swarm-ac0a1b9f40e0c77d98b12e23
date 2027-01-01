# s65-fiber-rank-control

**Status: executed negative control. The complete sum over one plane
coordinate is not constant and does not collapse below the output
dimension.**

For each fixed vertical coordinate `s`, sum the fourfold frame tensor
over every horizontal coordinate `h`. The resulting 81-vectors have:

| p | r | distinct fibers | fiber rank |
|---:|---:|---:|---:|
| 67 | 73 | 73 | 48 |
| 313 | 349 | 349 | **81** |

Thus no constant or universal low-dimensional fiber can erase one
coordinate before the selector is applied. The p313 rank fills the
entire 81-coordinate value space. A direct p64 graph must retain the
two-coordinate interaction or an equivalent frequency/K-law
compression.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_fiber_rank_control.py
```
