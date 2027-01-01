# s65-decomposition-rank-control

**Status: exact p67 control. The short-interval correction has full
405-channel rank as its endpoints vary, so a smaller fixed output-channel
span cannot compress it.**

For the normalized p67 forms, we formed the exact 405-coordinate
contribution of every plane point and accumulated all suffix intervals:

| Family | Rank over `F_67` |
|---|---:|
| Suffix strip in `s` | 73 |
| Suffix strip in `h` | 73 |
| Suffix corner | 405 |
| Complete-period nonzero support | 70 coordinates |

Thus the strip already spans 73 dimensions and the corner spans all 405
output dimensions.  Any compression must happen by contracting the
selector and K-law before exposing the final channels; choosing a fixed
smaller output-channel basis is not available.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_decomposition_rank_control.py
```
