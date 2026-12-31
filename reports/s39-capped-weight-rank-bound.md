# s39-capped-weight-rank-bound

**Status: the p64 capped S133 plane weight is the norm-slice Gram form**

```text
g(s,h) = sum_{a+b <= 90,112} M_a(s) M_b(h)
       = M^T P M,
```

**so its exact rank is at most 90,113, versus `r = 9,223,372,043,186,831,161`.**

The bitset convolution of the allowed eleven-digit square set reaches all
`90,113` norms `0..90,112`, so this is the tight bound furnished by the
norm-slice factorization.

This gives a concrete compression interface: instead of materializing the
`r×r` residue matrix, one may aggregate by the 90,113 norm slices. The
remaining work is to evaluate the corresponding weighted four-form
contraction in less than `1,138,695,161` field gates.

## Reproduction

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s39_capped_weight_rank_bound.py \
  --json-out reports/s39-capped-weight-rank-bound.json
```

Artifacts:

- `scripts/s39_capped_weight_rank_bound.py`
- `reports/s39-capped-weight-rank-bound.json`
