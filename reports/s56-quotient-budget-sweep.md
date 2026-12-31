# s56-quotient-budget-sweep

**Status: the canonical quotient comparator does not recover any of 15
fresh 64-bit scalars within the matched rho update ceiling.**

Each trial used a fresh public target and stopped at

```text
556,003 thread steps x 2,048 walks
= 1,138,694,144 updates
< 1,138,695,161 matched rho steps
```

All 15 trials missed:

| Quantity | Value |
|---|---:|
| Fresh scalars | 15 |
| Solver recoveries | 0 |
| Updates per trial | 1,138,694,144 |
| Peak RSS | 65,140 KiB |
| DP hits across trials | 0 |

This is a clean negative result for the current canonical-every-step
quotient walk as a below-rho recovery engine.  It does not exclude a
different quotient transition or the K-law algebraic route.

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s56_quotient_budget_sweep.py \
  --count 15 --max-steps 556003 --timeout 40 \
  --json-out reports/s56-quotient-budget-sweep.json
```
