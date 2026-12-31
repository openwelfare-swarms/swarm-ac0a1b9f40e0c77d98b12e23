# s41-norm-slice-p64-control

**Status: the p64 capped weight norm-slice factorization is exact on all
10 sampled plane residues (0 mismatches).**

The p64 carry-DP half distributions were independently combined both by
the original prefix-sum `pair_weight` and by the norm-slice identity

```text
g(s,h) = Σ_{a+b≤90,112} M_a(s) M_b(h).
```

All sampled values match, including the nonzero bootstrap weights
`(0,0)=3470`, `(1,0)=3466`, `(1,1)=3472`, and `(r−1,r−1)=3095`.

This verifies the `rank(g)≤90,113` interface directly at the target prime
p64, complementing the exact p67 entrywise control in `s40`.

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s41_norm_slice_p64_control.py \
  --json-out reports/s41-norm-slice-p64-control.json
```

Artifacts:

- `scripts/s41_norm_slice_p64_control.py`
- `reports/s41-norm-slice-p64-control.json`
