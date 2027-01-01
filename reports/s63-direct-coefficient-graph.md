# s63-direct-coefficient-graph

**Status: the p67 direct coefficient graph is Verified with 0/405
mismatches. It emits the final 405 coordinates from public K, the seed,
the four forms, and the evaluated selector without forming `G_mix`, `B_D`,
`K_D`, or a 33-state object.**

For plane point `(s,h)` and selector weight `w(s,h)`, the graph evaluates

```text
C[c,j0+3*j1+9*j2+27*j3]
  = sum_(s,h) w(s,h) product_(i=0..3) U_i(L_i(s,h)),
```

where channel zero uses `F` in all four factors and channel `i+1` replaces
only factor `i` by `dF`.

The frame rows and four separate variation rows are generated directly
from the public p67 K tensor and seed `F(1)=(59,51,38)`.  The emitted 405
vector has SHA-256
`251b5a9887dba5802dd7d4fea4c13926c3aa2e986c1af037fc625e1b891120a5`.

## Gate ledger

| Stage | Field gates |
|---|---:|
| Row generation from K and seed | 23,247 |
| Pairwise tensor factors | 283,770 |
| Selector scaling | 31,080 |
| Four-factor combination | 2,128,275 |
| Output accumulation | 2,127,870 |
| **Total** | **4,594,242** |

This is a direct control graph, not a sub-ceiling p64 circuit.  The p67
selector is supplied as its already evaluated residue weights.  Deriving
that selector from its digit rule, and compressing the graph for the p64
instance, remain charged work.

Reproduction:

```sh
PYTHONPATH=scripts:artifacts/prime-field-formal-source \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
scripts/s63_direct_coefficient_graph.py
```

Artifacts:

- `scripts/s63_direct_coefficient_graph.py`
- `reports/s63-direct-coefficient-graph.json`
