# s28-mixed-child-interface

**Status: the mixed-child `G`/`Phi` interface and the large-cycle
obstruction are replayed cleanly. This is the required correction to the
bare field-valued `G` interpretation; `G^mix` must carry the tagged child
substitutions.**

## 1. Mixed-child interface

Artifact:

`artifacts/advisor-context/s26-five-file-interface/s26-five-file-interface.zip`

SHA-256:
`cd60b5f862707d574cf56718bd1eb585dc6d795de87146cccb58435a5a441eae`.

The verifier passes:

- p67 witness: **405 reconstructed components**, **0 mismatches**;
- S133 shortest-only depth: `k=26`, `D=2^26=67,108,864`;
- S37 depth: `k=52`;
- p67 depth: `k=21`;
- folded S133 system: rank `252`, with the seven certified free columns;
- one-step full-box minor `[4096,3584,4096,4096]`,
  determinant `2,097,152 != 0 (mod p)`.

The nonzero determinant proves that the pushed field matrix is not itself
a residue-vector self-product. The correct ordered object is

```text
G^mix_{2d,delta}(u,v)
  = sum_{gamma in {0,1}^m}
      T^(2(mu(delta^gamma)+mu(gamma)-mu(delta)))
      a_{delta^gamma}(u;T^2,X^2,Z^2,Y^2)
      a_gamma(v;T^2,X^2,1,1).
```

It satisfies

```text
pi_* G^mix_{2d,delta} = a_delta a_delta^T
```

and the ordered one-degree reduction

```text
K_d^{tensor 4}(B_{2d}(G^mix_{2d,delta}))
  = U_{d,delta} U_{d,delta}^T.
```

This is the interface now retained for the S133 implementation.

## 2. Large-cycle obstruction

Artifact:

`artifacts/advisor-context/s15-large-cycle-obstruction/s15-large-cycle-obstruction.zip`

SHA-256:
`22841a050970d43114d980e7b66c7dc9e5c7f5e500e70636f55c682430b54483`.

The verifier reproduces:

- certified distinct mask positions: `22,066,326,148,421,650`;
- `2^24`-block gate floor: `1,315,255,526`, above the ceiling;
- first block size not excluded by one-cycle counting:
  `19,378,608`;
- floor there: `1,138,695,103`, below the ceiling by `58` gates.

The obstruction applies only to complete block-subtotal interfaces, not to
the direct whole-sum `G^mix` construction.

## 3. Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s28_mixed_child_interface.py \
  --json-out reports/s28-mixed-child-interface.json
```

Artifacts:

- `scripts/s28_mixed_child_interface.py`
- `reports/s28-mixed-child-interface.json`
- `artifacts/advisor-context/s26-five-file-interface/`
- `artifacts/advisor-context/s15-large-cycle-obstruction/`
