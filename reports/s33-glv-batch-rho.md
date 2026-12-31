# s33-glv-batch-rho

**Status: a fresh public-input 64-bit scalar was recovered and verified by
the six-element CM automorphism orbit comparator. It is an external
validation ladder, not the K-law circuit and not a below-rho update-count
claim.**

## 1. Public input

The harness generated the scalar before starting the solver. The solver
was given only `(p,r,P,Q,zeta_p,lambda_r)`:

```text
p          = 9223372037854778803
r          = 9223372043186831161
P          = (2956600822393573338, 6122711628536858124)
Q          = (8656508265745553741, 8435189689023087629)
zeta_p     = 2041472731235713554
lambda_r   = 52252764466709111
```

The public automorphism checks pass:

```text
zeta_p^2 + zeta_p + 1 = 0 mod p
lambda_r^2 + lambda_r + 1 = 0 mod r
(zeta_p * P.x, P.y) = [lambda_r] P
(zeta_p * Q.x, Q.y) = [lambda_r] Q
```

## 2. Executed recovery

The 2,048-walk batch solver canonicalizes distinguished endpoints under
the six-element orbit `(x,y) -> (zeta^j*x, +/-y)` and stores the scaled
coefficients `lambda^j` (with sign) in the endpoint table.

| Quantity | Measured |
|---|---:|
| `t_hat` | `5614542767189483685` |
| harness scalar equality | exact |
| `[t_hat]P = Q` | `true` |
| total walk updates | `3,828,259,072` |
| wall time | `39.85 s` |
| peak RSS | `65,376 KiB` |
| matched rho wall | `193.709 s` |

The wall-time ratio against the matched baseline is about `4.86x`.  The
update count is above the matched `1,138,695,161` step ceiling, so this
result is **not** a below-ceiling rho replacement.

## 3. Scope

This closes a practical end-to-end public-input scalar recovery on a fresh
full-range scalar. It does not supply the K-law scalar gate; it remains a
measured comparator for the algebraic route.

## 4. Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s33_glv_batch_rho.py \
  --json-out reports/s33-glv-batch-rho.json
```

Artifacts:

- `scripts/s33_glv_batch_rho.c`
- `scripts/s33_glv_batch_rho.py`
- `reports/s33-glv-batch-rho.json`
