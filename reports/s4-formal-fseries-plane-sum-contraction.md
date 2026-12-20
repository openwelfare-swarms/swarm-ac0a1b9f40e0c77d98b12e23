# S4 Fseries-support plane-sum contraction (`s4-fseries-plane-sum-contraction`)

**Status:** `Verified` finite exact declared-ball `c/alpha/beta` contraction on
the verified `935cdb6` Fseries `(T,Y)` support, and exact `4db063b` route
parity on `p=19/r=13`, `p=37/r=31`, `p=67/r=73`, and larger `p=313/r=349`;
**no** `Lp[1/2,O(1)]`, `100x`, or 256-bit claim.

## What is contracted

`prototypes/formal_fseries_plane_contraction.py` uses the declared support
regime

```
B_H = { (h,j) in Z^2 : 4 (h^2 + j^2) <= H },   H = 40
```

with exact Fseries support keys

```
T = 4 (h^2 + j^2),   Y = 2 (h + j).
```

The actual three plane-label functions `c`, `gcomp`, and `g1` (the direct
inputs to `alpha`/`beta` and `D/dD`) are evaluated with the exact 4db063b
4-coordinate frames and common `fac`, aggregated by the Fseries `(T,Y)` keys,
and summed. Exact equality with flat direct ball evaluation is asserted for
every label.

## Declared contraction results

| curve | `r` | `H` | ball points | Fseries support keys | `r^2` | `r^2 / ball` | `c/gcomp/g1` exact |
|---|---:|---:|---:|---:|---:|---:|---|
| `p=19/r=13` | 13 | 40 | 37 | 21 | 169 | 4.57x | all true |
| `p=313/r=349` | 349 | 40 | 37 | 21 | 121,801 | 3,292x | all true |

The support-key count is 21 (vs 37 direct ball points), and the labeled
ball work is strictly below `r^2` on both curves. A deliberate ball shift
(`H=40 -> H=56`) changes the support-key count and is detected
(`negative_control_ball_shift_detected=true`).

## Exact 4db063b parity

| curve | `p` / `r` | `t_hat` | route F2 | route ok/eq | `D/dD` vs 4db | c/alpha/beta route |
|---|---|---:|---:|---|---|---|
| canonical | 19 / 13 | 7 | 27,702 | both true | exact | exact |
| larger | 313 / 349 | 17 | 283,078 | both true | exact | exact |
| larger | 37 / 31 | 12 | 188,552 | both true | exact | exact |
| larger | 67 / 73 | 3 | 60,205 | both true | exact | exact |

The four curve checks also satisfy `K_exact_independent=true`,
`B_orthogonal=true`, `plane_or_witness=true`, `t_hat_matches_t=true`,
`no_q_index=true`, and both route negatives return `ok=false`.

## Remaining limits

- This is a **declared-ball support-regime** contraction (`H=40`, 37 points),
  not the full `[0,r)^2` plane box (`121,801` points at `r=349`).
- It reuses the verified `935cdb6` Fseries support keys and applies them to the
  exact actual label functions; it does not yet construct the full
  81-coordinate `K_4` Fseries table over the whole box.
- Hidden exponents `m=1+d(l+1)`, `Fcost`/`Fvol` `O_a(1)`/`O(l+1)` remain;
  no asymptotic, `Lp[1/2,O(1)]`, `100x`, or 256-bit claim.

## Receipt

- Script: `prototypes/formal_fseries_plane_contraction.py`
- Receipt: `reports/s4-formal-fseries-plane-sum-contraction.json`
- Command:
  ```
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
    /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python prototypes/formal_fseries_plane_contraction.py
  ```
- Exit `0`; wall `5.32 s`; peak RSS `149,844 KiB` on this run.
- Input SHA-256s recorded in JSON.
