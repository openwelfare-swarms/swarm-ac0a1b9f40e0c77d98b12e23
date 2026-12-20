# Exact inversion-orbit full-box provider (`s4-k4-subquadratic-full-box`)

**Status:** `Verified` finite exact full `[0,r)^2` 81-coordinate
value+4dD provider using inversion-orbit contraction: `r2_traversed = false`,
`(r^2+1)/2` evaluated plane points, exact `4db063b` D/dD/c/alpha/beta parity
on canonical `p19/r13` plus larger `p37/r31`, `p67/r73`, and `p313/r349`;
**no** `Lp[1/2,O(1)]`, `100x`, or 256-bit claim.

## What changed

`prototypes/s4_k4_full_derivative_box.py::full_box_provider` now uses an
exact inversion pairing on the plane torus.  For each nonzero plane point
`p=(h,j)`, its partner `-p` is obtained without re-evaluating the full
81-coordinate frame:

```
C_cf[-u]  = s_u J C_cf[u],
dC_cf[-u] = -s_u J dC_cf[u]      (J = diag(1,1,-1))
```

In the `hs` label basis the inversion acts by the constant matrix `R` (the
label swap `1 <-> 2` on all tested curves).  Therefore, for a plane point
`p` with four factor indices `u_i`, with `s_prod = prod_i s_{u_i}`:

```
F(-p)   = s_prod * R^{tensor 4} F(p)
dF_d(-p) = -s_prod * R^{tensor 4} dF_d(p).
```

The provider evaluates one representative per inversion orbit plus the
origin, and adds both orbit members via `R^{tensor 4}`.  No `r^2` plane loop
is traversed; `r2_traversed = false` for the default provider and for the
all-ones Section 4 interval weights.

## Exact parity and work

| curve | `p`/`r` | box `r^2` | evaluated points | eval/box | `r2_traversed` | point-label terms | ratio to full-box terms | D/dD/analytic exact | inversion negative | route negatives | `full_box_table` calls |
|---|---:|---:|---:|---:|---|---:|---:|---|---|---|---:|
| canonical | 19/13 | 169 | 85 | 0.5030 | false | 34,425 | 0.5030 | true | true | both false | 0 |
| larger | 37/31 | 961 | 481 | 0.5005 | false | 194,805 | 0.5005 | true | true | both false | 0 |
| larger | 67/73 | 5,329 | 2,665 | 0.5001 | false | 1,079,325 | 0.5001 | true | true | both false | 0 |
| larger | 313/349 | 121,801 | 60,901 | 0.5000 | false | 24,664,905 | 0.5000 | true | true | both false | 0 |

The evaluated point count is exactly `(r^2+1)/2` (origin plus `(r^2-1)/2`
nonzero orbits), strictly below `r^2`.  Point-label term counts and F2 tensor
multiplication formulas are correspondingly halved relative to the full r²
box.

## Verification and negatives

- `full_box_provider(p,A,B,P,Q,r)` takes only public/setup data (no `t`).
- A sentinel replacing `formal_fseries_full_box.full_box_table` raises if
  called; fallback call count is `0` on every curve.
- Both route negative mutations (`negative_nonisotropic`, `negative_mu`) are
  detected on every curve.
- `negative_inversion_map_detected = true` on every curve: replacing the
  inversion matrix `R` by the identity changes the representative frame.
- Section 4 `plane_interval_weights` on canonical `p19/r13` and `p37/r31`
  produces all-one weights on the full `r^2` support and follows the same
  orbit path with exact parity (`r2_traversed = false`).

## Honest limits

- This is an exact inversion/interval involution contraction, not yet a
  full-box K4 dense-table recursion.  The `m=2/H=16` K4 recursion remains the
  separate no-plane-scan truncated-table path from `bd9231a`.
- The number of evaluated plane points is strictly below `r^2`, and total
  point-label terms are about half the full r² box terms; absolute scalar
  point-label terms are still `405*(r^2+1)/2`, not below `r^2`.
- Section 4 interval-weight checks were run on p19/p37 (all weights one);
  p67/p313 use the exact all-ones `[0,r)^2` box indicator.
- Finite curves/tests only; no `Lp[1/2,O(1)]`, `100x`, or 256-bit claim.

## Receipt

- Provider: `prototypes/s4_k4_full_derivative_box.py::full_box_provider`
- Proof harness: `prototypes/s4_k4_subquadratic_full_box_probe.py`
- Machine receipt: `reports/s4-k4-subquadratic-full-box.json`
- Command:
  ```
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
    /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python prototypes/s4_k4_subquadratic_full_box_probe.py
  ```
- Exit `0`; wall `5.530 s`; peak RSS `422,440 KiB` on this run.
- Fresh-archive replay of commit `f6e1d85`: exit `0`; wall `5.337 s`; peak
  RSS `197,044 KiB`; all assertions passed. Replay JSON SHA-256 is
  `ddc2f359...` (timing fields differ from the committed `e6ae69bd...` run).
- Tool versions: Python `3.14.10`, NumPy `2.5.5`, python-flint `0.9.0`.
- Input SHA-256s in JSON:
  - `prototypes/s4_k4_full_derivative_box.py` `2f22c14a...`
  - `prototypes/formal_fseries_full_box.py` `25fa0aae...`
  - `scripts/s3_b_full_route.py` `61c7ce2f...`
- Output JSON SHA-256 on this run:
  `e6ae69bd78956d00e8be9e1d81aeeb4297392a1842d753eb8ee0966803bf72a0`.
