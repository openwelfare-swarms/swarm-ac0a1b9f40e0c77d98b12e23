# S4 full-plane Fseries support and K4/81-coordinate check (`s4-fseries-full-box`)

**Status:** `Verified` finite exact full `[0,r)^2` 81-coordinate `(T,Y)`
support parity, exact `K4` elliptic-factor and 81-coordinate product-frame
tensor identity, and exact `4db063b` route parity on `p=19/r=13`,
`p=37/r=31`, `p=67/r=73`, and `p=313/r=349`; **no** `Lp[1/2,O(1)]`, `100x`,
or 256-bit claim.

## What is extended

`prototypes/formal_fseries_full_box.py` extends the declared `H=40` ball
contraction (`c2ca4d2`) to the actual full plane box

```
[0,r)^2 = { (h,j) : 0 <= h,j < r }
```

and aggregates the full 81-coordinate plane frame for all labels and all four
first derivatives by the Fseries support keys

```
T = 4(h^2 + j^2),   Y = 2(h + j).
```

The script records `points = r^2`, the number of `(T,Y)` keys, total
point-label terms, and whether the plane traversal is `r^2` (`r2_traversed =
true`). The latter is explicit: this full-box table is a grouping of all
`r^2` plane points, not a sub-`r^2` evaluation.

For K4, the script constructs the exact elliptic-factor tensor
`K4_E = check_formal.get_tensor(cf.frames(...))(4)` with shape `225 x 2025`
(455,625 entries) and verifies

```
K4_E(V_8(C[u]) tensor V_8(C[v]))
  = V_4(C[(u+v) mod r]) tensor V_4(C[(u-v) mod r]).
```

It also verifies the precise bridge from the route's common-`fac` 81-frame
to the periodic `cf.frames` 81-frame on every plane point:

```
fac(h,j) * tensor_i C_route[(h v_i + j w_i) mod r]
  = tensor_i C_cf[(h v_i + j w_i) mod r].
```

On the decomposable 81-frame `F(x) = tensor_i f_i(x_i)`, the 81-coordinate K4
action is the tensor product of the four elliptic `K4_E` factors. That action
is checked on actual plane pairs (24 plane pairs x 4 factors = 96 factor
actions per curve) without materializing the dense 81-coordinate `V_4` or
`V_8` tensors.

## Full-box contraction and exact 4db063b parity

| curve | `p`/`r` | box points `r^2` | `(T,Y)` keys | keys/points | value terms | total value+dD terms | tensor F2 muls (formula) | `D/dD` vs 4db | route F2 total | route wall |
|---|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|
| canonical | 19/13 | 169 | 91 | 0.538462 | 13,689 | 68,445 | 98,865 | exact | 27,702 | 0.142 s |
| larger | 37/31 | 961 | 496 | 0.516129 | 77,841 | 389,205 | 562,185 | exact | 188,552 | 0.312 s |
| larger | 67/73 | 5,329 | 2,701 | 0.506849 | 431,649 | 2,158,245 | 3,117,465 | exact | 60,205 | 0.131 s |
| larger | 313/349 | 121,801 | 61,075 | 0.501433 | 9,865,881 | 49,329,405 | 71,253,585 | exact | 283,078 | 1.103 s |

For every curve, the full-box 81-coordinate value vector `D` and all four
derivative vectors `dD` equal the `4db063b` route outputs; the three public
label sums `c`, `gcomp`, `g1` reproduce `c`, `alpha`, `beta` and
`deep.analytic_dl` exactly.

The tensor-F2-mult formula counts the vectorized 81-coordinate tensor products
only: per point and per value/dD channel, `3^2 + 3^3 + 3^4 = 117` Fp2
multiplications, plus 81 `fac` scalings; no route or precompute operations are
included. The exact route F2 primitive counts are recorded in the JSON under
`route_parity[].route_f2`.

## K4/81-coordinate checks

| curve | `p`/`r` | `K4` shape | elliptic pairs checked | exhaustive? | pairs exact | plane pairs x factors | factor actions exact | negative shift detected |
|---|---:|---|---:|---|---:|---:|---|---|
| canonical | 19/13 | 225 x 2025 | 169 | yes | yes | 24 x 4 = 96 | yes | yes |
| larger | 37/31 | 225 x 2025 | 961 | yes | yes | 24 x 4 = 96 | yes | yes |
| larger | 67/73 | 225 x 2025 | 62 | no (deterministic sample) | yes | 24 x 4 = 96 | yes | yes |
| larger | 313/349 | 225 x 2025 | 62 | no (deterministic sample) | yes | 24 x 4 = 96 | yes | yes |

The route-frame bridge was checked on every plane point: `169`, `961`, `5329`,
and `121801` points respectively. Dropping `fac` is detected on all four
curves (`negative_drop_fac_detected = true`).

## Route-level exact parity and negative controls

All four curves satisfy:

- `route_ok = true`, `route_eq_ok = true`, `no_q_index = true`,
- `t_hat` recovers `t` and `[t_hat]P = Q`,
- independent `deep.fast_k` K equality, `K_rank = 323`, `K_rows = 328` on all
  four curves (per JSON),
- orthogonal quaternion B, plane membership witness, and exact
  `D/dD` vs the full-box 81-coordinate table,
- `negative_nonisotropic_ok = false` and `negative_mu_ok = false`, i.e. both
  deliberate route mutations are detected as failures.

Additional full-box negative controls:

- omitting one plane point changes the full-box sum
  (`negative_omit_last_point_detected = true` on all four curves);
- dropping the common `fac` breaks the route-frame/periodic-frame bridge
  (`negative_drop_fac_detected = true` on all four curves);
- shifting the K4 sum index changes its output
  (`K4_negative_shift_detected = true` on all four curves).

## Explicit limits

- The full `[0,r)^2` `(T,Y)` table traverses all `r^2` points. Its support-key
  count is approximately `r^2/2` only because `(h,j)` and `(j,h)` share the
  same `(T,Y)` key; it is **not** a sub-`r^2` work reduction.
- `K4` is verified on the elliptic factor and on the actual 81-coordinate
  product-frame images, but this commit does not yet execute a complete
  terminal-to-`U_{1,0}` Fseries square-root recursion powered by `K4` on the
  81-coordinate frame.
- The full 81-coordinate `K4` matrix is not materialized densely; the verified
  action is the exact tensor product of four `225 x 2025` elliptic `K4_E`
  actions (the route-frame bridge proves the frame is decomposable).
- No `Lp[1/2,O(1)]`, asymptotic, `100x`, or 256-bit claim is made.

## Receipt

- Script: `prototypes/formal_fseries_full_box.py`
- Machine receipt: `reports/s4-formal-fseries-full-box.json`
- Command:
  ```
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
    /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python prototypes/formal_fseries_full_box.py
  ```
- Exit `0`; wall `18.175 s`; peak RSS `916,448 KiB` on this run.
- Fresh-archive replay of commit `bd1af32`: exit `0`; wall `17.695 s`; peak
  RSS `916,880 KiB`; all four curves and all assertions passed. The replay
  JSON SHA-256 is `4ee198db...` (timing fields differ from the committed
  `9bafff94...` run).
- Tool versions: Python `3.14.10`, NumPy `2.5.5`, python-flint `0.9.0`.
- Input SHA-256s recorded in JSON:
  - `artifacts/prime-field-formal-source/formal.tex` `ef3a31eb...`
  - `artifacts/prime-field-formal-source/check_formal.py` `39043baa...`
  - `scripts/s3_b_full_route.py` `61c7ce2f...`
  - `prototypes/formal_fseries_plane_contraction.py` `c56f0f58...`
- Output JSON SHA-256 on this run:
  `9bafff94e8a57233d128b650b82bdf80e2033c072db944c0331e1afe618e08b1`.
