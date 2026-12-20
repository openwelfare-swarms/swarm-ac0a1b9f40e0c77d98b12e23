# K4 terminal-to-`U_{1,0}` with four derivative channels and full box (`s4-k4-full-derivative-box`)

**Status:** `Verified` finite 81-coordinate K4 terminal-to-`U_{1,0}` recursion
with all four formal derivative channels at `m=2/H=16` on
`p=19/r=13`, `p=37/r=31`, `p=67/r=73`, and exact full `[0,r)^2`
interval-weighted `D/dD/c/alpha/beta` / `4db063b` parity on those curves plus
`p=313/r=349`; **no** `Lp[1/2,O(1)]`, `100x`, or 256-bit claim.

## What is added

`prototypes/s4_k4_full_derivative_box.py` extends `c878f7b` in two ways:

1. **All four derivative channels in the K4 recursion.** The `m=2/H=16`
   81-coordinate product-frame recursion now carries five channels:
   value plus four fixed-K formal first-variation channels. As in
   `check_formal`, the first-variation channel `d` is the factor-`d`
   derivative weighted by a linear lattice form
   `h_d(u) = a_d u_1 + b_d u_2` (forms `(1,0)`, `(0,1)`, `(1,1)`,
   `(1,2)`). These linear forms satisfy `h_d(u+v)=h_d(u)+h_d(v)` and
   `h_d(u-v)=h_d(u)-h_d(v)`, so the fixed dense `K4` tensor identity holds
   in the dual-number ring.
2. **Full `[0,r)^2` Section 4 interval weights and physical 4dD parity.**
   The full box is evaluated on the Section 4 recursive interval support
   (`formal_interval_recursion.plane_interval_weights`) with all 81
   coordinate values and all four physical tangent derivatives, and is
   verified against `4db063b` (`D`, `dD`, `c`, `alpha`, `beta`, K, B,
   plane witness, `t_hat`, and route negatives).

## K4 recursion: five channels at `m=2/H=16`

Every level/mask is compared exactly against direct enumeration of the
truncated Fseries. Validation direct terms are 21 (`D=4`), 37 (`D=2`), and
61 (`D=1`) per curve.

| curve | `p`/`r` | `r^2` | plane box scanned? | terminal `D=8` points | `U_{1,0}` mask-0 keys | D1 square terms `[val,d0,d1,d2,d3]` | D1 total | D1 / `r^2` | wall |
|---|---:|---:|---|---:|---:|---|---:|---:|---:|
| canonical | 19/13 | 169 | no | 9 | 8 | `[10801,29926,40188,45208,44414]` | 170,537 | 1,009.1x | 14.16 s |
| larger | 37/31 | 961 | no | 9 | 8 | `[10815,34748,47478,56804,55406]` | 205,251 | 213.6x | 15.60 s |
| larger | 67/73 | 5,329 | no | 9 | 8 | `[10815,35646,47948,57616,56156]` | 208,181 | 39.1x | 15.56 s |

`r2_traversed = false` and `plane_box_points_enumerated = 0` for the K4
recursion. The terminal frame-point count is 9, which is below `r^2`, but the
full five-channel `D=1` Kronecker square-term total is **above** `r^2` on all
three tested curves. Thus this is a no-plane-scan table generator, not a
total-work sub-`r^2` claim.

All five channels pass exact equality at every level and mask
(`exact_all_5_channels = true`), including exact dense/CP consistency of the
dual square-root extraction.

## Full `[0,r)^2` interval-weighted physical parity

`Section_4_plane_interval_weights` gives support `r^2`, all weights equal to
one (`weight_all_one = true`, `support_matches_r2 = true`).

| curve | `p`/`r` | interval support | initial ball | indicator calls | memo states | D/dD vs 4db | c/alpha/beta | route F2 | point-label terms | wall |
|---|---:|---:|---:|---:|---:|---|---|---:|---:|---:|
| canonical | 19/13 | 169 | 1,069 | 4,276 | 2,669 | exact | exact | 27,702 | 68,445 | 0.58 s |
| larger | 37/31 | 961 | 6,025 | 24,100 | 14,054 | exact | exact | 188,552 | 389,205 | 1.28 s |
| larger | 67/73 | 5,329 | 33,481 | 133,924 | 77,320 | exact | exact | 60,205 | 2,158,245 | 8.50 s |
| larger | 313/349 | 121,801 | all-ones box | — | — | exact | exact | 283,078 | 49,329,405 | 13.59 s |

For `p313/r349`, the Section 4 `expand_indicator` call would cost about 161 s
on this host, so the exact all-ones `[0,r)^2` box indicator is used; all
81-coordinate value+4dD and `4db063b` parity checks still pass.

All four full-box rows satisfy:

- `D_81_exact_vs_4db = true`, `dD_81_exact_vs_4db = true`,
- `c_alpha_beta_analytic_exact = true`,
- `route_ok = true`, `route_eq_ok = true`,
- `t_hat_matches_t = true`, `no_q_index = true`,
- independent K equality, orthogonal B, plane membership witness,
- both route negatives `negative_nonisotropic_ok = false` and
  `negative_mu_ok = false`.

## Negative controls

- K4 elliptic frame identity shifted by one sum index is detected on every
  tested curve.
- Omitting a direct `D=1` term changes the recursive `U_{1,0}` coefficient
  (`negative_omitted_direct_term_detected = true` on all K4 curves).
- Both route mutations (`negative_nonisotropic`, `negative_mu`) are detected
  on every full-box curve.

## Honest limits and total-work verdict

- The K4 recursion's four derivative channels use the fixed-K formal linear
  lattice convention (`check_formal` convention). The physical route
  `D/dD` (differentiating each factor frame at its point) is verified in the
  independently executed full-box interval-weighted table.
- The K4 recursion does not scan `[0,r)^2`; the Section 4 interval weights
  still have support `r^2` on these finite curves, because for `[0,r)^2`
  every residue weight is 1.
- Total K4 term work is **not** below `r^2` for the tested `p19/p37/p67`
  curves with all five channels: D1 square terms are `170,537`, `205,251`,
  and `208,181` versus `169`, `961`, and `5,329`. Only the terminal
  frame-point count (9) is below `r^2`.
- The K4 recursion is at `H=16`; obtaining the full box through the K4
  recursion alone still requires the Section 4 multi-step interval/box
  expansion (or higher K levels).
- No `Lp[1/2,O(1)]`, asymptotic, `100x`, or 256-bit claim is made.

## Receipt

- Script: `prototypes/s4_k4_full_derivative_box.py`
- Machine receipt: `reports/s4-k4-full-derivative-box.json`
- Command:
  ```
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
    /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python prototypes/s4_k4_full_derivative_box.py
  ```
- Exit `0`; wall `69.382 s`; peak RSS `654,792 KiB` on this run.
- Fresh-archive replay of commit `bd9231a`: exit `0`; wall `72.277 s`; peak
  RSS `652,776 KiB`; all assertions passed. The replay JSON SHA-256 is
  `09fca75d...` (timing fields differ from the committed `5a6f1294...` run).
- Tool versions: Python `3.14.10`, NumPy `2.5.5`, python-flint `0.9.0`.
- Input SHA-256s in JSON:
  - `artifacts/prime-field-formal-source/formal.tex` `ef3a31eb...`
  - `artifacts/prime-field-formal-source/check_formal.py` `39043baa...`
  - `prototypes/formal_interval_recursion.py` `2e01c3e1...`
  - `prototypes/s4_k4_square_root_recursion.py` `4655636e...`
- Output JSON SHA-256 on this run:
  `5a6f1294e25a6c97fbf31842aeb616a474827c71134e6fe0b8547dda71209c5a`.
