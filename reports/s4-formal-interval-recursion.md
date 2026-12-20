# S4 formal interval recursion (`s4-formal-interval-recursion`)

**Status:** `Verified` finite exact Section 4 interval/sign expansion parity with
`4db063b` on canonical `p=19/r=13` plus larger `p=37/r=31`, `p=67/r=73`; **no**
asymptotic, `Lp[1/2,O(1)]`, `100x`, or 256-bit claim.

## What changed

`prototypes/formal_interval_recursion.py` replaces the explicit flat `r^2`
label double-loop with an exact implementation of the `formal.tex` Section 4
short-box recursion:

1. **Shrinking signs:** `prod_i H(y_i)` is expanded through the recursive
   `J`/`K` subset identity using `expand_indicator` from `src/box_residue.py`,
   with `W_0=2B`, `b_j=ceil(W_j^(1/3))`, `W_{j+1}=ceil(5 W_j^(2/3))`, and the
   Section 4 `l=O(1+log log(B+3))` termination ladder.
2. **Residue weights:** exact `c_R` solve for both cutoffs
   (`H_b=floor(d(4b^2)^2/24)` and tight `floor(d b^3/4)`) with the defining
   identity `sum_R c_R a_R(z)=1` verified over all residue classes.
3. **One diagonal bound / common weights:** Section 4.2 Eq. (`Fnorm`)
   `w_i=(M_0'/M_i)^2`, `H=4*m*d*(M_0')^2` with `m=1+d(l+1)`, plus the
   half-lattice support bound `|2z_i| <= sqrt(5*m*d) M_i` smoke check.
4. **Plane label sums:** the three formal plane-label sums `(c, alpha, beta)`
   are evaluated on the recursive Section 4 support, then `D/dD` is built by
   `analytic_dl` and compared exactly with `4db063b`'s `_scalable_route`.

## Exact finite results

| curve | `r` / bits | `l` | `W_l` | initial ball | indicator states | recursive support | route F2 | label F2 interval/direct (ratio) | all exact flags |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `p=19/r=13` | 13 / 4 | 4 | 93 | 1,069 | 2,669 | 169 / 169 | 27,702 | 2,925 / 13,182 (4.507x) | yes |
| `p=37/r=31` | 31 / 5 | 5 | 115 | 6,025 | 14,054 | 961 / 961 | 188,552 | 15,345 / 74,958 (4.885x) | yes |
| `p=67/r=73` | 73 / 7 | 6 | 128 | 33,481 | 77,320 | 5,329 / 5,329 | 60,205 | 82,125 / 415,662 (5.061x) | yes |

All three curves satisfy `label_interval_vs_direct=true`,
`D_dD_formal_vs_4db=true`, `K_exact_independent=true`, `B_orthogonal=true`,
`plane_or_witness=true`, `t_hat_matches_t=true`, and both route negative
controls (`negative_nonisotropic`, `negative_mu`) return `ok=false`. The
deliberate residue mutation (keeping only `c_0`, dropping other `c_R`) changes
the label sums (`negative_residue_mismatch=true`), so the control is
non-vacuous.

The exact Section 4.2 diagonal nodes are:
- `p=19/r=13`: `m=11`, `M_0'=128`, `H=1,441,792`;
- `p=37/r=31`: `m=13`, `M_0'=128`, `H=1,703,936`;
- `p=67/r=73`: `m=15`, `M_0'=256`, `H=7,864,320`.

## Support scaling and honest limit

The recursive Section 4 box weight has nonzero support equal to the whole finite
box (`169`, `961`, `5,329`, all weights = 1 mod `p`), because on these tiny
curves `r` is already smaller than the final `W_l` ladder. What is removed is
the flat `for h in range(r): for j in range(r)` label loop in the prototype:
label evaluation now consumes the recursive support and reuses the `O(r)` frame
table, yielding an exact `~4.5-5.1x` F2 reduction for the three label sums
(`2,925` vs `13,182` etc.). The `Fseries` tensor-doubling step that actually
reduces the support asymptotically is **not** yet instantiated here.

Hidden exponents remain explicit: `m=1+d(l+1)`, `d=O(sqrt(n/log n))`,
`l=O(log n)`, `W_l=O(1)`, and `Fcost/Fvol` still contain unspecified
`O_a(1)`/`O(l+1)` constants. No sub-`sqrt r`, `100x`, or 256-bit claim is made.

## Receipt

- Script: `prototypes/formal_interval_recursion.py`
- Machine receipt: `reports/s4-formal-interval-recursion.json`
- Command:
  ```
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
    /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python prototypes/formal_interval_recursion.py
  ```
- Exit `0`; wall `11.45 s`; peak RSS `422,440 KiB` (this host/run).
- Input SHA-256s recorded in JSON (`formal.tex`, `check_formal.py`,
  `s3_b_full_route.py`, `src/box_residue.py`,
  `formal_theta_interval_engine.py`).
