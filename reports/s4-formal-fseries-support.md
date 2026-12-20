# S4 formal Fseries / tensor-doubling support (`s4-formal-fseries-support`)

**Status:** `Verified` finite exact Fseries/tensor-doubling table parity and
support reduction on elliptic frame balls (`m=2`, cutoffs `H=20,40`), exact
`4db063b` route parity on 4 curves including new larger `p=313/r=349`, and
exact Section 4.2 terminal-support counts on the `W_j` ladder; **no**
`Lp[1/2,O(1)]`, `100x`, or 256-bit claim.

## What is instantiated

`prototypes/formal_fseries_support.py`:

1. **Fseries / tensor-doubling (`formal.tex` Section 2 Fseries/Fdouble):**
   runs the exact `check_formal` Fdouble recursion with `m=2` variables,
   weights `(1,1)`, phase `2`, linear form `(2,3)`, shifts `(4,1)`, cutoffs
   `H=20` and `H=40`. Every level compares the full vector table `(T,Y)` with
   direct lattice enumeration; both T and Y marks are retained through the
   square-root/recursion step.
2. **Support counts:** counts nonzero `(T,Y)` keys in final `U_{1,0}` against
   explicit lattice points in the initial ball (`4(x1^2+x2^2)<=H`).
3. **Section 4.2 terminal support:** computes the exact number of nonnegative
   terminal lattice points `v` in `||v||^2<=d W_l^2` from the exact `W_j`
   ladder (`W_0=2B`, `b=ceil(W^(1/3))`, `W'=ceil(5W^(2/3))`) and compares
   with direct `r^2`.
4. **4db063b route parity:** exact `D/dD`, K, B, plane witness, `t_hat`,
   no-`q_index`, and both route negative controls on canonical `p=19/r=13`
   plus larger `p=37/r=31`, `p=67/r=73`, and new `p=313/r=349`.

## Fseries exact support reduction

| curve | `m` | cutoff `H` | table `(T,Y)` keys | direct ball points | reduction | cancelled minima |
|---|---:|---:|---:|---:|---:|---:|
| `p=19/r=13` | 2 | 20 | 12 | 21 | 1.750x | 0 |
| `p=19/r=13` | 2 | 40 | 21 | 37 | 1.762x | 0 |
| `p=313/r=349` | 2 | 20 | 12 | 21 | 1.750x | 0 |
| `p=313/r=349` | 2 | 40 | 21 | 37 | 1.762x | 0 |

All four Fseries runs satisfy exact `set(tab)==set(expected)` and
`np.array_equal(tab[k], expected[k])` at every level and mask.

## Section 4.2 terminal support vs `r^2`

| curve | `r` | `l` | `W_l` | terminal nonnegative points | `r^2` | `r^2 / terminal` |
|---|---:|---:|---:|---:|---:|---:|
| `p=19/r=13` | 13 | 4 | 93 | 13,716 | 169 | 0.012x |
| `p=37/r=31` | 31 | 5 | 115 | 20,940 | 961 | 0.046x |
| `p=67/r=73` | 73 | 6 | 128 | 25,907 | 5,329 | 0.206x |
| `p=313/r=283` | 283 | 6 | 144 | 32,771 | 80,089 | **2.444x smaller** |
| `p=313/r=349` | 349 | 6 | 147 | 34,146 | 121,801 | **3.567x smaller** |
| `p=1033/r=1087` | 1087 | 7 | 149 | 35,080 | 1,181,569 | **33.682x smaller** |
| `p=16477/r=16693` | 16693 | 7 | 174 | 47,803 | 278,656,249 | **5,829x smaller** |

Thus the larger-`r` regime (`r >= 283`) has terminal support strictly below
`r^2`; for `r=1087` it is 33.7x smaller and for `r=16693` it is 5,829x
smaller. This is a support-count result for the Section 4.2 terminal ball, not
yet an executed full 81-coordinate plane-sum Fseries replacement.

## Exact 4db063b route parity

| curve | `p` / `r` | `t_hat` | route F2 total | route ok/eq | `D/dD` vs 4db | negatives |
|---|---|---:|---:|---|---|---|
| canonical | 19 / 13 | 7 | 27,702 | both true | exact | both `ok=false` |
| larger | 37 / 31 | 12 | 188,552 | both true | exact | both `ok=false` |
| larger | 67 / 73 | 3 | 60,205 | both true | exact | both `ok=false` |
| larger | 313 / 349 | 17 | 283,078 | both true | exact | both `ok=false` |

All four also satisfy `K_exact_independent=true`, `B_orthogonal=true`,
`plane_or_witness=true`, `t_hat_matches_t=true`, and `no_q_index=true`.

## Honest limits and hidden exponents

- The Fseries prototype instantiates complete vector `(T,Y)` tensor-doubling
  tables on `m=2` elliptic frame balls at small cutoffs (`H=20,40`); it does
  **not** instantiate the full 81-coordinate plane box sum with all Section 4.2
  quadratic marks and diagonal weights together.
- The terminal support counts (`32,771` at `r=283`; `35,080` at `r=1087`) are
  exact Section 4.2 counts but are not yet contracted into an executed
  sub-`r^2` plane-sum algorithm; table-support `V`, `Fcost`, `O_a(1)`, and
  `O(l+1)` constants remain hidden.
- `m=1+d(l+1)` and `d=O(sqrt(n/log n))`, `l=O(log n)` remain explicit; no
  `L_p[1/2,O(1)]` theorem is claimed from finite tests.
- No 100x, sub-`sqrt r`, asymptotic, or 256-bit claim.

## Receipt

- Script: `prototypes/formal_fseries_support.py`
- Machine receipt: `reports/s4-formal-fseries-support.json`
- Command:
  ```
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
    /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python prototypes/formal_fseries_support.py
  ```
- Exit `0`; wall `30.80 s`; peak RSS `1,212,520 KiB` on this run.
- Input SHA-256s in JSON (`formal.tex`, `check_formal.py`,
  `s3_b_full_route.py`, `src/box_residue.py`,
  `prototypes/formal_interval_recursion.py`).
