# S4 formal theta / interval engine (`s4-formal-engine-integration`)

**Status:** `Verified` finite exact executable bridge from `formal.tex`'s
theta-doubling / interval residue construction to the accepted `4db063b`
full comparator on `p=19/r=13`, `p=37/r=31`, and `p=67/r=73`; **no** 100x,
asymptotic, sub-`sqrt r`, or 256-bit claim. The executable engine still
enumerates the `r^2` plane points; its role is exact parity and explicit
accounting, not a subquadratic implementation.

## What the engine executes

`prototypes/formal_theta_interval_engine.py`:

1. **Formal theta doubling:** invokes the pinned `check_formal.py` `Fdouble`
   recursion (frames `C,dC`, biquadratic tensor `K`, direct enumeration and
   support comparison) for the canonical `p=19/r=13` and larger
   `p=37/r=31`, `p=67/r=73` fixtures:
   - `p=19/r=13`: `D=4`, `coefficient vectors=324`,
     `vanishing unmarked minima=0`;
   - `p=37/r=31`: `D=4`, `coefficient vectors=219`,
     `vanishing unmarked minima=1`;
   - `p=67/r=73`: `D=2`, `coefficient vectors=55`,
     `vanishing unmarked minima=0`.
2. **Interval residue weights (`formal.tex` Section 4, Fweights):** solves
   exactly for `c_0..c_H` with `sum_j c_j a_j(z)=1` for all `(Z/bZ)^2`
   residues (`b=3`, `H=108`); verifies every residue identity
   (`residue_nonzero_c=3`, all class weights `=1`).
3. **Residue-expansion summation path:** computes each of the three formal
   plane-label sums `(c, alpha, beta)` by grouping all `r^2` plane points by
   residue class with exact `c_R` weights, then constructs `D/dD` from
   `analytic_dl` and compares against the `4db063b` route.
4. **Comparator checks:** independent `K` (`fast_k`), orthogonal norm-`r`
   `B`, plane membership witness, `t_hat` (`[t_hat]P=Q`), `D/dD`, and both
   negative controls (`negative_nonisotropic`, `negative_mu`).

## Exact parity results

| curve | `r` / bits | `r^2` plane points | formal theta vectors | route F2 total | `D/dD` vs 4db | K/B/plane/`t_hat` | negatives |
|---|---:|---:|---:|---:|---|---|---|
| `p=19/r=13` | 13 / 4 | 169 | 324 at D=4 | 27,702 | **exact** | all **exact** | both `ok=false` |
| `p=37/r=31` | 31 / 5 | 961 | 219 at D=4 | 188,552 | **exact** | all **exact** | both `ok=false` |
| `p=67/r=73` | 73 / 7 | 5,329 | 55 at D=2 | 60,205 | **exact** | all **exact** | both `ok=false` |

For all three curves: `label_formal_vs_direct=true`, `D_dD_formal_vs_4db=true`,
`K_exact_independent=true`, `B_orthogonal=true`, `plane_or_witness=true`,
`t_hat_matches_t=true`, and `no_q_index=true` for the comparator route.

The negative controls are deliberately broken (non-isotropic plane
perturbation and `mu`/derivative scaling); both return `ok=false`, while the
positive parity flags remain exact.

## Operation / support counts and hidden exponents

- **Formal theta validation:** `check_formal.py` small formal tables:
  `324/219/55` coefficient vectors at levels `D=4/4/2`, direct support
  equality asserted at every level.
- **Interval residue weights:** `b=3`, `H_b=108`, `c_0,c_1,c_2=1`,
  `residue_nonzero_c=3`; each residue class has weight one and the identity
  is verified for all 9 classes. The executable interval path currently
  sums `r^2` points using this exact residue grouping:
  `169`, `961`, `5,329` plane points respectively.
- **Route F2 counts** are exact adapter counts (`27,702` canonical; larger
  curves `188,552` and `60,205`), including the accepted `4db063b` batched
  label/E3/K path. `Theta(r^2)` plane/label work, `O(r)` public P table,
  and fixed-dimension HNF/LLL remain; no subquadratic reduction is claimed.
- **Consistency with `L_p[1/2,O(1)]`:** the finite engine verifies the
  formal identities and exact outputs required by the draft, but the formal
  theorem's high-dimensional interval recursion (`O(d log log B)` variables,
  `Fcost`/`Fvol` constants) is not instantiated here and no exponent is
  claimed. The observed `r^2` growth is consistent with the current
  explicit route, not evidence for the paper's asymptotic theorem.

## Limits

Finite curves only (`r<=73` in this validation; `4db063b` itself reaches
`r=1087/11 bits`); no `100x`, sub-`sqrt r`, asymptotic, or `256-bit` claim.
Exact arithmetic is Python arbitrary precision with guarded NumPy only in
the comparator; wall/RSS vary by host. No upstream push.
