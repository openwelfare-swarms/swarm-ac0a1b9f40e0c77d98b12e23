# s2-asymptotic-ledger: Section 3 and Fcost/Fvol audit

**Status:** `Verified` for the finite arithmetic/group-index checks in this memo;
`Supported, not verified` for the draft's asymptotic cost and modular-form route.

## 1. Section 3 modular-form rationale

The draft uses `N_0=4b^2`, `|D|=(2b^2)^d`, `h=d/2`, and claims:
- `u=12 N_0 |D| = 48 b^2 (2b^2)^d`; `F_0^u` has weight
  `h u = 6 d N_0 |D|` on `Gamma_1(N_0)`;
- index `I_0 <= N_0^2` (bottom-row count modulo `N_0`);
- standard cutoff `H_b = floor(d N_0^2/24) = floor((2/3)d b^4)`.

The cutoff arithmetic is exact: `s_0 = h u I_0/12 = h N_0 |D| I_0`
and `u(H_b+1)>s_0` reduces to `H_b+1 > h I_0/12`, which holds since
`h I_0/12 <= H_b` when `I_0 <= N_0^2`. Script checks `b=2..30`,
`d in {2,4,6,8}` confirm this exactly.

For the optional cutoff `H_b' = floor(d b^3/4)`, the draft uses
`Gamma_0(4b^2) cap Gamma_1(b)` and claims
`4b^2 prod_{p|4b^2}(1+1/p) phi(b) <= 6 b^3`.
Exact finite group counts (`SL_2(Z/N)` size and bottom-row constraints)
give equal index for `b=2..10`: `24, 144, 192, 720, 576, 2016, 1536,
3888, 2880`; the displayed RHS inequality holds for every `b=2..100`.
This verifies the combinatorial index arithmetic, not the modular-form
transformation law or the Deligne–Rapoport valuation theorem.

**Unproved/external hypotheses:** (i) determinant exponent
`u=12N_0|D|` and the scalar character computation; (ii) Deligne–Rapoport
VII Cor. 3.12 valuation invariance cited via Zywina Prop. 4.4; (iii) the
level-one basis/order-at-infinity contradiction step; (iv) the cited
Zywina URL returned HTTP 404 on 2026-12-18. These remain
**Supported, not verified**; no independent proof or Lean/Mathlib replay.

## 2. Fcost and Fvol

`Fcost` is a bit-operation bound
`2^{O(m)} (1+H+V+I)^{O_a(1)}` (formal.tex eq. `Fcost`). It assumes:
fixed/bounded `m` (in the outer application `m=1+d(l+1)`), fixed
number of square-zero parameters, polynomial evaluation cost in `I+m`,
residue weights and input bounds supplied within the same cost, and
ordinary dense arithmetic. It does not state explicit constants for
`C`, `H`, `V`, `I`, or the exponent `O_a(1)`. Therefore no concrete
asymptotic constant can be claimed from this draft.

`Fvol` is `V <= (m d+1)^{O(l+1)}(B+1)^{O(1)}` with
`w_i=(M_0'/M_i)^2`, `H=4md(M_0')^2`, and nonintegral-mask support
`|2z_i| <= sqrt(5md) M_i`. Its explicit constants for the `O(l+1)` and
`O(1)` terms, and the `R_j`/Laurent-variable bounds, are not supplied;
the `C^b V` enlargement bound is only shown abstractly via
`C^b <= V^{log_3 C}`.

### Explicit a=81 baseline (concrete, not asymptotic)

With `a=81`, `b_D=binom(D+80,80)` and `b_{2D}=binom(2D+80,80)`:
- dense linear system for `V_{2D}\\otimes V_{2D}`: `b_{2D}^2 = O(D^160)` unknowns;
- full tensor map `K_D` dimensions: `b_{2D}^2 b_D^2 = O(D^320)`;
- greedy top-`Y` Laurent elimination: `b_D b_{2D}^2 = O(D^240)` multiplications.

Exact small-`D` values are in `reports/s2-asymptotic-ledger.json`
(e.g. `D=1: b_D=81, b_2D=3321, b_2D^2=11,029,041, K_D entries=72,384,563,361`;
`D=4: b_D=1,929,501, b_2D=64,276,915,527`). These are concrete counts,
not the draft's hidden `O_a(1)` exponent.

## 3. Tool/blocker ledger

- Installed: Python 3.14.10, python-flint 0.9.0, SymPy 1.14.0,
  Z3 5.5.0, SageMath 10.10 CLI, Lean 4.37.0 CLI.
- Missing for formal second-kernel replay: Mathlib4, `nanoda_lib`,
  `lean4export`, `lean4checker`.
- External proof blocker: Deligne–Rapoport VII Cor. 3.12 (cited but not
  independently proved/formalized) and Zywina URL HTTP 404.

## 4. Receipt

Script: `scripts/asymptotic_ledger.py`; machine receipt:
`reports/s2-asymptotic-ledger.json`; seed `20261218`; input SHA-256s in JSON.
Run command (single thread):

```
OMP_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/asymptotic_ledger.py
```

Finite checks passed with exit 0; wall `0.351 s`, peak RSS `409,868 KiB`.
