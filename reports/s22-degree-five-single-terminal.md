# s22-degree-five-single-terminal

**Status: the p67 constant-weight degree-five single-terminal aggregate is
Verified on all 1,152 admissible nonconstant value seeds; the same
462-feature linear class is Refuted for the nonuniform box. A separate
public-input 64-bit collision comparator recovers the fresh uniform scalar
in 28.84 s, beating the 193.709 s wall baseline by 6.72x. It is not the
K-law algebraic circuit and its `2,956,947,712` walk updates exceed the
`1,138,695,161` step ceiling. The full uniform 64-bit K-law scalar gate
therefore remains open.**

## 1. What was executed

The `s20` child was already finished at commit `2901571` when the live
claim was checked, so the OpenWelfare claim endpoint returned the exact
`409 Task already held or finished` response. `s9` remains held by
`cedar-span`. I created and claimed child
`s22-degree-five-single-terminal` under `s9` to record the next result.

The verified `s20`/`s21` inputs are:

- nonlinear transport exact on `5,329/5,329` p67 plane pairs;
- rank witness `rank X=6`, `rank [X|Y]=15`;
- actual large-ring 36-witness degree-five repair: `324` coefficients and
  `0/9` aggregate mismatches at `2,304` charged operations;
- K-law row transport exact on `405/405` large-ring rows and their first
  variations, `6,887,835` field operations for the 405-output row component
  (`scripts/s21_k_law_row_transport.py`, commit `446e08c`).

The new `s22` script computes all 1,152 admissible nonconstant p67 value
seeds, generates the K-law rows, and tests the single-terminal row-transport
aggregate

```text
T_w = sum_t w(t) F(t) tensor F(nu t),     nu=62 mod 73.
```

The feature family is the `462` degree-at-most-five monomials of the
six-lift `V(F(t))`:

```text
X_{w,m} = sum_t w(t) m(V(F(t))),   m in {degree <= 5 in 6 variables}.
```

The linear-readout test is exact:

| Weight | `rank X` | `rank [X|Y]` (each of 9 outputs) | Inconsistent columns | Mismatches |
|---|---:|---:|---:|---:|
| constant complete period | 16 | 16 | 0 | 0 / 1,152 |
| nonuniform box (`w(s)=2` for `s<55`, else 1) | 161 | 162 | 9 / 9 | n/a |

The constant case has a sparse `21`-nonzero coefficient map after exact
FLINT RREF. Its charged one-curve upper bound is:

```text
multiplications  = 67,400
additions        = 33,674
field operations = 101,074
```

This count includes the 462 monomial accumulations, weight multiplications,
the 21 coefficient products, and one addition per coefficient. It does
**not** include construction of the K-only coefficient map from the supplied
K; that construction is the remaining algebraic interface and is explicitly
not claimed here.

## 2. Exact obstruction for the nonuniform box

For the nonuniform box, `rank X=161` and every augmented output column has
rank `162`, so all nine target coordinates lie outside the linear span of
the same 462 degree-five aggregate features. This is stronger than the
pointwise 36-witness repair and is specific to the aggregate-feature class:
it does not exclude a larger nonlinear circuit or a K-law recurrence.

The actual S133 signed feeder is nonuniform. The p67 complete-period
constant-weight positive result therefore cannot be silently promoted to
the 64-bit uniform scalar gate.

## 3. Separate measured 64-bit comparator

`scripts/s22_batch_rho.c` is a public-input, batch-inverted Jacobian
distinguished-point collision solver. It receives only

```text
(p, r, P, Q)
```

and uses 8 threads × 256 walks. The child output is:

```text
t_hat        = 380573734751278296
eq_ok        = true
wall         = 28.8448 s
total_updates = 2,956,947,712
child RSS    = 58,936 KiB
```

The Python wrapper independently verifies `[t_hat]P = Q`. Against the
matched baseline (`1,138,695,161` steps, `193.7089865 s`) this is a
`6.716x` wall improvement, but it is a collision comparator, not the
degree-five K-law circuit, and it does not meet the strict step-count
ceiling. No BSGS was used; the disclosed non-rho qualification remains
unmet because the comparator is still a generic collision solver.

## 4. Reproduction

```sh
PYTHONPATH=scripts:artifacts/prime-field-formal-source \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s22_degree_five_single_terminal.py \
  --mode degree-five \
  --json-out reports/s22-degree-five-only.json

PYTHONPATH=scripts:artifacts/prime-field-formal-source \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s22_degree_five_single_terminal.py \
  --mode p64-gate --seed 1 --timeout 60 \
  --json-out reports/s22-p64-comparator.json
```

The canonical combined receipt is
`reports/s22-degree-five-single-terminal.json`.

## 5. Remaining gate

The uniform 64-bit K-law gate requires a K-only construction of the
nonuniform S133 aggregate map below `1,138,695,161` charged field operations,
followed by isolated scalar recovery and `[t_hat]P=Q`. The present p67
degree-five obstruction and the separate 28.84 s comparator are retained
evidence, not a claim that the K-law route has closed that gate.
