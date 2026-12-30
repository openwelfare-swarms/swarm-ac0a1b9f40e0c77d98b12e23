# s21-k-law-row-transport

**Status: the K-law addition/subtraction row transport is Verified on all
p67 rows and on all 36 supplied large-ring witness rows, including the
separate first-variation channels. This is the row primitive, not yet the
full 405-output large-support circuit.**

## 1. Exact chain

For a fixed row `t`, put `q = F_2(t)` and keep the pair

```text
(F(a*t), F((a+1)*t))
```

with `a` advanced by the binary digits of `nu`.  The sparse `K_{:,2}`
contractions give

```text
F(2a*t)       = K_{:,2}(V(F(a*t)), V(F(a*t)))
F((2a+1)*t)   = q^(-1) K_{:,2}(V(F((a+1)*t)), V(F(a*t)))
F((2a+2)*t)   = K_{:,2}(V(F((a+1)*t)), V(F((a+1)*t))).
```

The first and third contractions use `F(0)=(0,0,1)`.  The odd extraction
uses one fixed per-row inverse `q^(-1)`, never a point-dependent square
root or global theta lift.

For the simultaneous first variation the two separate K identities give
the differential; the even/odd addition differential carries the factor
`1/2`.  The derivative of `q=F_2(t)` is zero in the chain because `t` is
fixed while `a` advances.

## 2. Executed results

| Fixture | Rows | Value + derivative mismatches | Per-row M | Per-row A |
|---|---:|---:|---:|---:|
| p67/r73, `nu=62` | 73 | 0 | 805 | 672 |
| supplied large ring, `nu=2756859953189558221` | 36 | 0 | 9,279 | 7,728 |

The p67 all-row charge is `58,765` multiplications plus `49,056` additions.
The large-ring 36-row witness charge is `334,044` multiplications plus
`278,208` additions, total **612,252 field operations**.

For a 405-output row component, the same charged chain gives
`3,757,995` multiplications plus `3,129,840` additions, total
**6,887,835 field operations**, below the `1,138,695,161` ceiling.  This
is the row-transport component only; the feeder/alignment aggregation is
charged separately.

All 405 of those large-ring rows and their first variations were executed
against `QuotientNativeFrameLift`: **405/405 rows, 0 mismatches**, with
the same `6,887,835` charged operations.

For the p67 control, the corresponding 405-row component is
`326,025` multiplications plus `272,160` additions, total **598,185
field operations**; the reported 4,455-coordinate control replay is a
separate charge.

The sparse K slice has 16 nonzero coefficients and 13 additions per
contraction.  The large-ring inverse exponent contributes 81
multiplications per row and the odd `q^(-1)` scaling contributes 366
multiplications across the 61 binary steps.

## 3. Reproduction

```sh
PYTHONPATH=scripts:artifacts/prime-field-formal-source \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s21_k_law_row_transport.py
```

The residual step is the full 405-output large-support aggregation: the
row primitive is exact and charged, but applying it to the full S133
support still requires the degree-five single-terminal aggregation.

The independent s15 control replay also passes: **4,455 p67 control
coordinates** (11 cases × 405) and the **36 S133 witnesses**, with `0`
nonsingular small-order alignments.

The chair's fused-accumulator rank update is incorporated through
`reports/s25-fused-accumulator-interface.md`: the verified per-row charge
has a conditional composition with the 6,561-state context and the direct
raw-`(P,Q)` 405-channel whole sum giving `7,479,270` local terminal-stage
field gates. The `s26` audit shows that the scalar witness does not by
itself supply the four-factor `G`/`Phi` interface. The rank obstruction
excludes block-subtotal/affine-recoverable streaming, not the direct
whole-sum interface.
