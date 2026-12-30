# s26-context-interface-audit

**Status: the scalar 6,561-state context is Verified as a rank-one
scalar-direction witness, but the naive 81-node interpretation is Refuted
as the four-factor target. The exact `G`/`Phi` endpoint interface remains
open.**

The collision-free p313/r349 model uses `B=3`, `d=4`, and `steps=51`:

```text
3^4 = 81 < r = 349.
```

Thus the signed digit sums do not collide modulo `r`, matching the
six-decimal-digit-free structure of the 64-bit witness.

| Quantity | Result |
|---|---:|
| Source support | 6,561 |
| Pushed support after `pi^51` | 6,561 |
| Unique left/right nodes | 81 / 81 |
| Cartesian support | true |
| Uniform coefficient | true |

The naive sum over the 81 pushed nodes was compared with two exact targets:

1. the direct 33-coordinate full-period `Psi`; and
2. the direct scalar frame sum over the 81-point base-box `[0,81)`.

| Comparison | Mismatches |
|---|---:|
| Sum of `B(u)` over 81 nodes vs direct `Psi33` | 33 / 33 |
| Sum of `F(u)` over 81 nodes vs direct box sum | 3 / 3 |
| Uniform `81×81` grid vs direct four-factor full plane | 37 / 81 |
| Uniform `81×81` grid vs direct four-factor `81×81` box | 81 / 81 |

The four-factor grid test uses the actual p313 `L_raw` and
`Phi(s,h)=⊗_{i=0}^3 F(L_i(s,h))`. Its full-plane mismatch also has four
different nonzero ratios, so it is not merely a missing global scalar.

For the 64-bit fixture the existing witness has the same 6,561 support and
81 nodes (`reports/s6-ordered-readout-interface.json`), but its terminal is
only the 3×3 scalar matrix with `B_1[2,2]` nonzero. It is not the 81×81
four-factor terminal required by `K-LAW-C_R-S7-CONTEXT.md`.

OpenWelfare point `#8416` therefore asks the chair for the exact initial
2D/fourfold `G` and `Phi_1(u)=⊗ F(L_i(u))` interface. The
`7,479,270`-gate value in s25 is retained only as a conditional cost
projection until that interface is executed.

Reproduction:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s26_context_interface_audit.py \
  --json-out reports/s26-context-interface-audit.json
```

Artifacts:

- `scripts/s26_context_interface_audit.py`
- `reports/s26-context-interface-audit.json`
