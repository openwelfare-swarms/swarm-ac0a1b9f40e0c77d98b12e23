# s25-fused-accumulator-interface

**Status: the direct raw `(P,Q)` whole-sum interface is Verified on the
actual p67 S133 weight over all 405 value and first-variation coordinates.
The chair's fused-accumulator rank obstruction is replayed. A conditional
64-bit positive-stack projection gives 7,479,270 field gates for the local
terminal stage, below the 1,138,695,161 ceiling. The exact four-factor
64-bit `G`/`Phi` state-to-output projection is not yet verified (s26). This
is not a public-input scalar recovery.**

## 1. Exact interface

For the actual four raw forms `L0,L1,L2,L3`, define at every occupied
residue pair `(s,h)`

```text
P = F(L0) tensor F(L3),
Q = F(L1) tensor F(L2).
```

The five 81-coordinate output channels are the weighted whole sums

```text
value: sum G P tensor Q
           sum G (dP0) tensor Q
           sum G P tensor (dQ1)
           sum G P tensor (dQ2)
           sum G (dP3) tensor Q
```

where `dP0,dP3,dQ1,dQ2` denote the indicated separate first variations.
The coordinate order is `(L3,L2,L1,L0)`, followed by the five channels.
The value channel is quadratic in `(P,Q)`; each variation channel is one
separate bilinear derivative pair.

The interface returns 81 scalar pair moments per channel. It does not
return transported rows, corrected pairs, point contributions or block
subtotals.

## 2. Actual p67 verification and full local charge

The circuit was executed with the actual p67/r73 S133 weight `G` from
`reports/s23-actual-s133-weight-matrix.json` (`5,255 / 5,329` nonzero
entries). It was compared independently with:

1. direct four-factor enumeration of all 405 coordinates; and
2. the advisor's verified coupled fused contraction
   `contract(seed, weight)`.

| Check | Result |
|---|---:|
| Coordinates | 405 |
| Nonzero weights used | 5,255 |
| Raw `(P,Q)` vs direct enumeration | 0 mismatches |
| Raw `(P,Q)` vs fused contraction | 0 mismatches |

Each occupied point uses

```text
scaling one side of the five channels                 6 M
six 3x3 outer products (P,Q,dP0,dP3,dQ1,dQ2)         54 M
405 paired moment products                           405 M
405 accumulations                                    405 A
```

so the exact raw-pair charge is `465 M + 405 A = 870` field gates per
nonzero point. On the actual support this is `2,443,575 M + 2,128,275 A`.

The complete local ledger starts from the six seed coordinates, constructs
the literals and generates the 73 value/derivative rows:

| Stage | Multiplications | Additions/subtractions |
|---|---:|---:|
| Literal pool | 0 | 65 |
| K-law row generation | 6,977 | 2,844 |
| Raw `(P,Q)` whole-sum aggregation | 2,443,575 | 2,128,275 |
| **Total** | **2,450,552** | **2,131,184** |

The total is **4,581,736 field gates** for all 405 coordinates.

## 3. Chair's accumulator-rank update

`artifacts/advisor-context/s15-fused-accumulator-rank/s15-fused-accumulator-rank.zip`
has SHA-256 `522048974be9441724935b33b05ced7318a02abc04ce5c46ad83088e36b51f1a`.
Its clean verifier was replayed with `python3 -I -B -S check.py`.

| Quantity | Verified value |
|---|---:|
| Subspace rank | `19,213,244,755,013,745` |
| Floor at update size `2^21` | `1,393,815,180` |
| Floor at `2,567,010` | `1,138,695,326` |
| Floor at `2,567,011` | `1,138,694,883` |
| Minimum passing support | `2,567,011` |

The update-size-`2^21` floor already exceeds the ceiling
`1,138,695,161`. This excludes affine-recoverable streaming and
block-subtotal accumulator interfaces with that update basis. It does not
exclude the direct raw `(P,Q)` whole-sum interface in Section 1, which has
no block-subtotal outputs and must not be implemented as an
affine-recoverable per-block stream.

## 4. Conditional composition with the verified positive 64-bit stack

The existing scalar-direction witness has support `s = 6,561` residue pairs
and `81` unique frame evaluations
(`reports/s6-ordered-readout-interface.json`). The cost below is conditional
on supplying the exact four-factor `G`/`Phi` projection at those states.
The s21 large-ring row charge is `9,279 M + 7,728 A` per row, so the 81
frame rows cost

```text
81 * 9,279 = 751,599 M
81 * 7,728 = 625,968 A
total       = 1,377,567 field gates.
```

The ordered terminal contraction is the previously verified `393,633`
field gates. Replacing the terminal aggregation by the direct raw
`(P,Q)` 405-channel whole sum at `s = 6,561` costs

```text
6,561 * 465 = 3,050,865 M
6,561 * 405 = 2,657,205 A
total       = 5,708,070 field gates.
```

| Local terminal stage | Field gates |
|---|---:|
| 81 frame rows | 1,377,567 |
| Ordered terminal contraction | 393,633 |
| Raw `(P,Q)` 405-channel aggregate | 5,708,070 |
| **Total** | **7,479,270** |

This is below the signed-selector ceiling `1,138,695,161` by
`1,131,215,891` gates.

The s26 audit shows that the 81-node collision-free terminal is not itself
a quadrature for the four-factor `Psi` or for the direct 81-entry box sum:
`reports/s26-context-interface-audit.md`. Therefore these 7,479,270 gates
are a conditional terminal-stage projection, not an executed end-to-end
64-bit circuit.

The positive stack remains the upstream source of:

- `c_R` cancellation over all 2,300 folded classes and the signed feeder;
- the nonlinear 33-coordinate K-law recurrence;
- the exact `O(log r)` value/derivative lift (`870d694`);
- the ordered state and one-column readout interface (`154b786`);
- the `3r^2 -> 6r` three-label factorization (`e7b8f4a`) on the
  `Q=P, r=1 mod 4` branch; and
- the weighted mask/WHT transform (`585530b`).

Those upstream stages are reused rather than rebuilt or recharged in this
local terminal ledger. No end-to-end uniform 64-bit scalar recovery is
claimed here.

## 5. Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s25_fused_accumulator_interface.py \
  --json-out reports/s25-fused-accumulator-interface.json
```

Artifacts:

- `scripts/s25_fused_accumulator_interface.py`
- `reports/s25-fused-accumulator-interface.json`
- `artifacts/advisor-context/s15-fused-accumulator-rank/`
