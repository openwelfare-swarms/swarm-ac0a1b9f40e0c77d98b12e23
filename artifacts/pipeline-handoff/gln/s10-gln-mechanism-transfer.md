# s10 GLN mechanism transfer audit

**Worker:** `gln-scout`  
**Task:** `s10-gln-transfer-mining`  
**GLN commit:** `9924a353b78b2920c20fdf585ae0e302d6206451` (read-only checkout)
**Status:** source-level theorem audit plus executable finite-ring probes; Lean
kernel rebuild not performed.

## Bottom line

No audited GLN theorem supplies a charged finite-ring route that beats the
verified p67 one-leg circuit (`253,538` field gates including feeder and public
coefficient work; `221,250` online gates). The best **finite-ring-compatible**
mechanism is the exact WeightedTensor fiber compression already present in the
one-leg compiler:

`222` projective-orbit representatives -> `196` distinct weight signatures.

The probe reproduces that count independently, and the supplied public ledger
shows there is no further equality-based merge (`field-gate saving = 0`). The
best **potential quadratic-exit** candidate is DigitFourier/carry at
`p=37, r=31`, where `31 = 2^5 - 1`. Its first failed condition is exact and
type-level: GLN's `FreeDigitWord` is indexed by factorial positions `i!` and by
`backgroundLetters q` of cardinality `3q`, not by the five binary digits of
`31`. For the other decomposition `q=32, n=1`, `FreeDigitWord 32 1` has
`96` free letters, not `31` residue states; no `Src`/`IsDworkParameter`
witness is supplied by the target `K,L0..L3` data.

No p37/r31, p67/r73, uniform 64-bit, or sub-square-root exponent is claimed.

## Evidence and exact probe

Inputs:

- GLN source: `9924a353b78b2920c20fdf585ae0e302d6206451`
- one-leg circuit ledger:
  `/tmp/one-leg-extraction.zip` (SHA-256
  `7cb21696a167443145005813f832fde38b3d31493b71bd73d46fa7791be8c9e1`)
- reusable probe: `scripts/s10_gln_transfer_probe.py`
- probe receipt: `reports/s10-gln-transfer-probe.json`

Command:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python3 scripts/s10_gln_transfer_probe.py \
  --json-out reports/s10-gln-transfer-probe.json
```

Observed output:

```text
== GLN input receipt ==
gln_commit=9924a353b78b2920c20fdf585ae0e302d6206451
required_files_present=True
required_declarations_present=True

== Probe 1: WeightedTensor fiber compression ==
p67_orbit_representatives=222
p67_distinct_weight_patterns=196
PASS: exact fiber compression gives 222 -> 196 patterns
p67_ledger patterns=196 signature_products=5328 coeff_gates=31396 total_gates=253538 direct_baseline=4657108
OBSTRUCTION: all 196 signatures are distinct, so equality-based label compression cannot merge another pattern; field-gate saving=0

== Probe 2: DigitFourier/carry type check ==
p37_r31 ord_31(37)=6 gcd(36,30)=6 factorial_positions_i!=[1, 2, 6, 24, 120, 720, 5040]
q^n-1=31 solutions=[(2, 5), (32, 1)]
FreeDigitWord 32 1 cardinality=(3*32)^(1!)=96; target residue states=31
OBSTRUCTION: the natural 31=2^5-1 representation needs 5 digit positions, but GLN uses i! positions; the alternative q=32,i=1 has 96 free letters, not 31. No Src/FreeDigitWord/Dwork-parameter witness is supplied by the target K,L0..L3 data.
PASS: exact first type obstruction reproduced

== Supplemental finite-ring witnesses ==
p37_pairwise_determinants_mod31=[13, 16, 28, 28, 15, 13]
p67_pairwise_determinants_mod73=[39, 4, 19, 19, 69, 39]
p37_square_crossing_hits=1 (of 961 plane points)
p67_square_crossing_hits=1 (of 5329 plane points)
PASS: pairwise determinants nonzero; crossing image hits only the origin

ALL_PROBES_PASSED
```

The script uses only public receiver weight signatures, the public one-leg
ledger, and the pinned GLN source files. It does not read or calibrate against
the unknown target answer.

## Ranked mechanism matrix

Scores are transferability to the finite-ring target, not asymptotic headline
strength. All rows are source-level (theorem text audited); the executable
checks above are separate finite-ring witnesses.

| Rank | Mechanism (exact GLN source/theorem) | Finite-ring hypotheses / first failure | Transfer equation or obstruction | Charged consequence | Score | Decision |
|---:|---|---|---|---|---:|---|
| 1 | **Weighted tensor fiber compression / label transfer** — `Tiling/WeightedTensors/Compression.lean`: `Comp`, `prod_active`, `sum_active`; `LabelTransfer.lean`: `value_labelTransfer_le` | Fiber partition is exact and division-free; analytic label transfer is real-valued. p67 has 222 reps and 196 different weight signatures | `sum_i active(...) = sum_j compressed(...)` by `Comp`; no two of the 196 signatures are equal | `31,396` coefficient-pattern gates and `253,538` total remain; `317,520` routing references, `10,444` registers, `886,285` 32-bit words unchanged | 0.55 | Exact compression, no new win |
| 2 | **Digit Fourier / carry** — `DigitFourier/ProductFormula.lean`: `exp_phase_eq_prod_fourierFactorAt`; `SumsOverZMod.lean`: `carry_iff`, `carryFormula_holds` | Needs `Src`, `FreeDigitWord q i` (`i!` positions, `3q` letters) and `IsDworkParameterAnyRank N n u`; p37/r31 has ord 6, gcd 6, but `5` is not `i!`; `q=32,i=1` gives 96 letters, not 31 | Conditional phase product over `Fin i!`; first failed condition is missing `Src`/`FreeDigitWord`/Dwork-parameter witness | Any adapted extension DFT already starts at `6*31^2` multiplications in `F_{37^6}`; p67/r73 has extension degree 36 | 0.48 | Best asymptotic candidate, type-blocked |
| 3 | **Auxiliary-rank / dual-number cost** — `CostComplexityMeasures/Defs.lean`: `IsComplexityMeasure`; `RankComplexityCost.lean`: `flatRank`, `cost`, `isMono_auxiliaryRank_for_cost` | One `TrivSqZeroExt` nilpotent direction, a submodule `M`, and arbitrary `Bounded` multipliers; finite `F_p` is not `Infinite K`; target has four independent variations | `cost M X = inf{k | Bounded M k X}`; no `M`/`Bounded` witness and no packing charge for four variations | Rank only; ignores scalar multiplication, table formation, contractions and address gates | 0.42 | Accounting obstruction, not a gate reduction |
| 4 | **Finite-field characters / Gauss-Jacobi** — `GaussJacobiSums/JacobiSumStatements.lean`: `JacobiSumGaussForm`; `GaussSums/FiniteRing.lean`; `FourierParseval.lean`: `inversion`, `parseval` | Multiplicative characters on `F_r*`, primitive additive character, product `chi_i != 1`; `F_37` characters have order dividing 6, full expansion needs `F_{37^6}` | `S = sum_{prod chi=1} c(chi0)⊗...⊗J(...)`; character triples count `(r-1)^3` = 27,000 at r31, 373,248 at r73 | Worse than direct 961 / 5,329 linear-form pairs before 405-output contraction; p67 extension degree 36 | 0.38 | Reject as speedup |
| 5 | **Exact index teleportation / hidden-label relabeling** — `Spectral/Tensor/Teleportation.lean`: `transfer_relation`; `Tiling/TensorNetwork/HiddenVariables.lean`: `net_eq`, `val_net` | One hidden label and a rank-one dangling leg; target 74-selector flattening ranks are `(3,5)` / `(3,4)` and K^4 has two 81-legs plus axes | `attachIndex q G = tensorImage(unitOn, kr(attachIndex u G, unitOn))`; rank>1 selector requires expansion | Public relabeling only; 405-output readout and routing references remain, no gate reduction proved | 0.35 | Exact one-label theorem, target rank obstruction |
| 6 | **Four-wire crossing / HardFields** — `PlanarCrossing/Defs.lean`: `IsSquare`, `IsThin`; `WireCrossingDiagonalArgument/Main.lean`: `not_crossingBuilt`; `FarMatrices/CrossingSquare.lean`: `not_affords` | Asymptotic crossing over `Fin (2^k)`, thin planar four-corner tensor; actual L-image hits `L0=L2, L1=L3` only once (p37 and p67), pairwise dets nonzero | `F(x)=ind(x0=x2 ∧ x1=x3)` with six Boolean bonds; target K^4 has two 81 outer legs and axis sums, not scalar corners | Gives a lower bound in that planar model only; no finite p37/r31 or p67/r73 gate count or r^(1/2) conclusion | 0.30 | Reject headline for target |
| 7 | **Dwork / Cartier trace / Lefschetz crystal** — `PCurvature/TraceFormula/Nuclear/Main.lean`: `IsCrystal.lefschetz`; `Dwork/Main.lean`: `tendsto_cartierTrace` | Requires `CharZero K`, complete ultrametric algebraically closed `K`, stable `q,Q` with `||Q||<1`, `Apart/Tame/Solvable`, and two `Represents` matrices; `F_p` has characteristic p and no supplied lift | Conditional `sum_alpha trace(...) = Q*tr(B0) - tr(B1)`; missing `B0,B1,q,Q` | Conditional constant trace after setup; no finite dims or witness to charge; cannot use `253,538` baseline | 0.28 | Headline rejected for direct transfer |
| 8 | **Rank/elimination and Stepanov p-curvature** — `PCurvature/StepanovMethod/TraceRelation.lean`: `Obeys`, `exists_relation`; `Main.lean`: `algebraic_of_torsion`; `NumberFields/Elimination/PositiveCharacteristic.lean`: `elimOf` | Needs `S : Sys K ι`, `S.fund`, `Obeys q A Y`, and derivative-ideal/weighted-degree witnesses (e.g. factorial bounds); target supplies none | Stepanov relation `Obeys q A Y` or elimination membership in `DerivativeIdeal₂`; first failure is no `Sys`/`Obeys` witness | Existence/algebraicity theorem, no operation ledger; memory/degree not bounded by target data | 0.22 | Reject headline without differential module |
| 9 | **p-adic tensor-decomposition cost / catalyst** — `Tiling/TensorDecompositionCost/Defs.lean`: `minimalDecompositionCostValue`, `cl`; `UnitTensorProducts.lean`: `IsCat` | Requires `PowDvdEntries` p-adic divisibility, real `Flat` cost, `Tame` and catalyst decomposition; `F_p` gates are not p-adic entries | `cl(F,l,G,T,y) = inf_n minimalDecompositionCostValue(... pw n T ...)/n` | Real logarithmic cost only; no exact field-gate or register count | 0.18 | Headline rejected |
| 10 | **Isotypic projection / Fourier-Parseval** — `SumsOfLinearCharacters/FourierParseval.lean`: `inversion`, `parseval`; `IsotypicProjection.lean`: `proj_idem`, `trace_proj_eq_finrank` | Finite-dimensional complex representations and additive characters; finite-field values require adjoining r-th roots (degree 6 at p37/r31, 36 at p67/r73) | Character inversion/Parseval; no low-rank support for the four-linear-form selector | Retains `r^2` character terms; at best equals the pair sweep, no sub-r^2 claim | 0.20 | Reject as standalone speedup |

## Charged model used

The baseline ledger is the only numerical cost calibration:

- `253,538` p67 total field gates:
  `221,250` online circuit + `892` feeder + `31,396` coefficient-pattern work;
- `89,656` multiplications and `131,594` additions in the online circuit;
- `10,444` field registers, `886,285` 32-bit words, `442,500` operand reads,
  `221,250` writes, `439` equality checks;
- `222` projective-orbit representatives and `196` distinct weight signatures;
- direct paired comparison baseline: `4,657,108` gates.

The matrix charges setup (including weight-pattern formation, coefficient
recovery, linear-form routing and index/address references), runtime
contractions and output readout, and register/label storage. It does not call
rank, a theorem's existence statement, or a real-valued logarithmic price an
operation count.

## Exact finite-ring witnesses

- **p=37, r=31:** pairwise determinants of `L0..L3` are all nonzero
  (`[13,16,28,28,15,13] mod 31`); the naive crossing equalities hold only at
  the origin (`1/961`); `ord_31(37)=6`, `gcd(36,30)=6`, and
  `31=2^5-1`.
- **p=67, r=73:** pairwise determinants are all nonzero
  (`[39,4,19,19,69,39] mod 73`); crossing equalities hold only at the origin
  (`1/5329`); `ord_73(67)=36` and `gcd(66,72)=6`.
- **K law:** every transfer row uses only the supplied bilinear identities
  `K(V(F(a)),V(F(b))) = F(a+b)⊗F(a-b)` and the two first-variation identities;
  no Dwork, connection or `CharZero` identity is assumed.

## Best next action

1. **Keep the existing WeightedTensor compression.** It is already reflected
   in the verified p67 compiler (`196` patterns, `31,396` coefficient gates);
   there is no second equality merge to claim.
2. **Only if the chair can supply a `Src`/`FreeDigitWord` or
   `IsDworkParameterAnyRank` witness**, test DigitFourier on the p37/r31
   `31`-point table. Otherwise the exact first failure is the missing witness,
   not an exponent.
3. Do not claim a p37/r31, p67/r73, uniform 64-bit or sub-square-root exponent
   from `not_crossingBuilt`, `IsCrystal.lefschetz`, or `FourierParseval`
   without the explicit finite-ring matrices and charged circuit.
