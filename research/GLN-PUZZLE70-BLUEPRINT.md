# GLN → real secp256k1 Puzzle #70 transfer blueprint

**Worker:** `gln-researcher-70`  
**Task:** `s68-gln-puzzle70-transfer`  
**Pinned GLN commit:** `9924a353b78b2920c20fdf585ae0e302d6206451`  
**Target:** Bitcoin Puzzle #70 on secp256k1, scalar interval `[2^69, 2^70)`  
**Status:** cited transfer map plus exact executable probe; no speedup claimed.

The target is the real secp256k1 instance, not the separate p64 finite-ring
fixture.  The p64 fixture is used only as a control.

---

## 1. Target, baseline, and budget

Public secp256k1 data:

```text
p = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
r = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
a = 0, b = 7
G = (0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798,
     0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8)
Q = (0x90E6900A58D33393BC1097B5AED31F2E4E7CBD3E5466AF958665BC0121248483,
     0xD7319F127105F492FD15E009B103B4A83295722F28F07C95F9A5443EF8E77CE0)
range = [2^69, 2^70)
```

The known scalar `t = 0x349b84b6431a6c4ef1` is used only for the public
`[t]G = Q` control.  The measured matched baseline is the plain-affine
interval walk from `reports/s66-pipeline-report.md`:

```text
updates = 20,958,540,544   (log2 = 34.2868)
wall    = 735.098 s
rate    = 28,511,206 updates/s
peak RSS = 281,324 KiB
```

The 24-orbit endpoint backend lost on the identical instance
(`21,145,439,232` updates, `835.119 s`).  The 8×-scaled old 64-bit rho
reference is only a historical comparator.  Therefore any algebraic route
that beats the measured baseline must cost **fewer than about `2^34.3`
charged field operations**.  An `O(r)` or `O(2^69)` route is already far too
expensive: `r` is 256-bit and the interval itself has `2^69 ≈ 5.9e20`
elements.

Useful exact facts established by the probe
(`scripts/s68_gln_puzzle70_probe.py`):

```text
p mod 4 = 3,  r mod 4 = 1,  p mod 3 = 1,  r mod 3 = 1
v2(p-1) = 1,  v2(p+1) = 4,  v2(r-1) = 6
gcd(p-1, r) = 1
p mod r = 0x14551231950B75FC4402DA1722FC9BAEE
ord_r(p) = (r-1)/6
         = 19298681539552699237261830834781317975472927379845817397100860523586360249056
         = 0x2aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa74727a26728c1ab49ff8651778090ae0
ord_{2^69}(p) = 2^65 = 0x20000000000000000
```

The factorization of `r-1` used to certify `ord_r(p)` is
`2^6 · 3 · 149 · 631 · 107361793816595537 · 174723607534414371449 ·
341948486974166000522343609283189`; the probe verifies the product and
primality and checks that no prime divisor reduces the order.

---

## 2. What the real bottleneck is

The p64 finite-ring route has a charged **post-`H_0`** transform ledger of
`1,099,902,339` field operations against the `1,138,695,161` ceiling
(`38,792,822` margin).  Its remaining input object is the 169 root cells

```text
H_0[(I,d),(J,e)] = sum_{s in D_(I,d), h in D_(J,e)} E(s,h),
```

where `E(s,h)` is the K-law/selector tensor.  The explicit K-driven `H_0`
reference costs about `1.172e41` field operations.  This is a separate
obstruction from the post-`H_0` transform, and it is a **p64** number.

On real secp256k1 the positive base is the K-law frame lift.  The s67
structural probe in the pipeline-heron worktree
(`reports/s67-secp-lift-structural-probe.json`) reports a secp256k1 `K6`
tensor with 48 nonzeros (16 per slice) and passing K-law/dual controls.  We
replayed the lift initialization (`0.1607 s`) and confirmed `k6_nz=48`,
`slice counts {0:16, 1:16, 2:16}`, `k_law_controls=True`, `dual=True`.

What is missing on the real instance is not the K-law tensor itself; it is:

1. the normalized forms/alignment/selector for secp256k1 (the p64 selector is
   tied to `64^11 = 7r + B` and a 36-bit strip);
2. the 169-cell (or analogous) root-cell `H_0` aggregator;
3. the complete character/405-output map and scalar recovery.

The GLN mechanisms below are tested against those missing objects.

---

## 3. Ranked transfer map

Scores are transferability to the real secp256k1 Puzzle #70 bottleneck, not
asymptotic headline strength.  Every row cites the pinned GLN source file and
declaration; the executable evidence is in
`reports/s68-gln-puzzle70-probe.json`.

| Rank | GLN mechanism (source, commit 9924a353) | Behavior implemented | Local transfer formula / missing map | Exact cost or obstruction on secp256k1 Puzzle #70 | Smallest decisive test | Proof status |
|---:|---|---|---|---|---|---|
| 1 | **WeightedTensor fiber compression** — `AbcConjecture/Foundations/Tiling/WeightedTensors/Compression.lean`: `Comp` (l.36), `Comp.sum_eq` (l.74), `prod_active` (l.92), `sum_active` (l.103) | Exact fiberwise relabeling: a weighted tensor sum over an index set equals the sum over one representative per equal-weight fiber. | `sum_i active(...) = sum_j compressed(...)` by `Comp.sum_eq`; no formula sums `E(s,h)` over a root cell unless `E` is constant on the fiber. | p64 selector `n(s)n(h)` has only 3 distinct weights `{49,56,64}`; the secp256k1 interval indicator has 2 `{0,1}`. No equality merge beyond weights; the 169 `H_0` cell sums remain. | Count distinct weight signatures on the actual 169 root cells; if all distinct, no merge. On p64 the count is 3; on secp256k1 the selector is not yet built. | **Verified exact identity; no new win.** |
| 2 | **DigitFourier / carry** — `AnabelianGeometry/Foundations/Combinatorics/DigitFourier/ProductFormula.lean`: `exp_phase_eq_prod_fourierFactorAt` (l.32), `norm_character_sum_eq_prod_norm_letter_average` (l.53); `DigitFourier/Phase.lean`: `exists_phase_eq_sum_digit_mul_frequency_add_int` (l.49); `DigitPatterns/Reduction.lean`: `backgroundLetters` (l.14), `FreeDigitWord` (l.17); `DigitBoxes/PrescribedPlaces.lean`: `card_backgroundLetters` (l.15); `Assembly/KummerReduction/Statements.lean`: `Src` (l.14), `qq` (l.42), `xa` (l.44) | Factorizes a character sum over a free digit word into a product of 1D letter averages; `xa` and `s` live in `ZMod(qq^n - 1)`. | To encode a function on `Z_r`, need `r | qq^n - 1`; with `k = F_{p^e}` (`qq = p^e`) this is `ord_r(p) | e n`. For the 70-bit interval, need `2^69 | qq^n - 1`, i.e. `ord_{2^69}(p) | e n`. | `ord_r(p) = (r-1)/6 ≈ 2^253.4`, so `e n ≥ 2^253.4` and the minimal `qq^n` has at least `256·ord_r(p)` bits (bit length 262). For the interval, `ord_{2^69}(p) = 2^65`, so `e n ≥ 2^65` and `qq^n` has at least `2^73` bits. Both exceed the `2^34.3` rho budget. | Probe computes `ord_r(p)` and `ord_{2^69}(p)` exactly; no small `qq^n ≡ 1 mod r` exists. | **Refuted for direct transfer at secp256k1.** |
| 3 | **Dwork / Lefschetz trace / Cartier trace** — `PCurvature/TraceFormula/Nuclear/Main.lean`: `IsCrystal.lefschetz` (l.35); `PCurvature/TraceFormula/Dwork/Main.lean`: `tendsto_cartierTrace` (l.31); `PCurvature/TraceFormula/Defs.lean`: `IsCrystal` (l.108) | Conditional trace formula `sum_alpha trace(...) = Q*tr(B0) - tr(B1)` for a stable Frobenius crystal over a complete ultrametric char-0 field. | Would give a constant-dimension `H_0` aggregator if the K-law forms lifted to a rank-bounded crystal with explicit `B0,B1,q,Q`. Missing: the p-adic lift and rank witness. | No lift, no `B0/B1`, no `q,Q`, no rank bound is supplied by public secp256k1 data. Cannot be charged against the `1,099,902,339` post-`H_0` ledger. | Construct a p-adic lift of the p64 `K6` forms and verify `IsCrystal.lefschetz` on p67; not done. | **Blocked** (no witness). |
| 4 | **Gauss–Jacobi sums / finite-ring characters** — `AnabelianGeometry/Foundations/FieldTheory/GaussJacobiSums/JacobiSumStatements.lean`: `JacobiSumGaussForm` (l.27), `HasseDavenportLifting` (l.32), `AddsWithoutCarry` (l.39); `LFunctions/GaussSums/FiniteRing.lean`: `gaussSum_mul_gaussSum_inv_eq_card` (l.50) | Expresses character sums as products/sums of Gauss and Jacobi sums over finite rings. | Character triples over `F_r*` require `r`-th roots of unity; the splitting degree of `x^r - 1` over `F_p` is `ord_r(p)`. | Splitting degree `(r-1)/6 ≈ 2^253.4`; character count `(r-1)^3 ≈ 2^768`; worse than direct `r^2` before any 405-output contraction. Also `gcd(p-1,r)=1`, so multiplicative characters of `F_p*` cannot detect `Z_r` indices. | Probe computes `ord_r(p)` and `gcd(p-1,r)=1`. | **Refuted as a speedup.** |
| 5 | **Isotypic projection / Fourier–Parseval** — `AnabelianGeometry/Foundations/RepresentationTheory/SumsOfLinearCharacters/FourierParseval.lean`: `inversion` (l.52), `parseval` (l.82); `IsotypicProjection.lean`: `proj_idem` (l.27), `trace_proj_eq_finrank` (l.39) | Character inversion and Parseval over a finite abelian group; isotypic projection onto a character. | Requires the character group of `Z_r` (or the interval group) in the coefficient field. | Same splitting degree `ord_r(p) = (r-1)/6`; retains `r^2` character terms; no low-rank support for the four-linear-form selector. | Same `ord_r(p)` test. | **Reject as standalone speedup.** |
| 6 | **Tensor-network teleportation / hidden labels** — `AbcConjecture/Foundations/Spectral/Tensor/Teleportation.lean`: `transfer_relation` (l.16); `Tiling/TensorNetwork/HiddenVariables.lean`: `hs` (l.46), `Loc` (l.49) | Exact relabeling of one hidden label with a rank-one dangling leg. | `attachIndex q G = tensorImage(unitOn, kr(attachIndex u G, unitOn))`; requires a rank-one hidden leg. | Target selector flattening ranks are `(3,5)`/`(3,4)` at p67 (`s10` audit); rank > 1. No gate reduction. | Compute selector flattening rank; p67 already gives > 1. | **Reject for target.** |
| 7 | **Telescoping communication / label transfer** — `AbcConjecture/Foundations/Tiling/TensorNetwork/TelescopingCommunicationCost.lean`: `tell_hs` (l.94), `hiddenSum_ne_zero_of_indicator` (l.104); `WeightedTensors/LabelTransfer.lean`: `value_labelTransfer_le` | Bounds a filtered hidden sum by the unfiltered sum plus a perimeter × `log |M|` communication term. | Could give an `H_0` lower bound if `H_0` is a hidden sum with label set `M`; it is not a constructive aggregator. | Real-valued value bound, not an exact field-gate count; no `M`/perimeter witness for the 169 `H_0` cells. | Instantiate `tell_hs` on the p64 `H_0` root cells; not done. | **Supported as lower-bound mechanism; no gate count.** |
| 8 | **Planar crossing / HardFields** — `GaussianModel/Foundations/PlanarCrossing/Defs.lean`: `IsSquare` (l.22), `IsThin` (l.28), `CrossingBuilt` (l.34); `WireCrossingDiagonalArgument/Main.lean`: `not_crossingBuilt` (l.79); `FarMatrices/CrossingSquare.lean`: `not_affords` (l.108) | Lower bound in a thin planar four-corner tensor model; `not_crossingBuilt p` for prime `p`. | `F(x)=ind(x0=x2 ∧ x1=x3)` with six Boolean bonds; target `K^4` has two 81 outer legs and axis sums. | Lower bound in that model only; no finite p37/r31 or p67/r73 gate count, no `r^(1/2)` conclusion. | Actual `L`-image crossing hits only the origin (`s10` probe: 1/961 at p37, 1/5329 at p67). | **Reject headline for target.** |
| 9 | **Stepanov p-curvature / elimination** — `PCurvature/StepanovMethod/TraceRelation.lean`: `Obeys` (l.11), `exists_relation` (l.58); `AbcConjecture/NumberFields/Elimination/PositiveCharacteristic.lean`: `elimOf` | Existence of a Stepanov relation or elimination membership in a derivative ideal. | Needs `S : Sys K ι`, `S.fund`, `Obeys q A Y`, and derivative-ideal/weighted-degree witnesses. | No differential module or `Obeys` witness for the K-law forms; no operation ledger. | Find `Sys`/`Obeys` for the secp256k1 K-law; not done. | **Blocked.** |
| 10 | **p-adic tensor-decomposition cost / catalyst** — `AbcConjecture/Foundations/Tiling/TensorDecompositionCost/Defs.lean`: `minimalDecompositionCostValue` (l.14), `cl` (l.18), `Tame` (l.32) | Real-valued logarithmic decomposition cost with p-adic divisibility and catalyst tensors. | `cl(F,l,G,T,y) = inf_n minimalDecompositionCostValue(...)/n`; requires `PowDvdEntries` and `Tame`. | Real-valued cost only; no exact field-gate or register count; `F_p` gates are not p-adic entries. | None that yields a gate count. | **Reject headline.** |
| 11 | **Auxiliary-rank / dual-number cost** — `GaussianModel/Foundations/CostComplexityMeasures/Defs.lean`: `IsComplexityMeasure` (l.83); `GaussianModel/Ramanujan/HardFields/Witness/RankComplexityCost.lean`: `flatRank` (l.14), `cost` (l.80), `isMono_auxiliaryRank_for_cost` (l.92) | Rank-based complexity measure on a truncated square-zero extension. | `cost M X = inf{k | Bounded M k X}`; no `M`/`Bounded` witness and no packing charge for four variations. | Rank only; ignores scalar multiplication, table formation, contractions and address gates. | None that yields a gate count. | **Reject as accounting.** |
| 12 | **Carry formula / Dwork parameter** — `Reciprocity/RegularWeight/GaloisRepresentations/JacobiSums/SumsOverZMod.lean`: `carry_iff` (l.478), `carryFormula_holds` (l.495); `Functoriality/SmallRank/EtaleCohomology/DworkFamilyAllRanks/JacobiAndGaussSums.lean`: `IsDworkParameterAnyRank` (l.695) | Non-vacuous carry formula requires `N` odd, `N = e*N'` with `1 < N' < N`, and a Dwork parameter `u` with `ord_N(u)=n`, `1-u` a unit, `-1` not a power of `u`. | For `N = r` prime, `N' = 1`, so the carry is vacuous. For `N = 2^69`, `N` is even. For `u = p mod r`, `ord_r(p)` is even, so `-1 = u^(ord/2)` is a power of `u`. | No non-vacuous carry witness at `N=r` or `N=2^69`. | Probe checks all three conditions exactly. | **Refuted/vacuous at `N=r`.** |

---

## 4. Explicit rejects and controls

### 4.1 p64 selector does not transfer

The p64 selector uses

```text
n(t) = 7 + [0 <= t < B],   B = 64^11 - 7r64
Delta = r64 - B = 50,656,442,824 = 8 + 39·64 + 63·64^2 + 22·64^3 + 11·64^4 + 47·64^5
Delta/r64 = 5.492e-9,  Delta is 36 bits,  six base-64 digits.
```

For secp256k1, searching bases `2,3,4,5,6,7,8,16,32,64` and exponents
`1..256` for a residue `b^m mod r` close to `r` gives the best
`Delta/r = 1.3607e-3` at `b=64, m=189`, with `Delta` 247 bits.  There is no
short-strip selector of the p64 kind.  Moreover the target interval is not a
complete period: `2^69 / r ≈ 2^-187.0`.  The p64 complete-period collapse
therefore does not transfer.

### 4.2 Affine K-law does not transfer verbatim

The p64 `K` is a `3×3×6×6` tensor satisfying
`K(V(F(a)),V(F(b))) = F(a+b) ⊗ F(a-b)` for the normalized forms `F`.
The probe verifies this on the p64 fixture:

```text
K(F1,F1) = F2 ⊗ F0       True
K(F1,F2) = F3 ⊗ F(-1)    True
```

On secp256k1, solving the 9×36 bilinear system for `F=(x,y,1)` with 40
deterministic samples gives rank 36 per right-hand side and is inconsistent
(4 zero-x/nonzero-y rows).  Thus the p64 K tensor does not transfer verbatim;
the normalized forms/alignment must be constructed.  The s67 lift already
supplies a secp256k1 `K6` with 48 nonzeros and passing K-law/dual controls,
so this is a missing-normalization gap, not a nonexistence result.

### 4.3 Endomorphism orbit does not preserve the interval

The secp256k1 GLV eigenvalue is

```text
lambda = 0x5363AD4CC05C30E0A5261C028812645A122E22EA20816678DF02967C1B23BD72
lambda^2 + lambda + 1 = 0 mod r
```

For `t = 2^69`, `2^70`, and the actual scalar, `lambda*t mod r` lies outside
`[2^69, 2^70)`; negation also leaves the interval.  This matches the
measured s66 result that the 24-orbit endpoint backend loses to plain affine.
The 6-fold signed/scalar orbit does not reduce the 70-bit interval state
space.

### 4.4 Multiplicative characters of `F_p*` cannot detect `Z_r`

`gcd(p-1, r) = 1`.  A multiplicative character of `F_p*` has order dividing
`p-1`; there is no nontrivial homomorphism between `Z_r` and `F_p*`.  Thus
GLN's finite-ring multiplicative-character sums cannot separate scalar
indices mod `r` without passing to an extension containing `r`-th roots of
unity, whose degree is `ord_r(p) = (r-1)/6`.

---

## 5. External comparables (outside GLN)

These are the relevant non-GLN mechanisms; none supplies a sub-`2^34.3`
route at the 70-bit interval.

| Mechanism | Source / comparable | Why it does not beat the measured baseline |
|---|---|---|
| Pollard rho / kangaroo | Pollard (1978), *Monte Carlo methods for index computation (mod p)*, Math. Comp. 32, 918–924; van Oorschot–Wiener (1999), *Parallel collision search with cryptanalytic applications*, J. Cryptology 12, 1–28; `JeanLucPons/Kangaroo` (secp256k1, 125-bit interval limit) | Expected `~2 sqrt(2^69) = 2^35.5` group ops; the measured plain-affine walk already achieves `2^34.29` updates / `735.098 s`.  This is the baseline to beat. |
| Summation polynomials | Semaev (2004), *Summation polynomials and the discrete logarithm problem on elliptic curves*, IACR ePrint 2004/031; `matyas-hollmann/ECDLP-thesis`, `chenmoucheng/ecdlp` | Solves point-decomposition systems over the full group; degree/rank grows with the number of summands.  No sub-`2^34` algorithm is known for a 70-bit interval. |
| Index calculus on prime-field EC | Gaudry (2009), *Index calculus for abelian varieties of small dimension and the elliptic curve discrete logarithm problem*, J. Symbolic Comput. 44, 1690–1702; Diem (2011), *On the discrete logarithm problem in elliptic curves*, Compositio Math. 147, 75–104 | Heuristic `L_p[1/2]` works on the full 256-bit group; the 70-bit interval rho (`2^34.3`) is far cheaper than any full-group index calculus. |
| GLV endomorphism | Gallant–Lambert–Vanstone (2001), *Faster point multiplication on elliptic curves with efficient endomorphisms*, CRYPTO 2001 | Speeds up scalar multiplication, not interval search; `lambda` maps the interval out of itself (probe). |
| Hidden-number / lattice | Boneh–Venkatesan (1996), *Hardness of computing the most significant bits of secret keys in Diffie–Hellman and related schemes*, CRYPTO 1996 | Needs many signatures/leaked bits; a single public key `Q` with no side information is not an HNP instance. |
| Burkett theta route | `DavidBurkett/clanker-vs-the-curve` at `0b7fffa1`; local p64 K-law/character route | This is the route being ported; its own `H_0` root-cell aggregator and secp256k1 normalized forms/selector are still open.  GLN does not supply them. |

---

## 6. Decisive executable probe

Script: `scripts/s68_gln_puzzle70_probe.py`  
Receipt: `reports/s68-gln-puzzle70-probe.json`  
Command:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python3 scripts/s68_gln_puzzle70_probe.py \
  > reports/s68-gln-puzzle70-probe.json
```

The probe is exact (Python arbitrary-precision integers), uses only public
secp256k1 data plus the published scalar for the `[t]G=Q` control, and
records:

1. public control: `G,Q` on curve, `[t]G=Q`, `t` in range, `[t+1]G≠Q`,
   `[r]G=O`;
2. exact `ord_r(p) = (r-1)/6` and `ord_{2^69}(p) = 2^65`;
3. carry/Dwork checks at `N=r` and `N=2^69`;
4. p64 selector control (`Delta/r=5.492e-9`, 6 digits) versus secp256k1
   best near-`r` residue (`Delta/r=1.3607e-3`, 247 bits);
5. WeightedTensor weight counts (`3` on p64, `2` on the interval);
6. p64 K-law control (`K(F1,F1)=F2⊗F0`, `K(F1,F2)=F3⊗F(-1)`);
7. secp256k1 affine K-law inconsistency (rank 36, 4 zero-x/nonzero-y rows);
8. endomorphism action on `2^69`, `2^70`, and `t`;
9. GLN source receipt (`commit=9924a353...`, 34 files).

Observed key values:

```text
public_control: all true
ord_r(p) = (r-1)/6, ord_bits = 254
ord_{2^69}(p) = 2^65
p64 selector: Delta/r = 5.492182532246346e-09, 6 base-64 digits
secp256k1 selector: best Delta/r = 0.0013606914500842165, 247 bits
interval/r = 5.0978941156238473e-57 (log2 = -187.0)
weighted tensor: p64 3 weights, secp 2 weights
p64 K-law control: both identities True
secp affine K-law: consistent False, rank_per_rhs 36, zero_x_nonzero_y_rows 4
endomorphism: lambda*t outside interval for 2^69, 2^70, t
```

---

## 7. Proof status and remaining blockers

**Verified by the probe (exact arithmetic):**

- `ord_r(p) = (r-1)/6` (with the complete factorization of `r-1` checked);
- `ord_{2^69}(p) = 2^65`;
- `gcd(p-1,r)=1`;
- carry/Dwork conditions at `N=r` and `N=2^69`;
- p64 selector constants and secp256k1 near-`r` search;
- p64 K-law control identities;
- affine K-law inconsistency on secp256k1;
- endomorphism action leaving the interval;
- public `[t]G=Q` and range control.

**Supported, not verified here:**

- secp256k1 `K6` existence with 48 nonzeros and passing K-law/dual controls
  (`pipeline-heron` s67 report; replayed initialization and counts only);
- p64 `H_0` explicit cost `~1.172e41` and post-`H_0` ledger
  `1,099,902,339` (Cedar/advisor reports).

**Refuted:**

- direct GLN DigitFourier/carry transfer at secp256k1 (modulus obstruction);
- GLN Gauss–Jacobi/character speedup (splitting degree `(r-1)/6`);
- p64 selector transfer (no 36-bit strip; interval is `2^-187` of period);
- affine K-law transfer (inconsistent);
- endomorphism interval reduction;
- non-vacuous carry at prime `r`.

**Blocked:**

- Dwork/Lefschetz `H_0` aggregator: no p-adic lift, `B0/B1`, `q,Q`, or rank
  witness;
- Stepanov p-curvature: no differential module / `Obeys` witness;
- secp256k1 normalized forms/alignment/selector and the 169-cell `H_0`
  root-cell aggregator: not yet constructed;
- no inspected GLN mechanism currently beats the `2^34.29`-update /
  `735.098 s` baseline.

**Smallest next decisive test (if the chair wants to pursue the only
non-refuted GLN candidate):** construct a p-adic lift of the p64 `K6` forms
and verify `IsCrystal.lefschetz` on p67 with explicit `B0,B1,q,Q` and a rank
bound.  A pass would give a constant-dimension `H_0` aggregator; a fail
would close the Dwork/Lefschetz candidate.  The alternative is to continue
the secp256k1 normalized-form/selector construction in `s67` and then test
whether the 169-cell `H_0` sum has any equal-weight fiber under
`WeightedTensor.Comp.sum_eq`; the probe already shows the selector weights
alone give no merge.

---

## 8. Reproduction and artifacts

- Probe: `scripts/s68_gln_puzzle70_probe.py`
- Receipt: `reports/s68-gln-puzzle70-probe.json`
- GLN source receipt: `artifacts/pipeline-handoff/gln/source/FILES.json`
  (commit `9924a353b78b2920c20fdf585ae0e302d6206451`, 34 files)
- Prior GLN audits: `artifacts/pipeline-handoff/gln/s10-gln-mechanism-transfer.md`,
  `artifacts/pipeline-handoff/gln/s11-digit-fourier-witness.md`
- p64 control fixture: `artifacts/pipeline-handoff/advisor/s15-p64-K-seed.json`
- Baseline: `reports/s66-pipeline-report.md`
