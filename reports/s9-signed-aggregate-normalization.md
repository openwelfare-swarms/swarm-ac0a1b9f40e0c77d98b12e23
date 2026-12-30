# s9-signed-aggregate-normalization

**Status: `c_R` normalization, the weighted p67 signed contraction, the
exact c_R-weighted S7 feeder collapse and the even-depth target-pullback
repair are Verified. The advisor's nonuniform-box rank obstruction is
reproduced at 6,469 mismatches and drops to 0 after pullback. The S133
weighted stage dot term is `2^117.497`, but the weighted frame sum and
literal endpoint remain large; no uniform 64-bit scalar is claimed.**

## 1. Exact `c_R` normalization

The advisor's signed contraction used unit weight for every admissible
shrinking vector, which gives the wrong finite-field residue functional.
The required weights satisfy, for all folded residue vectors `z mod b`,

```text
sum_R c_R a_R(z) = 1,
a_R(z) = #{u in Z^d : u == z (mod b), ||u||^2 = R}.
```

We solved the exact integer system over `F_p` using FLINT modular RREF.
For `d=22,b=6` and the 64-bit prime `p=9223372037854778803`, a valid
normalization exists with support only through `R = 258`:

```text
rank = 252, rows = 2300 folded residue classes, mismatches = 0
support R = 0..258 (all c_R for R > 258 are zero)
```

The 2300 folded classes are the sign/permutation classes of `(Z/6)^22`;
checking all of them proves the identity for every exact residue vector
because `a_R(z)` depends only on the folded counts `(n_0,n_1,n_2,n_3)`.
This is the S133 array; it is one array for all five `b=6` shaping steps.
The `T=28,512` cutoff is therefore replaced by the effective support
`Rmax = 258`, which sets `sigma = b*gcd(b,2) = 12` and `H' = 22` instead
of `2377`.

For p67 (`d=2`), the two needed normalizations are:

```text
b=7: c_R = 1 on {0,1,2,4,5,8,9,10,13,18}, 0 otherwise;
b=6: c_R = 1 on {0,1,2,4,5,8},
     c_9=c_10=c_13=1/2, c_18=1/4 (mod 67), 0 otherwise.
```

Both were verified on every residue pair mod `b` (`0` mismatches).

## 2. Weighted p67 signed contraction

The weighted backward transition multiplies every `(w,t)` choice by
`c[(u-bw)^2 + (v-bt)^2]` before the subset-sign expansion.  Running it on
the p67 d=2 schedule (`U=[309,69,50,50,50,50,50]`, `b=[7,6,6,6,6,6]` for
cap 309; `U=[256,69,50,50,50,50,50]` for cap 256):

| Cap | Pointwise `G` vs ordinary box | `G == G0` | `G0` value80 | 405 readout mismatches |
|---:|---:|---:|---:|---:|
| 309 | 0 | true | 34 | 0 |
| 256 | 0 | true | 34 | 0 |

The ordinary box SHA-256 is reproduced exactly
(`3b801854dbb5431cc4cb2f31d7da6c3645b6458f8bb335badf0849455f806a5a`).
The weighted run takes `0.17 s` in Python (0.29 s total for both caps),
versus the advisor's 123M-pair literal unit-weight check.

## 3. S133 weighted ledger after `c_R` and the advisor v2 package

The advisor's `signed-aggregate-S37-S133-v2.zip` (SHA
`c329b9f1fe7a2e3d754158c4f5ddb775537d94126f7db9c1d1df25f72260401b`) was
replayed: all twelve `SHA256SUMS` entries match and its full `verify.py`
reproduces `All stored results reproduced.`  Its optimized totals are:

| Schedule | v2 field ops | log2 | v2 working words | log2 |
|---|---:|---:|---:|---:|
| S37 | `52,372,884,655,285,739,275,622,803,057,975` | 105.369 | `207,820,358,898,895,186,019,570,173` | 57.58 |
| S133 | `3,857,549,927,477,310,685,056,184,556,197,022,595,915,228` | 141.469 | `2,384,159,956,899,984,964,295,821,939,264,930,181` | 120.843 |

The v2 package still uses the unit-weight signed measure (its own p67
`G` vs `G0` readout differences remain 402/405).  Applying our
`c_R` support `Rmax=258` to the S133 schedule (`d=22,b=6`,
`U=[128,24,16,16,16,16]`) gives:

| Quantity | Advisor v2 | `c_R` weighted (this run) | log2 |
|---|---:|---:|---:|
| Shaping stage dot sum | `2^140.567` (stage A) | `2^117.497` | 117.497 |
| Endpoint/radix `A` | `2^140.239` (streamed radix) | `2^141.102` (literal formula) | 141.102 / 140.239 |
| 74-support frame readout | — | `2^133.700` | 133.700 |
| Projected total (74 readout) | `2^141.469` | `~2^140.24` with v2 radix | 140.24 |

The `c_R` normalization removes the **stage** bottleneck (`2^140.567` ->
`2^117.497`), but the advisor v2 streamed radix transfer (`2^140.239`) and
the literal `r^2` frame readout (`2^133.700` after the verified 74-support
reduction) still dominate.  The advisor's v2 `S37` and `S133` totals are
the best verified unweighted circuits; the combined `c_R` + v2 circuit is
`~2^140.24` field ops, still far above the 64-bit rho `2^30.085` budget.

### Prior `r^2` eliminations already in the archive

The signed-selector v2 circuit is not the only route, and its `r^2` radix
readout must not be mistaken for an unavoidable lower bound:

- `s5_chain_direct_s_route` (commits through `d9ff021`) executes the actual
  public frames -> direct 33-coordinate `Psi` -> phase-free `O(r)` three-label
  factorization -> exact 81-D / 324-dD / `t_hat` on p67, p313, and p15,
  with `r2_plane_scan = plane_pairs = direct81 = q_index = 0`.  Its cost is
  linear in `r` (`6,405,937` field ops at p15), not quadratic.
- `s5_label_factorization` explicitly reduced the three labels from `3 r^2`
  plane terms to `6 r` terms (`36.5x` at p67, `174.5x` at p313) and recovered
  all 72 nonzero p67 targets from one setup.
- `s6_sparse_degree_reduction` removes the explicit `b_D^2` readout via the
  ordered `K_D` residue permutation: the 64-bit one-direction context has
  `s = 6,561` and costs `393,633` field operations, with only `81` frame
  evaluations.

Exact earlier receipts for the two named breakthroughs:

- **Four-point matrix circuit:** `artifacts/advisor-bundles/finite-ring-circuit/finite-ring-circuit.zip`
  (SHA `5ca692cb...`), replayed in `scripts/s5_fourpoint_matrix_circuit.py`
  and `reports/s5-fourpoint-matrix-circuit.md`.  The advisor verifier checks
  16 fixtures, 27,000 A coordinates, 6,480 S coordinates, both K-law
  variations and the four-point identity; our actual p67/p313 runs execute
  the three-index matrix schedule against direct enumeration, and p15 uses
  the direct oracle with the Strassen cost projection
  `O(r^{(2/3)log_2 7}) = O(r^{1.871570})`.
- **Orbit initializer replacing radix-six:**
  `artifacts/advisor-bundles/orbit-initializer-d9shhGdz/orbit-initializer.zip`
  (SHA `7b1733f7...`), replayed by `seed.py` and `audit.py`.  It visits one
  nonzero reflection representative per orbit and shares the three cyclic
  positions `(x, omega*x, omega^2*x)` between the two cube roots; both roots
  pass every 33-coordinate seed/readout check at depths 0-64 with random
  reflection controls.  The charged totals are `4023/4267` (p67),
  `18385/19449` (p313), `872680/922776` (p15) for one root / both roots,
  i.e. `Theta(r + log p)` field operations, not `o(sqrt r)`.

Those routes prove that the `r^2` plane/readout is eliminable in principle.
At 64-bit the direct `O(r)` route is still `~2^63` field ops, and the
`s6` one-direction test leaves the two-dimensional/fourfold terminal
interface open; the `s9` signed-selector v2 circuit instead pays a literal
`r^2` radix readout.  The actionable composition is therefore the `s6`
seed-aggregation/`K_D` context (`s` small, `393,633` one-direction witness)
fed by the c_R-weighted transfer, followed by the 81x81 rank-one terminal
square-root extraction.  No BSGS or rho fallback is used.

The v2 package's `IMPROVEMENTS.md` also records the verified pruning
update: `739.77x` S37 field-gate reduction, `72.82x` S133 field-gate
reduction, `430,505x` S37 / `191,350x` S133 working-memory reduction, and
the rejected `(10,-50)` negative-row test (with the retained counterexample
`f(copy(10,-50))=22`).  These are exact circuit counts, not measured
runtimes.

## 4. c_R-weighted S7 composition and pullback repair

The advisor composition bundle `cR-S7-composition.zip`
(SHA-256 `e2025662d8c6c69bb988c8bf6a79569a9f080e4aede4a776f21e7326aa81cd6b`)
was replayed with its original verifier:

```text
All certificates reproduced. Ordered K1 errors 0 / 531441
```

The c_R-weighted shrinking transfer collapses before the frame to

```text
f(s,h) = Z n(s) n(h),
n(i) = q + [0 <= i < ell]    for N = q r + ell,
G[(s,h),(s',h')] = f(s,h) f(s',h').
```

For the nonuniform p67 full box the unpushed S7 image is not the requested
square: with the context normalization `F(1)=(3,9,44)`, the direct value
has 80 nonzero coordinates and values `(S_0,S_54,S_80)=(1,18,34)`.  Pushing
the unpushed G by the 20-step equivalent (`pi^20=2I`, since `ord_73(2)=9`)
leaves 6,469 mismatches against `S tensor S`, exactly the advisor's
depth-4 failure row.

This obstruction is from using the unpushed residue weight.  For any even
push depth `2j`, `pi^(2j)=2^j I`.  Define

```text
G_pre[(u,v)] = f(2^j u) f(2^j v).
```

Then `(pi^(2j))_* G_pre = f tensor f`, so the terminal ordered pair is
exactly `B_1(f tensor f)=S tensor S`.  The p67 full plane check gives 0
mismatches after this pullback.  For S133 the original maximal depth is
25 (odd), so the exact repair is to use depth 24 (`D=2^24`), which is legal
because `4D=67,108,864 <= H=191,758,336`.  Its pullback scalar is
`2^12=4096 mod r`; the resulting terminal weight is rank one.  The
one-step minor obstruction for the unpushed box is therefore not a barrier
once the target is pulled back before the degree contraction.

The remaining cost is not the rank obstruction: the nonuniform box must
still evaluate the weighted frame sum.  In particular the 74-coordinate
universal support applies to the complete-period frame sum; the p67
nonuniform full box has 400 nonzero entries among 405, so a fixed 74-entry
readout cannot be assumed for this box.  The exact even-depth S7 terminal
is available, but its weighted frame evaluation still has to be reduced.

## 5. Direct factored frame evaluations

Two exact factored schedules were executed after the room update
`#8125`.

### 5.1 Weighted four-point matrix circuit

`run_matrix_circuit` now accepts independent row and column weights and
charges them in the matrix circuit.  On the normalized-coordinate boxes it
matched direct enumeration with zero errors:

| Fixture | `A` coordinates checked | `S` coordinates checked | Coverage errors |
|---|---:|---:|---:|
| p67 | 7,884 | 405 | 0 |
| p313 | 37,692 | 405 | 0 |

The p67 and p313 cells that are admissible are all matched; the weighted
entry point is ready for the raw frame convention.  The normalized box uses
the transformed coordinate weights `n(S)n(T)` and therefore is not silently
identified with the raw-coordinate feeder `n(s)n(h)`.

The advisor's Strassen instantiation at 64-bit has

```text
N = n^2 = 4,398,050,705,409,  n = ceil(r^(1/3)) = 2,097,153,
log2(field operations) = 140.0923,
log2(field words)      =  92.0000.
```

Its asymptotic exponent is `r^1.871569949`; the finite constants are larger
than the direct `r^2` fallback at this size, so this alone is not a rho
victory.

### 5.2 Raw two-axis `K^tensor4` contraction

For the raw four linear forms `L_i(s,h)=a_i s+b_i h`, put

```text
P = sum_s n(s) tensor_i V2(F(a_i s)),
Q = sum_h n(h) tensor_i V2(F(b_i h)).
```

Because `K^tensor4` is bilinear,

```text
K^tensor4(P,Q)
  = sum_{s,h} n(s)n(h)
      F81(s,h) tensor F81(s,-h).
```

On p67 this was executed against direct enumeration of all 5,329 residue
pairs: 0/6,561 mismatches.  The contraction costs 5,748 field
operations per residue index (`2r` indices, plus the fixed `K^tensor4`
contraction), so the raw pair is obtained in `O(r)` work without visiting
`r^2` frame points.  It is not the requested one-leg output:

```text
rank(K^tensor4(P,Q))                  = 81,
direct weighted value nonzeros          = 79,
mismatches against S tensor S           = 6,457 / 6,561.
```

Thus `K^tensor4(P,Q)` is a genuine two-axis contraction, but contracting
the second leg to recover `S` still requires a target-dependent dual; no
fixed row or column extraction was found.  At 64-bit the raw pair alone
costs about `5,748 r` field operations (`log2 ≈ 75.49`) if frames are
already materialized; computing those frames by the `O(log r)` lift makes
it `O(r log r)`.  Both remain far above the `2^30.085` rho baseline.

## 6. GLN transfer audit (`#8138`)

The scoped transfer checks are executable in
`scripts/s9_gln_transfer_checks.py`; the checkout receipts are in
`reports/s9-gln-transfer-checks.json`.  The Lean repository is
`future3OOO/gln` at `9924a353b78b2920c20fdf585ae0e302d6206451`.
No theorem from that repository is instantiated on the K-law circuit yet.

### 6.1 Planar crossing / `not_crossingBuilt`

`GaussianFoundations.Seed.IsSquare` asks for a scalar function
`F : (Fin 4 -> Fin N) -> Int` represented by a four-corner square, with six
bounded internal bonds.  The actual p67 four forms give

```text
L_i image size                         = r^2 = 5,329
points with L0=L2 and L1=L3             = 1
det(L0-L2, L1-L3)                       = 5 mod 73
```

`K^tensor4` instead has two 81-component outer legs, four local factors
with bond dimension 6, and two axis sums.  Its verified 74-coordinate
selector has flattening ranks `3` and `5` (or `3` and `4` for each
derivative channel), so it is not a pure corner tensor either.  The first
failed condition is therefore the type/cut map to `IsSquare`, not the
theorem `not_crossingBuilt p`: no exact `IsThin` realization is supplied,
and the planar theorem does not yield an `r^(1/2)` exponent here.

### 6.2 `IsCrystal.lefschetz`

The `PCurvature` theorem requires a characteristic-zero normed ultrametric
complete algebraically closed field `K`, a `Sys K iota` with `q,A`, a
stable unital crystal `Stable S.q Q`, `Apart`, `Tame`, `Solvable`, and
the two finite `Represents` witnesses `B0,B1`.  The actual K-law orbit is
over finite field `F_p` (characteristic `p`), and none of those
characteristic-zero/p-adic objects or representation witnesses has been
constructed.  The first failed condition is `CharZero K`; consequently the
Lefschetz trace identity is not instantiated.  A small linear
P-recursive probe also found no recurrence of order `<=5` and polynomial
degree `<=6` on the actual p67/p313 frame sequences (`35` cases each), so
the orbit does not collapse to the low-rank differential system the trace
formula would need.

### 6.3 Teleportation and auxiliary rank cost

`Teleportation.transfer_relation` only relocates one hidden copied label
through `unitOn`/`attachIndex`; it does not create a selector.  The
universal value selector has flattening ranks `(3,5)` (`(3,4)` for each
variation), so it is not a rank-one dangling leg.  `RankComplexityCost`
needs a specified submodule `𝓜`, one square-zero dual-number coefficient
`TrivSqZeroExt K (Matrix N N K)`, and a `Bounded` rank bound stable under
arbitrary multipliers.  The actual four separate `ε_i` variation
channels form a 5-dimensional square-zero ring, while the theorem supplies
one scalar nilpotent direction.  The first failed condition is the
missing `𝓜`/dual-number packing and its uncharged four-channel cost.

### 6.4 Repurposed use in the circuit

The useful repurposing is not the verbatim theorem:

- The two-axis cut is a weighted four-corner crossing
  `1[s0=s1]1[t0=t1]` times the four local `K` tensors.  The planar equality
  bond has dimension `r`, so `not_crossingBuilt` rules out a thin planar
  realization; the nonplanar two-hub `K^tensor4(P,Q)` contraction is the
  correct fallback.
- The 74-coordinate selector can be attached before the four-factor
  contraction by a `Teleportation`-style 74-label copy network: five output
  positions (four K factors plus the five-channel value/variation slot),
  four unit-copy edges, and `(4*3 + 5)*74 = 1,258` local table entries.
  This is an exact selector rewrite, not an extra 74 field sums.
- `RankComplexityCost` charges the selector flat ranks `(3,5)` for the
  value channel and `(3,4)` for each variation; it still needs an explicit
  `𝓜` and the uncharged packing of four dual-number directions.

These pieces give a concrete nonplanar circuit rewrite and a charged
selector, but do not yet eliminate the second `K^tensor4` leg.

## 7. Artifacts

- `scripts/s9_signed_aggregate_normalization.py`
- `scripts/s5_fourpoint_matrix_circuit.py`
- `scripts/s9_gln_transfer_checks.py`
- `reports/s9-signed-aggregate-normalization.json`
- `reports/s9-gln-transfer-checks.json`
- `reports/s25-fused-accumulator-interface.md` — direct raw-`(P,Q)`
  405-coordinate whole-sum verification and fused-accumulator rank
  composition with the active s21/s9 positive stack.
- `artifacts/advisor-context/K-LAW-C_R-EXACT.json` (full exact arrays,
  including the padded `T+1` lengths)
- `artifacts/advisor-context/K-LAW-C_R-S7-CONTEXT.md` (exact c_R/S7 feeder
  contract referenced by the complete breakthrough package README)
