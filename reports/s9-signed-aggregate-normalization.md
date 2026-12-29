# s9-signed-aggregate-normalization

**Status: `c_R` normalization and the weighted p67 signed contraction are
Verified (0/405 mismatch, 0 pointwise mismatches, both cap conventions).
The S133 weighted stage cost drops from `2^147.655` to `2^117.497` for the
stage dot term, but the literal radix endpoint remains `2^141.102` and the
literal frame readout remains `2^133.700`; the uniform 64-bit scalar gate is
still blocked on replacing that `r^2` radix/frame readout with the `K_D`
context contraction.**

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

## 4. Artifacts

- `scripts/s9_signed_aggregate_normalization.py`
- `reports/s9-signed-aggregate-normalization.json`
- `artifacts/advisor-context/K-LAW-C_R-EXACT.json` (full exact arrays,
  including the padded `T+1` lengths)
- `artifacts/advisor-context/K-LAW-C_R-S7-CONTEXT.md` (exact c_R/S7 feeder
  contract referenced by the complete breakthrough package README)
