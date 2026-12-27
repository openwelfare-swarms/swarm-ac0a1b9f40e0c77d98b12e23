# s5-nonlinear-orbit-eval

## Result

**Status: Blocked at the below-`sqrt(r)` gate.** The required weighted
evaluations were executed directly from the nonlinear `Q(Z)` orbit at the
formal sample points, with no full `2r` grade-bin array and no affine/polynomial
state lift:

| Fixture | quotient `m` | sample `T_D` (`D=1,2,4,8`) | Q orbit / state | sample mismatches | `T=1` Psi mismatches |
|---|---:|---|---:|---:|---:|
| p67/r73 | 6 | `15,24,40,59` | 0 / 0 | 0 | 0 |
| p313/r349 | 29 | `36,44,58,234` | 0 / 0 | 0 | 0 |
| p15/r16693 | 1391 | `881,1742,2796,7518` | 0 / 0 | 0 | 0 |

The sample points are the recursive formal levels `D=1,2,4,8`,
\(\alpha=15,36,881\) respectively. The `T=1` specialization is checked
against the frozen `d9ff021` `Psi` oracle. The executable receipt contains the
full 33-coordinate value vector for every fixture, sample, and direct
comparison.

## Nonlinear evaluation method

For each fixture the seed is the actual rank-one state
\[
  Z_1=F(1)\otimes F(i),\qquad Z_{\mu x}=\mathcal Q(Z_x),
\]
advanced with the exact sparse `42M+27A` map.  The 9 words of each state recover
its orbit index without a loop counter: because `F_2(x)` is nonzero off the
origin on all three supplied fixtures, the projective key
\[
  (Z_{0,2}/Z_{2,2},\,Z_{1,2}/Z_{2,2})
  =(F_0(x)/F_2(x),\,F_1(x)/F_2(x))
\]
matches the injective normalized row key.  The recovered indices agree with
the public `mu`-orbit at every step, and every state equals the direct outer
product `F(x) tensor F(i x)`.

For each recovered quotient state, the exact grade-object pair formula is
used.  Writing \(A_c=B_c(x)\), \(D_c=B_c(ix)\), and for the three cube-root
rotations \(u=\omega^j x\), \(v=i u\),
\[
 h=r-\frac{u(r-u)+v(r-v)}r,\qquad
 d_1=|u+v-r|,\qquad d_2=|u-v|,
\]
the contribution at a sample \(T\) is
\[
 T^h\rho^{j e_c}
 \bigl(A_c(T^{d_1}+T^{-d_1})+D_c(T^{d_2}+T^{-d_2})\bigr).
\]
Summing the six paired records per quotient state and adding the origin
correction at coordinates `3,19,27` gives `P_c(T_D)` directly.  No
`L_c(q)` array, interval accumulator, band histogram, or other `2r`-word
grade materialization is formed.

Every sample was independently compared with the all-index direct evaluation
\[
  P_c(T_D)=\sum_{x=0}^{r-1}B_c(x)T_D^{q(x)}
\]
using exact block arithmetic over the supplied frames.  The direct and orbit values
agree in all `4*33` coordinates per fixture, and the direct `T=1` value
agrees with the existing `Psi` oracle.  The direct all-index loop is used only
as the verification control, not as the runtime sample evaluator.

## Charged direct sample ledger

The ledger charges K recovery, rotation/coefficient checks, sample power
setup, projective lookup inversion, Q-orbit steps, state-to-index decoding,
block and rotation construction, all five power costs per paired record, and
the sample accumulation.  The supplied frame table is the public fixture
input; the second row below also charges regenerative state/row work from
`K` plus the seed.

| Fixture | table-input field ops | with K+seed frame recovery | sqrt(r) | below sqrt? |
|---|---:|---:|---:|---|
| p67 | 33,714 | 183,322 | 8.544 | no |
| p313 | 120,319 | 1,248,832 | 18.682 | no |
| p15 | 5,816,935 | 135,206,746 | 129.201 | no |

For comparison, the prior grade-object dense-bin schedule costs
232,791 / 1,703,778 / 278,681,562 field operations.  The direct sample
schedule avoids that dense-bin overhead but remains `O(r log r)` (the power
charges dominate), so it is a charged exact baseline rather than a
sub-square-root construction.

Memory is likewise small but not sublinear: the p15 run retains the supplied
`6r=100,158` frame words, a `3(r-1)=50,076`-word projective lookup, `9(m+1)=12,528`
Q-state words, and 264 scratch/output words.  The grade-bin allocation and
the dense `2r` output allocation are both zero.

## First replayable nonlinear obstruction

For a fixed sample \(T\), let
\[
  G_n(T)_c=\sum_{g\in\Gamma}B_c(g\mu^n x_0)T^{q(g\mu^n x_0)}
\]
be the contribution of quotient state \(Z_n\).  A direct nonlinear
endpoint-potential evaluator of degree `d` would require a polynomial
\(R_T(Z)\) of degree at most `d` with
\[
  G_n(T)=R_T(Z_{n+1})-R_T(Z_n)+c_T
  \qquad(0\le n<m).
\]
If it existed, the full sum would telescope to \(m c_T+R_T(Z_m)-R_T(Z_0)\),
using only the nonlinear endpoints.

On p15 the exact system has 1,391 orbit rows.  All degrees through four fail:

| Degree `d` | feature columns incl. mean | rank `A` | augmented rank | first conflict | nonzero minor |
|---:|---:|---:|---:|---:|---:|
| 1 (affine control) | 10 | 10 | 138 | 11 | 9,828 |
| 2 (first nonlinear) | 55 | 46 | 174 | 47 | 15,727 |
| 3 | 220 | 127 | 255 | 128 | 2,374 |
| 4 | 715 | 271 | 399 | 272 | 14,552 |

For the decisive degree-2 test, the exact left-null certificate has 47
nonzero multipliers, 132 nonzero RHS coordinates, and a nondegenerate
46-row minor of determinant `15,727 mod 16477`.  It satisfies
\(\lambda^\mathsf T\delta=0\) and
\(\lambda^\mathsf T G\ne0\); the complete `lambda` and RHS witness are
stored in the JSON receipt.  Thus no degree-2 scalar potential on the
nonlinear Q state can replace the sample orbit by its two endpoints at p15.
This is the first replayable nonlinear obstruction for the tested
endpoint-potential class.  Degrees 1–4 are identifiable at p15; p67 has only
six quotient rows, and p313 has 29, so their higher-degree potentials are
underdetermined and are reported as controls rather than conclusions.

## Limits

- The obstruction is for bounded-degree scalar endpoint potentials in the 9
  entries of `Z`; it is not a lower bound against arbitrary nonlocal
  algorithms.
- The sample set is the `D=1,2,4,8` recursion used by the executed p67 formal
  route; the same function extends to additional levels without creating
  bins.
- The `K+seed` recovery column is a conservative addendum using the exact
  grade-object row/state ledger; the primary table-input run uses the actual
  supplied frame rows.
- The result is an exact charged baseline and obstruction, not a claim that
  the full formal 256-bit route is below `sqrt(r)`.

## Verification record

The focused workflow probe passes in 11.5 seconds.  All executable checks in
the JSON receipt are zero: Q-orbit state recovery, sample values against the
all-index direct control, the `T=1` Psi oracle, absence of grade bins, and the
p15 degree-2 potential obstruction.  The workflow advisor again returned no
verdict under its cryptanalytic framing, so no advisor approval is claimed.
The follow-up block-sum work corrected the per-step contribution accumulator
to include all three cube-root rotations; the sample outputs and obstruction
status above are unchanged, and the regenerated receipt is `bb58142` plus the
block-sum commit.

## Artifacts

- `scripts/s5_nonlinear_orbit_eval.py`
- `reports/s5-nonlinear-orbit-eval.json`

Reproduce with:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python3 -B scripts/s5_nonlinear_orbit_eval.py --assert-zero \
  --json-out reports/s5-nonlinear-orbit-eval.json
```
