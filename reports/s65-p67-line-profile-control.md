# s65-p67-line-profile-control

**Status: advisor root-free line-profile contraction executed on the
actual p67 S133 selector for all 405 value/variation outputs.**

The archived advisor verifier was independently replayed first: its
output was
`PASS: p67 complete and normalized box, 0/405 mismatches each` and
`FAIL: explicit frequency-row budget`. The implementation below tests
the direct contraction alternative that bypasses that failed row.

The artifact `s15-frequency-row-check.zip` supplies the identity

```text
S^w = r^-1 (
  sum_{v,t} P_v(t) Q_v^w(t)
  - P_Sigma Q^w_Sigma
)
```

over the `r+1` projective directions `v=(1,j)` and `(0,1)`. Here
`P_v` and `Q_v^w` are line profiles of the first and second factor
pairs, with the selector weight included only in `Q_v^w`.

For p67 this was implemented with 27-component square-zero pair vectors:

```text
projective directions = 74
selected outputs      = 405
mismatches             = 0
```

The result covers value and all four separate variation channels and
does not form any frequency row, cyclotomic field, frequency orbit, or
FFT/WHT. It is the direct final-contraction primitive required after
the advisor's explicit-row obstruction.

The remaining p64 problem is to contract this spatial line-profile
sum recursively with the radix/K-law, since its direct schedule has
`r+1` directions and `r` profile bins.

The direction contributions themselves do not collapse to a small
symmetry class. For coordinate 80 at p67, the 74 directions give
**44 distinct** inner-product values, and the 73 finite slopes have
Berlekamp–Massey order **37**. Thus selecting only the four form-aligned
directions cannot replace the incidence average; the collapse must
come from the radix/K recurrence over all slopes and bins.

The full direction-contribution matrix has rank **74** over
\(\mathbb F_{67}\): all projective directions are linearly independent
as 405-output vectors. Consequently a p64 circuit that exposes the
direction contributions before summing needs at least `r+1` independent
coordinate functions, already above the gate. A valid radix contraction
must aggregate child products before direction exposure.

Linear radix grouping alone does not compress those blocks. Summing the
finite-slope contribution vectors by residue modulo `2,4,8,64`, and
keeping the infinite direction separate, gives:

| slope modulus | number of child blocks | block rank |
|---:|---:|---:|
| 2 | 3 | 3 |
| 4 | 5 | 5 |
| 8 | 9 | 9 |
| 64 | 65 | 65 |

The ranks are full. Therefore sharing must use the nonlinear K-law
transition on child products; merely grouping slopes and adding their
already-formed 405-output contributions gives no dimensional saving.

After correcting the profile-bin contraction to `P_dir^T Q_dir`, the
high base-64 digit grouping still compresses, but to rank 9 rather than
rank 6:

| high-digit block | finite slopes | minimum completion rank |
|---:|---:|---:|
| 0 | 64 | **9** |
| 1 | 9 | **9** |
| infinite direction | 1 | 1 |

Here completion rank is
`rank([A|B]) + rank([A;C]) - rank(A)` for the prescribed 405 entries,
with the double-variation block unconstrained. Thus a block containing
all 64 low-slope digits needs nine channels rather than 64.

This is the first concrete child-product compression for the spatial
line contraction. It means the radix recursion should carry the
small completed matrix factors of a high-digit block, not its
per-direction 405 vectors. The K transition that constructs these
factorized high-digit blocks for p64 is the next implementation target.

The two high-digit blocks do **not** share their completed spaces:

```text
block-0 completed column rank              = 9
block-1 completed column rank              = 9
combined [M_0 | M_1] column rank           = 18
combined stacked transpose row rank        = 18
```

Each completed block has a full nine-dimensional value projection.
Testing against all ordered K images at actual frame points gives no
match. The canonical right factors have rank 9 and 170/167 nonzero
entries; none of their 27 columns is proportional to a pure
`V2(F(x))` or tangent `dV2(F(x),D(x))` cone.

The earlier rank-6, shared six-state, origin-K match and sparse
preimage claims were artifacts of flattening the full `r×27` bin
profiles in `np.outer`. They are retracted. The corrected child state
has nine components per high-digit block and does not share its column
space with the other block. The next target is the K transition that
constructs these nine-state block factors for p64.

Because each block’s 9-by-9 value submatrix has full rank 9, all
variation entries are fixed linear functions of those value entries.
For both high-digit blocks the script constructs maps

```text
L_q : F_p^9  -> F_p^18  (variation rows)
R_q : F_p^18 -> F_p^9   (variation columns)
```

and verifies exactly

```text
completed 27x27 block = [I_9; L_q] * value_9x9 * [I_9, R_q].
```

The row maps have 161 and 162 nonzero entries; the column maps have
161 and 158. Hence a child block needs to carry only its **9×9 value
matrix (81 entries)**, not the full 405-output state. The fixed maps
recover every derivative channel after aggregation.

All four maps have rank 9. Thus the derivative rows and columns span the
complete nine-dimensional value state in both directions: discarding
the explicit variation blocks before K aggregation loses no linear
information about the supported variation outputs.

The same reduction holds for the **global** p67 line result, not only
for individual high-digit blocks. The final 9×9 value block has rank 9.
Fixed maps

```text
L_final : F_p^9  -> F_p^18  (159 nonzeros)
R_final : F_p^18 -> F_p^9   (162 nonzeros)
```

reconstruct all 405 prescribed value/variation outputs exactly:

```text
selected_entries([I;L] * value_9x9 * [I,R]) = final_405
```

Only the unspecified double-variation block is ignored. Therefore the
p64 radix contraction needs to produce only the **81 value coordinates**;
the four derivative channels are a fixed linear postprocessing of that
value matrix.

Reproduction:

```sh
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/s65_p67_line_profile_control.py
```
