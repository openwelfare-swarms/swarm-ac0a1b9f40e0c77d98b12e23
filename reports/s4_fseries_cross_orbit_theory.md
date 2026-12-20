# Fseries cross-orbit aggregation: shared T, rank, and cost theorem

- **Task:** `s4-fseries-cross-orbit-theory`
- **Status:** Verified exact shared-T linearity on the 3^4=81-coordinate tensor, coset/stabilizer and rank/cost conditions over small fields, and p19/p37 exceptional partition arithmetic from 782cb79; Supported cost reconciliation with ebdde44/2a32939; shared T alone remains above r^2.
- **Answer:** A shared linear T=sum_g L A_g gives exact cross-orbit aggregation when one T is common to each orbit type (otherwise split T_t); dense merge leaves (m-1)D adds and CP rank <=sum r_a. It is needed for single-application aggregation but not sufficient for sub-r^2: forming 24m+3=r^2+2 entries costs 15(r^2+2)=15r^2+30 Fp muls in the current feeder; next target is cross-orbit Fseries/K4 formation of S=sum X_a.

## 1. Exact shared-linear-map condition

Let a finite group `G` act linearly on a common vector space `W` by
`A_g`, and let `L: W -> Y` be a linear route functional.  For a free
orbit `Gx`, with representative `x`, define

```
T = sum_{g in G} L o A_g
Y_{Gx} = sum_{g in G} L(A_g x) = T(x)
```

Linearity immediately gives
`sum_a T(x_a) = T(sum_a x_a)`.  Thus complete tensors may be
summed before applying one shared `T`; `T` must be the same linear
operator for all orbits in the type.  If per-orbit operators differ,
group by operator type and use separate `T_t`; the most general
single-T condition on the relevant spans is `T_a = T o D_a` for
known linear maps `D_a` applied before the sum.

For a nonfree orbit with stabilizer `H`, the full `G`-sum counts
each distinct orbit point `|H|` times.  The exact distinct-point sum
is over cosets `G/H`: `T_{G/H}(x)=sum_{g in G/H} L(A_g x)`.
Division by `|H|` is allowed only when `|H|` is invertible in the
field; the origin and nonfree types are exceptional and must be
handled separately (p19/p37 have such types).

## 2. Rank and merge condition

For complete tensors `S=sum_a X_a`:
- Dense merge costs `(m_t-1)D` additions for `m_t` vectors
  in a common `D`-dimensional space; applying `T` once costs `qD`
  multiplications and `q(D-1)` additions for `q=dim Y`.
- In CP form, concatenation has zero field cost and retains
  `R_t=sum_a r_a` terms; `0 <= rank_CP(S) <= R_t`.  Rank need not
  collapse, and compression costs extra.  A common factor can reduce
  rank (tested rank 2 -> 1), but independent factors retain rank 2.
- Independent factor pooling is not a linear operation on the
  complete tensor: `otimes_f(sum_a v_{a,f})` creates all cross-orbit
  terms, not `sum_a otimes_f v_{a,f}`.

## 3. General cost formula (advisor #6238)

```
C = C_setup
  + sum_t [ sum_{a in t} F_a + M_t + C_{T_t}(S_t) ]
  + (k-1) q
```

`k` is the number of operator types; `C_setup` includes building the
24 precomposed matrices and costs at least `23*q*D` additions
(excluding composition);
left-associated rank-one formation costs `d1*d2 + d1*d2*d3 + D`
multiplications; dense merge/application costs are above; CP merge
keeps `R_t=sum r_a` terms.  In equivalent route-call units for `m`
free orbits plus origin, the break-even inequality is
`B+E < 24m+1`, i.e. `E < 24m+1-B`.  In exact entry units the
generic j0 origin contributes 3 entries, so the charge is `24m+3`
with origin kept exceptional.  In the geometric j0 tensor, each of
the four ternary factors gives `D=3^4=81` coordinates and `q=3`
route outputs; keeping all five channels makes `D=5*81=405`.

**Actual-count reconciliation:** shared `T` reduces the
`21|G|m=21r²` transform-scalar part to `O(1)`, but the current
fast evaluator still forms `24m+3 = r²+2` required entries at `15`
Fp multiplications per entry: `15(r²+2) = 15r²+30`, plus merge.
Therefore shared-`T` aggregation alone is still above `r²`;
cross-orbit formation of `S=sum X_a` (Fseries/K4 recurrence) is
required.  The table's entry-formation column is a component lower
bound of the current feeder, before setup, merge, or the residual
`10`-per-orbit term.

| r | r² | m=(r²-1)/24 | current ebdde44 Fp muls | entry formation only | /r² |
|---:|---:|---:|---:|---:|---:|
| 73 | 5329 | 222 | 194073 | 79965 | 15.006 |
| 349 | 121801 | 5075 | 4435595 | 1827045 | 15.000 |
| 1087 | 1181569 | 49232 | 43028813 | 17723565 | 15.000 |
| 16693 | 278656249 | 11610677 | 10147731743 | 4179843765 | 15.000 |

**Exceptional p19/p37 cases (histograms independently verified in
782cb79; arithmetic rechecked here):** these are not covered by the
generic free-j0 table.  p19/r13 has one free orbit of size 72 and four
nonfree orbits of size 24 (stabilizer 3); p37/r31 has 35 free orbits of
size 24 and 15 nonfree orbits of size 8 (stabilizer 3).  Including the
origin, both partition `r²` points.  They require explicit coset sums or
separate `T_t` types and belong in `E` of `B+E < 24m+1`; division by 3
is valid over F19/F37, but the p2 control shows why the field must be
checked.  782cb79 recorded raw evaluator entries 283/2003 vs minimal
155/1673; neither is the generic free-j0 `r²+2` formula.  No executed
aggregation on p19/p37 is claimed here.

| case | p | r² | |G| | nonzero histogram | support orbits | nonfree (stabilizer) |
|---|---:|---:|---:|---|---:|---|
| canonical_p19_r13 | 19 | 169 | 72 | `{'24': 4, '72': 1}` | 6 | `{'24': 4}` (`{'3': 4}`) |
| larger_p37_r31 | 37 | 961 | 24 | `{'8': 15, '24': 35}` | 51 | `{'8': 15}` (`{'3': 15}`) |

## 4. Exact tests and negative controls

- Shared `T` linearity checks on the exact `3^4=81`-coordinate
  four-ternary-factor tensor over F3/F5/F7: all equal and nonvacuous
  (`direct=via_sum`; all 24 permutations checked).  A separate
  negative control confirms that two different `T` operators cannot
  be combined into one shared application.
- Nonfree stabilizer/coset control: p2 has orbit 12 (every distinct
  point occurs twice), and full tensor = `2*distinct` in all 16
  coordinates; distinct sum `1`,
  full sum `0`; division by
  2 fails mod 2; p3/p5 recover the coset sum and satisfy
  `full = 2*distinct`.
- Complementary-factor pooling over F3: dot `0`, product-of-sums `1`;
  true vs pooled tensor differ at 224
  indices (sample index 42:
  true=0, pooled=1).
- Zero-value/unit-derivative control: product `(0, 1)`;
  pruning the zero value loses derivative (`true_sum` vs pruned differ).
- Rank/merge/cost tests: left-outer mults `28`;
  concrete dense merge `32` adds;
  precomputed `T=sum_g L A_g` setup
  `1104` adds and one dense
  application `48` mult /
  `45` add (both equal the direct map);
  output-type combine `3` adds;
  independent CP terms retain rank `2`, and a
  common factor collapses rank to `1`.
- Break-even cases `(B,E,m)=(20,10,2)` (pass) and `(45,10,2)` (fail)
  behave as required.
- p19/p37 exceptional partition arithmetic: `True` (from
  782cb79 histograms; no generic free-j0 claim for these curves).
- Formal-results exact: `True` (6/6 lines).

## 5. Interface/test list for Brine

1. Group orbits by identical linear operator `T_t`; one `T_t` call
   per type, never per representative.
2. Verify `sum_t T_t(x_a) == T_t(sum_a x_a)` on every aggregated
   type before contracting; keep origin/nonfree types explicit.
3. Either materialize dense `S_t` or retain CP terms and report
   `R_t=sum r_a` and any extra compression cost; use actual
   `rank_CP(S_t)`, not an assumed rank one.
4. Charge setup + formation + merge/rank-growth + one `T_t` +
   exceptional types, with the `B+E < 24m+1` (or exact `24m+3`)
   gate.
5. Include both negative controls before routing: complementary
   factors `(1,1,0,0)/(0,0,1,1)` and zero-value/unit-derivative.
6. Do not claim sub-r² until `(setup + sum F_a + merge + T)` is
   actually measured below `r²`; shared `T` alone leaves
   `15(r²+2)` entry-formation Fp muls and at least `24(m-1)`
   sparse merge additions in the current feeder.

## 6. Advisor and receipt

- Advisor response: `reports/s4_fseries_cross_orbit_theory_advisor.txt` SHA-256 `99f9eae4c8c4b098a44b47ce1fa372dfb5b51b9a29bcdf8d5696ef51b1d70f4b`.
- Script: `scripts/s4_fseries_cross_orbit_theory.py`
- Command: `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 python scripts/s4_fseries_cross_orbit_theory.py --write-json reports/s4-fseries-cross-orbit-theory.json --write-md reports/s4_fseries_cross_orbit_theory.md`
- Seed: `None` (deterministic); skips: `0`.
- Tool versions: Python `3.14.10`; platform `Linux-7.3.6-arch1-2-x86_64-with-glibc2.44`.
- Checks: `10/10` passed, `0` failed, `0` skipped.
- Wall: `0.554 s`; peak RSS: `24652 KiB`.
- Formal-results SHA-256: `0eb51e23e50c25f1a9d8641404046b1a5d8fea81b66a65f31c64e49bb3d6eecc` (stdout `0eb51e23e50c25f1a9d8641404046b1a5d8fea81b66a65f31c64e49bb3d6eecc`).
- No sub-r², Lp[1/2,O(1)], 100x, or 256-bit claim without executed
  aggregation.

