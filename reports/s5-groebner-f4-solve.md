# Direct Singular Groebner/F4/FGLM experiment (m=5 system)

**Status:** the direct sparse system is **Verified** on p67 and p313 with
Singular 4.4.1.  The p15 system does not complete under the 60-second
monomial-ordering timebox; no p15 Groebner basis, vdim, or final regularity
is claimed.  The target is therefore **Blocked** at p15, not refuted by an
unbounded run.

## System and engine

The experiment uses the exact five-variable m=5 system from Cedar
`9bfdc66` / Wren `412043f`:
\[
P(x_i)=0\ (i=1,\ldots,5),\qquad
F_2(u_1\mid x_1,x_2)=0,\quad F_2(u_2\mid u_1,x_3)=0,\quad
F_2(u_3\mid u_2,x_4)=0,\quad F_2(x_T\mid u_3,x_5)=0,
\]
with the 22-term degree-3 kernel and Wren's coordinate x-fiber bases.
The executable generates Singular ideals directly and saves every `.sing`
script and raw `.log` under `reports/s5-groebner-f4-solve/`.

The installed Singular is `4.4.1`; Sage 10.10 is installed as well, but the
actual experiment runs Singular directly.  `slimgb` is the sparse Groebner
mode with `dp`; `groebner(...,"fglm")` is tested in the lex ordering.

## Completed runs

| run | ideal dim | vdim | GB size | GB terms | max GB deg | Hilbert tail | wall | peak RSS | F4 matrices | dense F4 M/A upper | F4 I |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| p67 `slimgb dp` | 0 | 96 | 84 | 5,763 | 4 | 4 | 0.27 s | 26,008 KiB | 31 | 221,156,170 | 537 |
| p67 `groebner fglm lp` | 0 | 96 | 25 | — | — | — | 1.31 s | 20,464 KiB | 0 | FGLM bound 884,736 | 96 |
| p313 `slimgb dp` | 0 | 162 | 132 | 11,978 | 5 | 4 | 4.42 s | 152,284 KiB | 60 | 5,522,374,313 | 2,214 |

`max GB deg` is the maximum total degree of a reduced basis element;
`Hilbert tail` is the highest nonzero degree in Singular's simplified
Hilbert series numerator.  For p67/p313 the affine quotient has dimension
zero and respectively 96/162 field-valued solutions over the algebraic
closure.  The FGLM run gives a 25-element lex basis for p67.

The M/A columns for the completed F4 runs are explicit **dense row-reduction
upper bounds** obtained from the `option(prot)` F4 matrix records
\((R,K,C)\): \(M+A=KRC\) each and \(I=K\), with \(R\) input rows,
\(K\) rank, and \(C\) irreducible+reduced monomials.  They are not
FLINT/Singular internal multiplication counters; the raw matrix records and
logs are saved for independent replay.  The FGLM row is a separate
conservative \(\operatorname{vdim}^3\) M/A bound with `vdim` pivots.

## p15 60-second ordering experiments

Four sparse `dp` orderings were run in parallel, each capped at 60 seconds:

| variable ordering | return | wall | peak RSS | completed F4 matrices | partial protocol M/A bound | partial I |
|---|---:|---:|---:|---:|---:|---:|
| `x1,x2,x3,x4,x5,u1,u2,u3` | timeout 124 | 60.4 s | 1,359,872 KiB | 75 | 2,250,007,401 | 858 |
| `u1,u2,u3,x1,x2,x3,x4,x5` | timeout 124 | 60.2 s | 1,143,168 KiB | 80 | 24,508,556,258 | 1,343 |
| `u1,x1,x2,u2,x3,u3,x4,x5` | timeout 124 | 60.2 s | 900,904 KiB | 80 | 25,112,528,865 | 1,351 |
| `u3,u2,u1,x5,x4,x3,x2,x1` | timeout 124 | 60.3 s | 1,164,508 KiB | 80 | 20,633,839,180 | 1,372 |

These are **partial** protocol bounds up to timeout, not completed Groebner
bases.  The p15 ideal is structurally zero-dimensional because each
\(P(x_i)\) is monic of degree 8, but Singular did not finish a basis on any
of the four orderings within 60 seconds; no p15 `vdim` or final degree of
regularity is reported.

## Five-minute extension (x-first ordering)

The cleanest partial ordering (`x1,x2,x3,x4,x5,u1,u2,u3`, the least partial
protocol work) was rerun with a 300-second cap and saved as
`p15_slimgb_x_u_dp_300s.log` / `p15_x_u_300s_summary.json`.  It **still
timed out**: `returncode=124`, wall `300.14 s`, peak RSS `3,568,168 KiB`,
80 completed F4 protocol matrices, and a partial dense F4 upper bound of
`48,241,038,019` M and `48,241,038,019` A (`1,273` pivot inversions).
No `METRIC`, `vdim`, or final Hilbert/regularity was reached.

Thus a five-minute cap does not rescue this p15 `slimgb`/dp formulation;
the basis continues to grow in both degree/column count and memory rather
than closing.

## Verdict

- **p67/p313 sparse Groebner-FGLM experiment:** Verified; exact ideal
  dimensions 0 and vector-space dimensions 96/162.
- **p67 FGLM:** Verified lex conversion to 25 basis elements in 1.31 s.
- **p15 within 60 s per ordering:** Blocked for all four `slimgb` orderings
  tried; peak observed RSS reached 1.36 GiB with no completed basis.
- **Sub-square-root Groebner/F4 claim:** not supported by this experiment.
  No p15 regularity or M/A total is certified until an ordering or
  sparse/FGLM strategy completes.

The reproducible harness is `scripts/s5_groebner_f4_solve.py`; generated
scripts/logs and the machine summary are
`reports/s5-groebner-f4-solve/`.
