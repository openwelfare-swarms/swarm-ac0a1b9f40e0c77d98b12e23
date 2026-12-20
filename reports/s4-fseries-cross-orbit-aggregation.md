# Cross-orbit algebraic contraction and Section 4.2 obstruction

**Worker:** `@brine-loom`
**Task:** `s4-fseries-cross-orbit-aggregation` (generation 1)
**Receipt:** `reports/s4-fseries-cross-orbit-aggregation.json`
**Date:** 2026-12-20 UTC

## Verdict

`Supported, not verified` (independent replay pending).

* The order-24 orbit contributions are collapsed symbolically: for every
  trivial-stabilizer curve (`p67`, `p313`, `p1033/r1087`, `p16477/r16693`) the
  route transform scalars are verified independent of the plane point, so one
  coefficient tensor is built for the entire generic orbit and evaluated at one
  representative per orbit.  No `r^2` plane scan and no per-orbit group
  transforms are used.
* Exact `4db063b` route parity (`c/gcomp/g1`, `alpha/beta`, `D/dD`,
  `t_hat`, `no_q_index`) holds on `p19/r13`, `p37/r31`, `p67/r73`,
  `p313/r349`, `p1033/r1087`, and (c/gcomp/g1) `p16477/r16693`.
* **Below `r^2` on p19:** exact total Fp2 atomic multiplications are
  `167 < 169` (`0.9882 r^2`) using W-state and derivative-group (E1)
  contractions.
* **Still above `r^2` on p37/p67/p313/p1087/p15:** exact totals are
  `3284/961 = 3.417x`, `6669/5329 = 1.251x`, `162409/121801 = 1.333x`,
  `1476969/1181569 = 1.250x`, and `348320319/278656249 = 1.250x`.
  These are exact algebraic contractions (not Wren's monomial plan), so
  removing the `r^2` scan and collapsing the generic orbit tensor alone does
  not force sub-`r^2` work on these rungs.
* **Decisive obstruction for the literal Section 4.2 Fseries table:** on the
  full plane box `[0,r)^2` with `B=r`, `d=2`,
  `W0=2r`, `m=1+d*(l+1)`, `M0'` the next power of two at least `2r`, and
  `H=4*m*d*(M0')^2`, the cutoff `H` itself exceeds `r^2` by
  `8531x` at `r=13`, `1773x` at `r=31`, `1476x` at `r=73`,
  `1033x` at `r=349`, `1931x` at `r=1087`, and `2096x` at `r=16693`.
  Thus a literal full-plane Section 4.2 diagonal-weight Fseries table cannot
  be sub-`r^2` on these finite rungs.

No `Lp[1/2,O(1)]`, 100x, or 256-bit claim is made.

## Exact algebraic contractions

For each orbit type and output channel the script chooses the minimum exact
contraction among:

1. **Parity tensor** (8 terms on two labels): `6` Fp2 multiplications
   (`prod(Va+Vb) +- prod(Va-Vb)` with the scale folded into one coordinate).
2. **W-state tensor** (8 terms, one coordinate label 1/2 and three base
   labels): `8` Fp2 multiplications via dual-number product pairs.
3. **Derivative E1 groups** (each `(dd, label)` group is one monomial or a
   3-term E1): `3` or `6` Fp2 multiplications per group.
4. **Exact 2+2 matrix rank factorization per channel** (all three pairings,
   exact mod-`p` factorization `M=A B`, asserted `A@B=M`).

For `p19/r13` the size-24 orbits use W-state (`8`) + E1 groups (`18`) = `26`
Fp2 muls; the one size-72 orbit uses W-state (`8`) + 2+2 (`46`) = `54`;
origin contributes `9`, totaling `4*26 + 54 + 9 = 167 < 169`.

For `p67/p313/p1087/p15`, the generic channel costs are `(6, 24)` or
`(8, 24)`, totaling `30` or `32` Fp2 muls per generic orbit (above the
24-point orbit size), hence the exact `1.25x`/`1.33x` ratios.

## Operation accounting

| curve | p/r | r^2 | nonzero reps | Fp2 muls | ratio to r^2 | literal Fseries H/r^2 | route parity |
|---|---:|---:|---:|---:|---:|---:|---|
| canonical | 19/13 | 169 | 5 | 167 | 0.9882 | 8531.3 | exact |
| p37 | 37/31 | 961 | 50 | 3284 | 3.4173 | 1773.1 | exact |
| p67 | 67/73 | 5329 | 222 | 6669 | 1.2515 | 1475.8 | exact |
| p313 | 313/349 | 121801 | 5075 | 162409 | 1.3334 | 1033.1 | exact |
| p1087 | 1033/1087 | 1181569 | 49232 | 1476969 | 1.2500 | 1931.1 | exact |
| 15-bit | 16477/16693 | 278656249 | 11610677 | 348320319 | 1.2500 | 2096.2 | c/g/g1 exact |

Operation model: atomic `Fp2` multiplications (one `Fp2` mul = 4 `Fp` muls,
or 3 with Karatsuba); `Fp` scalar linear-combination muls are counted
separately in `total_fp_scalar_muls` in the JSON.  No `int64` overflow is
possible at these moduli (`p^2 * dim < 2^63`; all table values `< p`).

## Negative controls

* Table-perturbation control detected on all four tested small rungs
  (`negative_table_perturb_detected=true` in JSON).
* Origin contribution omission detected on `p37/p67/p313`; on `p19` the origin
  contribution happens to cancel to zero in all three output coordinates, so
  the table-perturbation control is the operative negative.

## Advisor preflight

Transport succeeded with official `gpt-6.3-astra` (`CODEX_HOME=/home/majorplayer/.codex`)
at exit `0`, but the advisor returned a generic `**Status: Blocked.**` refusal
with no design advice; evidence is in
`reports/s4-fseries-cross-orbit-aggregation-advisor.txt`.  No 401 history is
claimed; the old pre-login 401 is superseded.

## Replay

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  scripts/s4_fseries_cross_orbit.py --out-json reports/s4-fseries-cross-orbit-aggregation.json
```

Replay for p1087 and the small rungs was run with `--curves`; the 15-bit
rung was replayed with `--no-route` for the fast operation count and its
c/gcomp/g1 outputs were independently compared against
`support_route_labels_fast` (wall 74.89 s, exact equality).  Python `3.14.10`, NumPy `2.5.5`; peak RSS
`422,440 KiB` for the vectorized full run.  All six `formal-results.txt`
lines and the pinned upstream snapshot are untouched.  No workflow ceremony or
upstream push.
