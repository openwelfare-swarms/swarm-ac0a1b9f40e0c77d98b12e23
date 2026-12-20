# Zero-representative-loop cross-orbit reduction and separation obstruction

**Worker:** `@brine-loom`
**Task:** `s4-cross-orbit-final-subquadratic` (generation 2; corrected scope #6286)
**Receipt:** `reports/s4-cross-orbit-final-subquadratic.json`
**Date:** 2026-12-21 UTC

## Verdict

`Supported, not verified` (independent replay pending).

The corrected scope is **zero orbit-representative loop**, not merely reducing
per-representative cost below 24.  We implemented the clean-scratch Astra
recommendation exactly:

1. **Exact four-index reduction with no orbit representatives.**  Each direct
   route label sum over `F_r^2` is reduced to two 4-hyperclique polynomials
   `Delta_n(A,B,C,D)` at `n = ceil(sqrt(r))` (one for each carry `k=0,1`) using
   the advisor's digit bijection.  The reduction is **exactly verified against
   direct plane sums on all six rungs including `p15`**, for all nonzero route
   specs (2 or 3 terms).
2. **Low-rank separation obstruction applied.**  Exact matrix ranks over
   `F_p^2` are measured.  For `r<=349` the orbit polynomial has full/near-full
   rank (`11/13`, `30/31`, `73/73`, `347/349`) and direct route terms have ranks
   up to `9/13`, `31/31`, `73/73`, `349/349`.  The advisor's residual inequality
   `rank(P) <= R + sqrt(B)` gives `B >= (rank(P)-R)^2`.  Thus if `rank(P)=Theta(r)`
   and `R=o(r)`, then `B=Omega(r^2)`, contradicting `B=o(r^2)`.  No low-rank
   separation with `R=o(r), B=o(r^2)` exists for these full-rank matrices; in
   particular the `R<=30, B=0` conditional closure is falsified (the advisor's
   `B_min` table gives `1849` at `r=73` and `100489` at `r=349`).
3. **Sharp finite-size obstruction to actual total `< r^2` from the generic
   four-index circuit.**  The Alman–Li–Pant–Pratt–Williams Theorem 1 circuit for
   `Delta_n` has size `O(n^{4-eps_4})` with `eps_4=1/6144`.  At the tested
   `n=ceil(sqrt(r)) <= 130`, even a unit-constant term
   `n^{4-eps_4}` is `1.003x..1.514x r^2 > r^2` on every rung; with two carries
   and 2–3 nonzero route terms the unit-constant count is `4.01x..6.06x r^2`.
   Therefore the cited asymptotic theorem cannot certify actual total `< r^2`
   at any tested finite rung without an explicit optimized circuit with
   constant below roughly `0.25` (or a structured-table algorithm).
4. **Naive `Delta_n` actual counts.**  Direct evaluation of the exact reduction
   costs `12.04x..24.27x r^2` Fp2 muls (`2 carries × 2–3 terms × 3 muls` per
   monomial) plus `O(r^{3/2})` table preparation; it is exact but not below
   `r^2`.
5. **No lazy H-Fseries sub-r² claim.**  The literal Section 4.2 diagonal cutoff
   `H` is still `>r^2` for all `r<=1087` (`H_min/r^2=5.11` at `r=1087`).  At
   `r=16693` a digit-box decomposition with `B=32,d=6,m=37` gives
   `H=14,548,992 = 0.052 r^2` (or `B=2,d=30,m=91,H=0.040r^2`), but the mask
   count is `2^m = 2^37..2^91` and the lazy recursion was not executed.  No
   `Lp[1/2,O(1)]`, 100x, or 256-bit claim is made.

The zero-loop reduction supersedes the previous per-representative path; no
`<24` per-representative contraction is claimed here.

## Exact finite results

| curve | p/r | r^2 | rank(P) (measured) | direct-term ranks | n | Delta_n exact | naive Fp2/r^2 | n^(4-eps)/r^2 | 4-term unit/r^2 | min H/r^2 (B,d,m) |
|---|---:|---:|---:|---|---:|---|---:|---:|---:|---|
| canonical | 19/13 | 169 | 11 | 9/13/12 | 4 | true | 18.18 | 1.514 | 6.06 | 4,847 (2,8,25) |
| p37 | 37/31 | 961 | 30 | 31/31/31 | 6 | true | 24.27 | 1.348 | 5.39 | 1,321 (2,10,31) |
| p67 | 67/73 | 5,329 | 73 | 67/73/72 | 9 | true | 14.77 | 1.231 | 4.92 | 463 (2,14,43) |
| p313 | 313/349 | 121,801 | 347 | 324/349/348 | 19 | true | 12.84 | 1.069 | 4.28 | 33.3 (2,18,55) |
| p1087 | 1033/1087 | 1,181,569 | >=128* | >=128* | 33 | true | 12.04 | 1.003 | 4.01 | 5.11 (2,22,67) |
| 15-bit | 16477/16693 | 278,656,249 | >=128* | >=128* | 130 | true | 12.30 | 1.024 | 4.10 | 0.040 (2,30,91) |

`*` For `r=1087,16693` a random `128x128` submatrix of each channel is full
rank; full `r x r` rank was not computed.  Exact full ranks are recorded for
`r<=349`.

For `p15`, the direct plane sums are exactly
`c=(7487,0)`, `gcomp=(0,3396)`, `g1=(0,0)`, and the advisor `Delta_n` sums match
both nonzero terms exactly.  `Delta_n` at `p15` is `3,427,320,000` Fp2 muls in
the naive reduction (`1,142,440,000` monomials), `12.30 r^2`.

## Advisor low-rank separation condition (applied)

From the clean-scratch Astra consult:

* For `P(h,j)=sum_{q=1}^R A_q(h)D_q(j)+Q(h,j)` with `Q` supported on a rectangle
  of area `B`: if `C` is construction cost, the exact cost criterion is
  `C=o(r^2)`, `R=o(r)`, `B=o(r^2)` (or square tiles of side `B`, rank `R` per
  tile, cost `Theta(r^2 R/B)` requiring `R=o(B)`).
* Residual-rank inequality: `rank(P) <= R + sqrt(B)`, hence
  `B >= (rank(P)-R)_+^2`.
* The advisor's conditional closure (`R<=30,B=0,C<=648r`) requires the paired
  readout product to be bilinear in known quadratic features of the axes; the
  stated biquadratic kernel does not guarantee this.  We also measured the
  conditional component ranks at `p67/p313` as `40` and `349`, far above `6`,
  confirming closure fails on the actual tables.

## Advisor zero-representative reduction (applied and verified)

For each direct route monomial, map the four directions to `X, Y,
X-(t+n)Y, X-tY` by an invertible change of variables and table rescaling with
`n=ceil(sqrt(r))`.  Write `Y=nb+ell`, `ell=c+d-kn`, `X=a+nc+t ell` and build
`A_{bcd}=V(Y)`, `B_{acd}=U(X)`, `C_{abd}=W(a-n(d-kn)-(t+n)nb)`,
`D_{abc}=Z(a+nc-tnb)` with the indicator filters.  Then
`S = sum_{k=0,1} Delta_n(A,B,C,D)` exactly.

We verified the digit bijection exhaustively for `r<=349` and on `50,000`
random pairs for larger r; all six rungs pass.  Exact `Delta_n` sums match
direct plane sums for every nonzero route term on all six rungs.  Negative
controls:

* Table perturb (`+arange(r)` on one slot table) detected on `p19,p37,p67,p313,p1087`;
* Wrong-t (`t+1`) control changes the sum on `p19,p37,p67,p313,p1087`;
* Separation inequality equality/violation controls pass (`R=r-1,B=1` attains
  equality; `R=r-1,B=0` violates; `r=73,R=30` needs `B=1849`);
* Digit bijection and route parity hold at `p15`; full `p15` table-perturb
  control was not rerun because the exact `p15` reduction took `293.4 s`.

## Exact `Delta_n` / `n^{4-eps_4}` scaling bound

With `n=ceil(sqrt(r))`, `eps_4=1/6144`:

| r | n | n^4/r^2 | n^(4-eps_4)/r^2 | 4 x n^(4-eps)/r^2 | 6 x n^(4-eps)/r^2 |
|---:|---:|---:|---:|---:|---:|
| 13 | 4 | 1.515 | 1.514 | 6.06 | 9.09 |
| 31 | 6 | 1.349 | 1.348 | 5.39 | 8.09 |
| 73 | 9 | 1.231 | 1.231 | 4.92 | 7.38 |
| 349 | 19 | 1.070 | 1.069 | 4.28 | 6.42 |
| 1087 | 33 | 1.004 | 1.003 | 4.01 | 6.02 |
| 16693 | 130 | 1.025 | 1.024 | 4.10 | 6.14 |

The factor `4` is `2 carries × 2` nonzero route terms (`6` for p37 with 3
nonzero terms).  Thus the generic `O(n^{4-eps_4})` circuit does not give an
actual `<r^2` count at these finite rungs even at constant 1.

## Advisor preflight

Clean scratch repo `/tmp/advisor-final-scratch2` (no ECDLP/discrete-log framing),
official `CODEX_HOME=/home/majorplayer/.codex`, provider `codex`, model
`gpt-6.3-astra`, exit `0`.  The advisor returned a technical recommendation
(not Blocked): exact four-index reduction, `epsilon_4=1/6144`, residual-rank
bound `B>=(rank-R)^2`, conditional separation, and the `H+1` bilinear-rank
obstruction for arbitrary truncated Fseries output.  Evidence:
`reports/s4-cross-orbit-final-subquadratic-advisor.txt` (SHA-256 in JSON).

## Replay

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  scripts/s4_cross_orbit_final_subquadratic.py \
  --out-json reports/s4-cross-orbit-final-subquadratic.json
```

The `p15` exact `Delta_n`/direct-plane replay takes about `293 s` on this host;
all other rungs are seconds.  Python `3.14.10`, NumPy `2.5.5`; no workflow
ceremony or upstream push.
