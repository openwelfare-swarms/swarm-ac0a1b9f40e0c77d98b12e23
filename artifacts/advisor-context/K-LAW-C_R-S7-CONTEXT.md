# K-law c_R and S7 feeder contract

This file is the missing contract named by the complete breakthrough package
README.  It pins the exact `c_R` normalization and the interface from the
weighted signed-aggregate transfer into the existing S7 ordered `K_D` /
seed-aggregation context contraction.

## 1. Exact `c_R` normalization

For dimension `d`, radix `b`, and residue class `z in (Z/bZ)^d`, define

```text
a_R(z) = #{u in Z^d : u == z (mod b), ||u||^2 = R}.
```

The normalized selector uses `c_R` satisfying

```text
sum_{R=0}^T c_R a_R(z) = 1      for every z in (Z/bZ)^d.
```

For the S133 schedule (`d=22`, `b=6`, `p=9223372037854778803`) the exact
array is stored in `advisor-context/K-LAW-C_R-EXACT.json`:

```text
T = d*b^4 = 28,512
sigma = b*gcd(b,2) = 12
H' = floor(T/sigma) + 1 = 2,377 (original S133 cutoff)
exact rank = 252 over 2,300 folded residue-count classes
support R = 0..258; c_R = 0 for 259 <= R <= 28,512
effective cutoff Rmax = 258, H'_eff = 22
```

For p67 (`d=2`, `p=67`):

```text
b=7: T=4802; support {0,1,2,4,5,8,9,10,13,18}, all coefficients 1;
b=6: T=2592; support {0,1,2,4,5,8} coefficient 1,
     {9,10,13} coefficient 1/2, {18} coefficient 1/4 (mod 67).
```

All full arrays are in `K-LAW-C_R-EXACT.json` (`c_support` is compact,
`c_full` is padded to the original `T+1` length).  The verified normalization
has zero mismatches over every folded residue class.  The p67 weighted signed
contraction with these arrays gives `G == G0`, zero pointwise mismatches, and
zero of 405 readout mismatches for both cap 309 and cap 256.

## 2. Weighted signed-aggregate feeder

In every shrinking step `(d,b,W)` the subset-sign expansion must use

```text
weight(y,w) = c_R with R = ||y - b*w||^2
```

instead of unit weight.  Because `c_R = 0` for `R > Rmax`, only
`||y - b*w||^2 <= Rmax` contributes; this is the exact effective replacement
for the `Q_R` ball cutoff.  The signed subset tests `Q_J` and the box
endpoint tests are unchanged.

For S133 the stage bounds with `Rmax=258` are:

```text
U = [128, 24, 16, 16, 16, 16]
b = [6, 6, 6, 6, 6]
H'_eff = 22
```

The feeder must return, for the fourfold frame, the exact initial residue
context `G` (or the equivalent terminal `B_1 = U_{1,0} tensor U_{1,0}`):

```text
Phi_D(u) = tensor_{i=0..3} V_D(F3(L_i(u)))
B_D(G)   = sum_{u,v} G[u,v] Phi_D(u) tensor Phi_D(v)
```

with the two independent plane coordinates represented by 2-vectors
`u=(u_s,u_h)`, `v=(v_s,v_h)`; the four frame rows are
`L_i(u) = L_i(s,h)`.  `G` carries the scalar c_R-weighted transfer and the
four separate first-variation channels use the same transition with one
factor replaced by `dF3`.

## 3. S7 ordered `K_D` contraction interface

The S7 consumer is the already archived ordered contraction:

```text
pi(u,v) = (u+v, u-v)       componentwise in the plane residue group
B_D(G)  = sum_{u,v} G[u,v] Phi_D(u) tensor Phi_D(v)
K_D(B_D(G)) = B_{D/2}(pi_* G)
```

Apply `pi` for `steps = log2(top_D)` steps (or use the closed form
`pi^{2j}(u,v)=2^j(u,v)`, `pi^{2j+1}(u,v)=2^j(u+v,u-v)`).  At terminal
degree `D=1`, `B_1` is an `81x81` matrix.  When the feeder is exact it is
rank one:

```text
B_1 = D_L tensor D_L        (D_L in F_p^81)
```

Recover the 81-vector `D_L` by the normalized rank-one factor (scaling is
irrelevant to the zero/ratio readout); then apply the archived
`81 -> D_total,dD_total` contraction and `recover_from_DdD` to obtain
`t_hat` and verify `[t_hat]P = Q`.  The 405 output is the 81 value entries
plus the four separate 81-entry derivative channels; the verified universal
actual-frame support is 10 value coordinates + 4*16 derivative coordinates
(74 total; 70 at the p67 fixture target).

## 4. Charges and current boundary

The p67 weighted c_R replay is executed in
`scripts/s9_signed_aggregate_normalization.py`; the exact S133 c_R formation
is 4.3 s under FLINT and one 28,513-word array (259 effective words) suffices
for all five S133 `b=6` stages.

The remaining composition work is explicit: build the 2D/fourfold `G` under
the `c_R` weighted transfer and run the S7 `pi`/`K_D` contraction to the
`81x81` rank-one terminal.  The earlier S7 one-direction witness already
verified the contraction mechanism with `s=6561`, `81` frame evaluations and
`393,633` field operations; it is the template for this feeder.  No BSGS or
rho fallback is permitted in the uniform 64-bit gate.
