# s69-quotientnative-secp256k1

Status: **Verified controls p19..p313; exact secp256k1 lift/K6/dual K-law; exact diagonal symmetry H order 6 and full G order 24; exact orbit 405 contraction; full-box r^2 scan still required (no scalar recovery claimed).**

## Controls

| curve | r | sym order | orbits | fullbox vs ref mismatches | H16/H40 buckets | [405,37] blocks | t_hat | clean [t]P=Q | orbit 405 |
|---|---:|---:|---:|---:|---|---|---:|---|---|
| canonical_p19_r13 | 13 | 6 | 29 | 0 | 61/137 | 4/4 | 7 | True | True |
| larger_p37_r31 | 31 | 2 | 481 | 0 | 61/137 | 4/4 | 12 | True | True |
| larger_p67_r73 | 73 | 6 | 889 | 0 | 61/137 | 4/4 | 3 | True | True |
| larger_p313_r349 | 349 | 6 | 20301 | 0 | 61/137 | 4/4 | 17 | True | True |

## secp256k1 lift and symmetry

- init wall: 0.177672 s; K6 nonzeros: 48; K6 K-law: True; dual K-law: True.
- diagonal scaling group H order: 6; multipliers: ['0x1', '0xfffffffffffffffffffffffffffffffebaaedce6af48a03bbfd25e8cd0364140', '0xac9c52b33fa3cf1f5ad9e3fd77ed9ba4a880b9fc8ec739c2e0cfc810b51283ce', '0x5363ad4cc05c30e0a5261c028812645a122e22ea20816678df02967c1b23bd73', '0x5363ad4cc05c30e0a5261c028812645a122e22ea20816678df02967c1b23bd72', '0xac9c52b33fa3cf1f5ad9e3fd77ed9ba4a880b9fc8ec739c2e0cfc810b51283cf'].
- full linear-form symmetry group G order: 24; Burnside orbits: 558658663747608212482251041591910255307467670858912588380705295710761875109828805433807390707420422777818686672070136635871547888568873191635314703461233.
- H representatives: 2234634654990432849929004166367641021229870683435650353522821182843047500439315221735229562829681691111274746688280546543486191554275492766541258813844929.

## Public 405 orbit contraction

- all exact: True; total mismatches: 0.
- per-representative median wall: 0.445295 s; total full-box estimate: 9.950716e+152 s.

## Full-box formula and first missing map

out405 = T(0,0) + sum_{O in (Z/r)^2\{0}/H} sum_{c in H} Sym_c(T(rep_O)), with T(h,j)=tensor_f C(L_f(h,j)), L_f(h,j)=(av[f]h+aw[f]j, bv[f]h+bw[f]j) mod r, |H|=6, H={1,-1,lambda,-lambda,lambda^2,-lambda^2}; value channel scales by D_c^{tensor 4}, derivative channels by the exact log/cocycle law dC(cT)=3(c*l(T)+L0(cT))*C(cT)+C0(cT)*vec(cT).

A sub-r^2 aggregation of the diagonal-orbit sum: evaluate S = T(0,0) + sum_{O} sum_{c in H} Sym_c(T(rep_O)) in O(poly(log r)) field operations without visiting the (r^2-1)/6 nonzero orbit representatives. The interval [2^69,2^70) constrains t (the 1-D collapse parameter beta=t), not the plane-pair index (h,j); restricting (h,j) to any proper sub-box changes the 405 tensor and fails to recover t (p19: only full 13x13 recovers t=7; 2x2, 7x7, 13x7, 7x13 and the literal interval box [4,8)^2 fail). An interval-restricted sum on secp256k1 would still have 2^138 pairs, far above the 20,958,540,544-update baseline.

## Scalar recovery

- secp256k1 algebraic recovery: False (Full-box 405 aggregation on secp256k1 still requires (r^2-1)/6 ~ 5.6e152 orbit representatives; no sub-r^2 aggregation map is known. No scalar recovery is claimed from the public-plane one-orbit 405 tensor.)
- clean-process known-t public-input control: True
- baseline: 20958540544 updates / 735.098 s.

Receipt: wall 55.856 s, peak RSS 326916 KiB, script sha256 6e3cbc257bfb88401f6c6b356c37267ed95bddcb680113b289578717de894521.
