# Independent replay of Section-4 formal interval recursion (`0e2c3f7`)

- **Status:** `Verified` finite exact replay on canonical `p=19/r=13`, `p=37/r=31`, `p=67/r=73`; no Lp/100x/256-bit claim.
- **Audited:** `0e2c3f7` (fresh `git archive`, no workspace shortcuts).
- **Exact parity:** all curves `D_dD_formal_vs_4db=true`, `label_interval_vs_direct=true`, `K_exact_independent=true`, `B_orthogonal=true`, `plane_or_witness=true`, `t_hat_matches_t=true`, both negative controls fail (`negative_nonisotropic_ok=false`, `negative_mu_ok=false`), negative residue control mismatch `true`.
- **Section 4 checks:** schedule `W0=2B`, `b=ceil(W^(1/3))`, `W'=ceil(5 W^(2/3))`; standard cutoff `floor(d(4b^2)^2/24)` and tight `floor(d b^3/4)`; choose-step count `l`; residue identity verified for `p=19` at b=3,4,5 in both modes; diagonal `H=4md(M0')^2` matches `H_formula_matches=true`.
- **Smoke / support:** half-lattice smoke gives `301` points and `support_ok=true` on all curves; recursive Section 4 support remains `r^2` (`169/169`, `961/961`, `5329/5329`) with all weights 1 mod p.
- **Receipt:** `reports/s4-formal-interval-recursion-verify.json`.
- **Discrepancy:** timing/RSS is host-dependent; committed report `11.45s/422440KiB` vs fresh replay `15.24s/111128KiB`; counts and exact flags unchanged.
- **Scope limits:** `Fseries` tensor-doubling is not instantiated; no sub-sqrt, 100x, asymptotic, or 256-bit claim.
