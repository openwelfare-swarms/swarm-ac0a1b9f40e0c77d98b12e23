# s2-tensor-compress: exact 81-label tensor compression probe

**Status:** `Verified` for exact equality on the finite `p=19/r=13` instance; no 100x
or asymptotic claim is made.

## Result

A pair-prefix tensor contraction (`outer2` of `(V0,V1)` and `(V2,V3)`, then
`outer2` of the two 3x3 blocks) computes all 81 label values exactly. Each
first derivative is the same 3x3-pair contraction with one factor replaced by
its derivative vector. On `E: y^2=x^3+2`, `P=(4,3)` order `r=13`,
`Q=(8,1)`, plane `t=7`:

- `D` (81 labels) and all `4*81` first derivatives are bit-exact equal to
  the original loop (`D_equal=true`, `dD_equal=true`, including the
  `negative_mu` perturbation).
- `zeros=65`, `simple=32`, `ratio_groups=4` are preserved; the `t_hat=7`
  recovery and `[t_hat]P=Q` check are unchanged.
- Per `(h,j)` pair, multiplications fall from `81*4*(1+4)=1620` to
  `459` (`9+9+81` value plus `4*(9+81)` derivatives): **3.529x** on the D_L
  factor-product term. Adds stay `405` per pair.
- At the earlier 291,670-mul scaffold, replacing the factor loop projects
  `291,670 - 273,780 + 77,571 = 95,461` F2 muls (**3.055x** projection;
  conditional on the unchanged residual).
- Full `solve_public` comparison on the current `93d31dd` scaffold
  (which includes `_solve_K`, 81x81 rank, etale, K-law and derivative
  assertions): **312,981 -> 116,071 F2 multiplications (2.696x)**; all
  observable outputs agree (`zeros=65`, `simple=32`, `multi=33`,
  `ratio_groups=4`, `rank_To=16`, `K_bad_pairs=0`, `derivative_bad_pairs=0`,
  `etale_*` unchanged, `t_hat=7`, `eq_ok=true`, `ok=true`). The K solve
  dominates wall time (~0.3 s of ~0.44 s) and is unchanged by this D_L
  optimization; this is a D_L-algebra win only.

This is genuine exact algebraic compression (multi-linearity of the four
factor product, with pair-prefix reuse), but it is a **~3x** finite-instance
win, not 100x. The 81-label lower bound on the output matrix remains: all 81
values and 324 derivatives are still materialized and accumulated. No
asymptotic or 256-bit extrapolation is made.

## Structural observations on the K bottleneck

- The origin `T_o(k,h)=o(k+h)o(k-h)` has only `16` nonzero `o` entries and
  `256` nonzero entries (rows support sizes 1,2,4,8,16), versus dense `81^2`.
  A sparse `S x S` pair enumeration costs `2*16^2=512` indexing/multiply
  operations vs `6,561` dense products; `rank(T_o)=16`.
- For any translated frame the support size stays 16, so T_c construction can
  be done from support pairs. The rank-16 middle factor gives a factorization
  `T_c G T_d^T = (T_c U)(T_d V)^T` (81x16 factors) if a rank decomposition is
  maintained; that is a candidate K-path compression, but the existing
  `geom_e2e_full.py` does not implement K or D_L tensor contraction, so no
  end-to-end K equality was asserted here beyond T_o diagnostics.

## Reproduce

```
source /home/majorplayer/Projects/owf-curve-setup/env.sh
OMP_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python prototypes/compress_probe.py
```

Probes: `prototypes/compress_probe.py` and `prototypes/compress_solve_public.py`;
the full comparison runs against pinned `93d31dd` copies in
`prototypes/geom_e2e_full_93.py` (K/rank/etale assertions retained). Seed
`20261218`; local equality comparison only, no 100x claim. Script exits 0 and prints JSON with equality flags,
counts, and wall time.
