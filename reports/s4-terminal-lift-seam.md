# s4-terminal-lift-seam — exact leaf -> phi46/S seam

- Gate: `s4-terminal-lift-seam`
- Status: Supported, not verified (independent replay pending): exact p19 H16 leaf(D=4968)->phi46/S seam, output-order permutation, 61-bucket/145-term mapping, exact chain-rule J=Jz+Jv reconciliation, S∩im(R) pivot sections, left-nullspace ranks, and full-section zero-row obstruction; no rho/Lp/100x/256b claim.
- Branch: `work/brine-address-modulated-route`; head at run: `0c458c7f0752463730e70de8cee763e1a8129f42`
- Base commit: `0c458c7` (fc9d8c5 reverse-mode tape + Wren d98a5b7 canonical buckets)
- Instance: `canonical_p19_r13` p=19, r=13, H=16, leaf D=4968
- Wall: 99.826 s; peak RSS: 804,776 KiB; threads pinned to 1

## Exact scope table

| scope | buckets | raw terms | distinct final entries | S dim | O_S rank | R rank | R zero rows | S rank on R zero rows |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| mask00 | 13 | 27 | 8 | 42 | 17 | 91 | 273 | 21 |
| global all-mask | 61 | 145 | 50 | 186 | 77 | 455 | 1281 | 93 |

Bucket mapping: 145 raw occurrences, raw z multiset matches Wren per bucket = `True`; distinct final entries = 50; regular final buckets = 61/61; mask00 final jets = 13; all-mask final jets = 61.

## Chain rule, intersection, and left-nullspace reconciliation

| quantity | mask00 | global all-mask |
|---|---:|---:|
| J = reverse-mode 405 x 4968 rank | 147 | 305 |
| Jz = B_raw Z_final rank | 91 | 229 |
| Jv = B_vmap V_final rank | 56 | 240 |
| chain-rule mismatches (J_nat - Jz - Jv) | 0 | 0 |
| S cap im(R) dim | 11 | 51 |
| O_int = Jz(T_int) rank | 11 | 51 |
| J_S = J(T_int) rank | 11 | 51 |
| L rows (left nullspace of O_S) | 388 | 328 |
| dim(im(O_S) cap im(J)) full leaf space | 11 | 51 |
| rank(L J) on full leaf space | 136 | 254 |
| dim(im(O_S) cap im(J_S)) on S cap im(R) | 1 | 6 |
| rank(L J_S) on S cap im(R) | 10 | 45 |
| rank of combined image im(O_S) + im(J_S) | 27 | 122 |
| increment over rank(O_S) | 10 | 45 |
| full-space L Jz / L Jv ranks | 80 / 56 | 178 / 210 |
| rank([A_sum; O]) (shared-sum state + output) | 35 | 105 |
| rank(A_sum) / rank(O_S) | 19 / 17 | 29 / 77 |

`rank([A_sum; O]) = 105` (global; from P_col: 105) is the rank of the augmented shared-coordinate state-sum map plus the output map, not rank(O): `rank(O_S) = 77` globally and `17` for mask00. The exact `rank(O_S)=77` (global) / `17` (mask00) is therefore reconciled against Brine's mask00 `rank(J)=147` and all-mask `rank(J_sum)=305` via the exact chain-rule tables above; `O_from_S` reproduces `O_global`/`O_mask`: True / True.

Exact identities verified (all true in JSON `consistency`):

- `B_global R_global = Jz_all`: True; `B_mask R_mask = Jz_mask`: True
- `R T_int = S_int` (global/mask): True / True
- `Jz T_int = O_int` (global/mask): True / True
- `R_zero_rows` exact reg/pure layout: True (global 1281 = 61x21; mask00 273 = 13x21)
- raw rows of R equal Z_final blocks: True
- left-nullspace checks: `L O = 0` mask/global = True / True; L full row rank mask/global = True / True
- P_col rank 186 (331 source columns), columns lie in S: True; generators in S: 186; raw phi materializations: 145 exact=True
- output value permutation exact (mask/global): True / True

Negative controls:

- wrong output order (no digit reversal) mismatches: mask 114088, global 234858
- swapped bucket blocks mismatches: 13540
- drop Jv mismatches: 34984; drop Jz mismatches: 73504

## Full-section obstruction

`R` is block-diagonal `Dphi(z_b) @ Z_final` in 61x46 Wren order. All p19 final buckets are regular (C != 0), so rows 13 (reg indicator) and 26..45 (20 pure rows) of each 46-block of Dphi are zero: 1281 zero rows globally, 273 for mask00. On those zero rows S_global has rank 93 and S_mask has rank 21. Therefore a full section `T` (4968 x 186 or 4968 x 42) with `R T = S_col` is impossible. We instead deliver the exact pivot sections `T_int` on `S cap im(R)` (51 columns global, 11 mask00) with `R T_int = S_int` verified.

## Final term/key mapping and output order

- Wren natural output vs Brine tape direct output: within each 81 block, reverse the four base-3 digits `(d0,d1,d2,d3) -> (2-d0,2-d1,2-d2,2-d3)`; `J_nat = J_direct[perm, :]` and `direct[k] = wren[rev(k)]`. Verified on bucket values: mask=True, global=True.
- Each of the 61 canonical buckets has exact `key_sha256`, `final_entry`, `final_jet_term_id`, `phi_block_offset` (46 per bucket), `S_b_dim`, and every raw occurrence (`tape_term_id`, `raw_index`, `mask`, `entry_key`, `C`, `W12`).
- `leaf_schema` lists the 36 terminal leaf records in fc9d8c5 `leaf_records` order (D=4968, 4 factors x 2 x 3 x vlen coordinates).
- Matrix shapes: `R_global`=[2806, 4968], `R_mask`=[598, 4968], `Z_final`=[793, 4968], `V_final`=[732, 4968], `S_global`=[2806, 186], `S_mask`=[598, 42], `O_S_global`=[405, 186], `O_S_mask`=[405, 42], `T_int_global`=[4968, 51], `T_int_mask`=[4968, 11], `J_mask_direct`=[405, 4968], `J_all_direct`=[405, 4968], `L_mask`=[388, 405], `L_global`=[328, 405].

## Interface and exact replay

Callable: `scripts/s4_terminal_lift_seam.py::build_terminal_lift_seam(curve, H=16)` returns `matrices` (`R_global`, `R_mask`, `Z_final`, `V_final`, `S_global`, `S_mask`, `O_S_global`, `O_S_mask`, `J_mask_direct`, `J_mask_nat`, `J_all_direct`, `J_all_nat`, `Jz_*`, `Jv_*`, `P_col`, `T_int_*`, `S_int_*`, `J_S_*`, `O_int_*`, `L_*`, `LJ_*`, full-space `LJ_full_*`) plus schema, ranks, consistency, and matrix SHA-256 values. CLI: `python scripts/s4_terminal_lift_seam.py --export-npz /tmp/seam.npz` writes the exact matrices to NPZ.

Command:

```bash
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s4_terminal_lift_seam.py
```

Tool versions: Python 3.14.10, numpy 2.5.5, python-flint 0.9.0. Seed: deterministic exact Fp arithmetic (no RNG).

Scope limits: p19/r13 H16 only; exact finite-field identities; no asymptotic, Lp, rho, 100x, or 256-bit claim; no full 4968x186 section T (`R T = S_col`) exists (zero-row obstruction above).
