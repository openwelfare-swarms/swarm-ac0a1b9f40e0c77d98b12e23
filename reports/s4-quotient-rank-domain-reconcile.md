# s4-quotient-rank-domain-reconcile

Status: **Supported, not verified (independent replay pending): exact p19 H16 reconciliation; extra Brine rank outside Wren fixed-v S/O; strict full-S section obstructed by reg/pure zero rows.**

## Exact p19 H16 verdict

Extra rank is outside Wren's fixed-v lifted S/O image. For mask00, Brine J rank147 vs Wren O rank17: im(J) adds 136 dims outside im(O), im(O) has 6 dims outside im(J), L_mask J rank136; exact decomposition J=Tz(91)+Tv(56). Globally, all-mask Brine J_sum rank305 vs Wren O_S rank77: im(J) adds 254 dims outside im(O), im(O) has 26 dims outside im(J), L_S J rank254; J=Tz(229)+Tv(240). Strict full-S section R T=S_col is impossible (R zero reg/pure rows; obstruction dim31 mask00, 135 global); on maximal reachable S cap im R (dim11/51) J_int still has 10/45 output dims outside O_int from value-factor variation. 105 is rank[A_sum;O], not rank(O); no unresolved 105/147 domain ambiguity.

## Domain table

| object | mask00 (13 jets) | global 61-jet |
|---|---:|---:|
| Wren O rank on S | 17 | 77 |
| Wren rank[A_sum;O] | n/a | 105 |
| Brine J rank | 147 | 305 |
| rank union (O,J) | 153 | 331 |
| increment rank[O T]-rank O | 136 | 254 |
| rank L(O) * J | 136 | 254 |
| J = Tz + Tv exact | True | True |
| rank Tz / Tv / union | 91 / 56 / 147 | 229 / 240 / 305 |
| R rank / zero rows / projection of S on zero rows | 91 / 2481 / 21 | 455 / 1281 / 93 |
| dim(S cap im R) / strict section obstruction | 11 / 31 | 51 / 135 |
| reachable T_int shape | (4968, 11) | (4968, 51) |
| reachable O_int / J_int / L_int J_int | 11 / 11 / 10 | 51 / 51 / 45 |

## Scope and limits

- p19 H16 declared-ball recurrence only; no full-box, 100x, rho, Lp, 256-bit, or evaluator claim.
- Brine fc9d8c5 J_leaf is mask00 only; all-mask J_sum is the extension for the 61-bucket/186-dim S comparison.
- The strict full-186 S section R T=S_col does not exist for the natural executed-branch leaf differential R; maximal T_int on S cap im(R) is given exactly.
- The output ordering between Wren materialize and Brine tape is a fixed digit-reversal permutation within each 81-coordinate grid; aligned in all comparisons.

## Controls / receipt

- output_permutation_alignment_exact: True
- unpermuted_alignment_fails: True
- chain_rule_mask00_exact: True
- chain_rule_all_exact: True
- chain_rule_corruption_detected: True
- section_T_int_exact_mask00: True
- section_T_int_exact_global: True
- section_corruption_detected: True
- Peak RSS: 694768 KiB; wall: 93.227 s; worker wall: 72.293 s.
- Script sha256: `23c66d97e1f4cee443910d61562cd38d2e2fcef8f45f274ffc08b01876bb61f8`
- Brine script sha256: `0f9e9ebdb9a8cf942e5d167d15fbe355707c7d146e0dcd3a07056e413f7ec8f1`
