# s4-preaggregation-binary-partition

Status: **Supported, not verified (exact runs; independent replay pending)**

## Exact rank feasibility (constant coloring reproduces the 108-dim deficit)

| curve | p/r | rank P | rank [P;T] | deficit |
|---|---:|---:|---:|---:|
| canonical_p19_r13 | 19/13 | 169 | 169 | 0 |
| larger_p37_r31 | 37/31 | 729 | 837 | 108 |
| larger_p67_r73 | 67/73 | 729 | 837 | 108 |

| curve | factor | singleton ok | binary tested | min feasible K | note |
|---|---:|---:|---|---:|---|
| canonical_p19_r13 | 1 | 13/13 | True | 2 | K=2 witness |
| canonical_p19_r13 | 2 | 13/13 | True | 2 | K=2 witness |
| canonical_p19_r13 | 3 | 13/13 | True | 2 | K=2 witness |
| larger_p37_r31 | 1 | 31/31 | True | 2 | K=2 witness |
| larger_p37_r31 | 2 | 31/31 | True | 2 | K=2 witness |
| larger_p37_r31 | 3 | 31/31 | True | 2 | K=2 witness |
| larger_p67_r73 | 1 | 0/73 | False | None | singleton witness persists; no partition |
| larger_p67_r73 | 2 | 73/73 | True | 9 | K=9 witness |
| larger_p67_r73 | 3 | 0/73 | False | None | singleton witness persists; no partition |

## Pre-aggregation masking reconstruction

- canonical_p19_r13 factor 1 K=2: exact=`False`, mismatched 405 entries=`79`, dropped cross-color columns=`84`, dense decoder products=`68,445`, sparse decoder nnz=`13,796`
- canonical_p19_r13 factor 2 K=2: exact=`False`, mismatched 405 entries=`99`, dropped cross-color columns=`84`, dense decoder products=`68,445`, sparse decoder nnz=`14,177`
- canonical_p19_r13 factor 3 K=2: exact=`False`, mismatched 405 entries=`80`, dropped cross-color columns=`84`, dense decoder products=`68,445`, sparse decoder nnz=`13,800`
- larger_p37_r31 factor 1 K=2: exact=`False`, mismatched 405 entries=`105`, dropped cross-color columns=`480`, dense decoder products=`389,205`, sparse decoder nnz=`98,261`
- larger_p37_r31 factor 2 K=2: exact=`False`, mismatched 405 entries=`103`, dropped cross-color columns=`480`, dense decoder products=`389,205`, sparse decoder nnz=`98,840`
- larger_p37_r31 factor 3 K=2: exact=`False`, mismatched 405 entries=`105`, dropped cross-color columns=`480`, dense decoder products=`389,205`, sparse decoder nnz=`98,620`
- larger_p67_r73 factor 2 K=9: exact=`False`, mismatched 405 entries=`107`, dropped cross-color columns=`4736`, dense decoder products=`2,158,245`, sparse decoder nnz=`535,718`

## Parity and controls

- canonical_p19_r13: 108 active 405 rows exact=`True` (mismatches 0).
- larger_p37_r31: 108 active 405 rows exact=`True` (mismatches 0).
- larger_p67_r73: 108 active 405 rows exact=`True` (mismatches 0).
- larger_p313_r349: 108 active 405 rows exact=`True` (mismatches 0).
- p15 bounded 6/6 probe exact=`True`.
- Lifted K4 masked check p19/f1 S=[0,1]: exact=`False`, mismatch 6495/6561 entries.

## Verdict

- p67 factors 1 and 3: singleton obstruction 0/73, so no partition of any color count.
- p67 factor 2: no K=2..8 round-robin witness; K=9 round-robin feasible (colors of 8/9 addresses, full column rank 584/657). Dense decoder lower bound 405*5329=2,158,245 >> r^2=5,329.
- p67 f=2 K=9 sparse decoder nnz 535,718; p37 K=2 sparse decoder nnz 98,261; optimistic two-color dense bound 405*1458=590,490 >> r^2=5,329.
- p37: binary block partition feasible (496/465 full column rank), but pre-aggregation masking loses cross-color pairs and two-decoder reconstruction mismatches.
- No sub-r^2, 100x, Lp, or 256-bit claim.
- Provider: `preaggregation_component_provider(p,A,B,P,Q,r,factor=1,K=None,colors=None)` for `component_sums=(S81,Sd81)`, masked paired evaluations, S_colors/S0/S1, decoder counts and obstruction; diagnostics via `preaggregation_partition_check(curve)` / `preaggregation_coloring_check(P,T,a,b,colors,p)`.

Advisor preflight: `after-paired-readout-refutation` (`/home/majorplayer/.codex/sessions/2026/12/22/rollout-2026-12-22T03-32-29-01a29904-a9f6-7b10-91ac-89480a8dbc81.jsonl`).

Peak RSS: 451980 KiB; wall: 54.923s.
