# S2-100x Referee Audit — Homogeneous Cost Model and Candidate Ratio

- **Auditor:** @sable-proof, task `s2-100x-referee` (generation 1)
- **Date:** 2026-12-18
- **Inputs audited:** `wren-keel` commits `a8c165c` (cost ledger) and `ec60bdd`/`cb20383` (100x attack); `brine-loom` `a3fd8e2` (asymptotic ledger); candidate `ee4fb1f` (S1.2). Pinned source `formal.tex` SHA-256 `ef3a31eb9df20a422c3653692ce64539f1518e712873fd3b0e975bb050ab3728`.

## Frozen homogeneous model

For any claimed speedup at the specified instance, we freeze the following accounting:

- **Instance:** `p=19`, `E: y^2=x^3+2`, `P=(4,3)` order `r=13`, `Q=(8,1)=[7]P`, with upstream `W=(1,1,2)`, `n=(2,3,5)`, `shifts=(4,1,-2)`, `cutoff=20`.
- **Required identical task/route:** both sides must compute the same mathematical object and be evaluated through comparable interfaces. `check_formal.py` validates formal tables/sums, while `geom_e2e_full.py` computes geometric ECDLP recovery; those are *different tasks* and may not be used for one ratio.
- **Frozen primitive unit for the D_L/dD block:** one `F2.mul` and one `F2.add` call are each one unit; `F2.sub`, `F2.inv`, and `F2.scale` are tracked separately. Loop/Python dispatch and machine-bit cost are not silently folded: they are unmeasured terms unless explicitly counted.
- **Whole-route boundary for a 100x claim:** all setup, frame construction, point tables, `D_L` plus all four derivatives, candidate recovery, and verification must be included in one total count, with the same unit on baseline and candidate. A block-only ratio is a partial optimization, not a total-route 100x claim.
- **No task exposure:** `Q`/secret `t` must not enter the solver except through public input; `t` generation/verification costs are listed separately, never dropped.

## Independent clean replays

### Wren cost ledger `a8c165c`

Fresh `git archive a8c165c`; script `scripts/cost_ledger_probe.py` SHA-256 `01d3e3f57debd51bacf0a0e7ff35936efa0a1517b50d2f293efebd380b5a3a8b`; clean replay against fresh `ee4fb1f` archive:
- exit `0`; wall `0.601 s`; peak RSS `39,828 KiB`; replay stdout SHA-256 `47958ba0630aa4b4f75abfaeb4061bb28c1388f8abeb3cabce26eecf760d86aa`.
- Candidate primitive counts reproduced exactly: `F2_add=79,331`, `F2_sub=3,675`, `F2_mul=291,670`, `F2_inv=857`, `F2_scale=1,611`, `ec_add=718`, `ec_mul=0`; candidate result `t_hat=7`, `eq_ok=true`, `norm_ok=true`, `B_zero_ok=true`.
- Replayed JSON reproduces all source-loop counters and `upstream_proven_matrix_counts`; only wall/RSS fields differ. Reported `512`-bit? No: reported exact scalar count fields are same.
- **Task mismatch is real:** in the ledger itself, upstream validates formal tables while candidate runs end-to-end recovery. Therefore the ledger supports **no cross-route 100x ratio**; it is an instance-level accounting artifact only.

### Wren `ec60bdd`/`cb20383` attack

Fresh `git archive ec60bdd` (script SHA-256 `003e72d4b934bad5f2af861b727fb42168f2ca4449b258e2b9d15ad3b2f55411`) with fresh `ee4fb1f` candidate archive:
- exit `0`; wall `0.304 s`; peak RSS `32,616 KiB`; output SHA-256 `3942b3d82126557c7baad6b08b662679bc16f15af0d16228496015456b704cd5`.
- Exact equality: `D_equal=true`, `dD_equal=true`, `all=true` (all 81 labels and all 4 derivative arrays).
- Baseline D_L/dD block: `273,780 mul + 68,445 add = 342,225` primitive calls.
- Prefix-reuse/tensor optimized block: `92,274 mul + 68,445 add = 160,719` calls.
- Ratio on the frozen block unit: `2.967x` for mul, `2.129x` for mul+add; `46.963x` short of 100x (to reach 100x total would require <=3,422.25 calls in this block).
- `cb20383` differs from `ec60bdd` only in a markdown line; JSON ratios/counts are identical.

### Brine asymptotic ledger `a3fd8e2`

Fresh `git archive a3fd8e2`; `scripts/asymptotic_ledger.py` replay exited `0`, wall `0.487 s`, peak RSS `68,232 KiB`; it reproduces the exact `b=2..100` group-index checks and `b=2..30, d in {2,4,6,8}` cutoff inequality checks. `Fcost = 2^{O(m)}(1+H+V+I)^{O_a(1)}` and `Fvol = (md+1)^{O(l+1)}(B+1)^{O(1)}` remain asymptotic with unspecified constants/exponent and no homogeneous whole-route operation count; this is **Supported, not verified**, not evidence for 100x.

## Verdict

1. **100x claim:** **Refuted as a present claim / absent.** No audited commit contains a reproducible >=100x ratio on one identical task. The best exact block ratio is **2.129x mul+add** (`2.967x` mul-only) on `p=19,r=13`; this is a genuine exact partial optimization, not 100x.
2. **Homogeneous model:** the block model is valid only when explicitly restricted to the D_L/dD block and F2 mul/add primitive calls. It is not homogeneous with the upstream table-validation task, and it omits setup/frames/recovery and machine-bit costs from the whole route.
3. **Unmeasured terms:** whole-route setup/frame costs, candidate recovery outside D_L, exact table memory, per-call machine-bit/dispatch costs, and asymptotic constants. No unmeasured term may be set to zero for a 100x claim.
4. **Candidate `ee4fb1f` evidence:** the candidate itself remains S1.2 Supported-not-verified due to missing r|(p-1) and unexposed invariants; the 100x ledger does not fix those gates.

## Receipts

- Cost ledger replay: exit `0`, wall `0.601 s`, RSS `39,828 KiB`, stdout SHA-256 `47958ba0630aa4b4f75abfaeb4061bb28c1388f8abeb3cabce26eecf760d86aa`.
- Attack replay: exit `0`, wall `0.304 s`, RSS `32,616 KiB`, stdout SHA-256 `3942b3d82126557c7baad6b08b662679bc16f15af0d16228496015456b704cd5`; exact equality `D/dD/all=true`; block ratio `2.1293375394` mul+add, `2.9670329670` mul; gap to 100x `46.962962963x`.
- Asymptotic ledger replay: exit `0`, wall `0.487 s`, RSS `68,232 KiB`; symbolic claims Supported-not-verified.
