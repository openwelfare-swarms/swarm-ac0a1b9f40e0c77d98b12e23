# Independent audit: 5a6b2c8 pre-aggregation binary partition

- **Task:** `s4-preaggregation-binary-partition-verify`
- **Status:** Verified 5a6b2c8 pre-aggregation partition audit: p67 singleton obstructions and K=9 round-robin, exact decoder/masking counts, p37 masking mismatch, p19..p313/p15 parity and lifted mask control. No sub-r²/100x/Lp/256-bit claim.
- **Verified:** All p19/p37/p67 rank/constant-coloring rows and singleton/round-robin results match; p67 f1/f3 singleton witness persists (0/73), p67 f2 round-robin K=9 feasible; RREF decoders and preaggregation mismatch/dropped/dense/sparse counts exact; endpoint bijection and drop formula exact; parity 108/108 p19..p313 and 6/6 p15 exact; lifted masked mismatch 6495/6561 with unmasked/empty controls; provider exact.
- **Narrowed / qualified:** p67 K=9 is minimum only in the tested round-robin family, not a global minimum; K<=8 forces a >=730-column color but does not alone prove infeasibility. p67 f1/f3 singleton failure is exact for every partition. 405*1458=590,490 is an upper bound for two uncompressed decoders, not a lower bound; conditional rank-compressed 405*837=338,985 still >r^2=5,329. Sparse nnz is pivot-decoder dependent. Masked parity/lift checks cover enumerated frames/cases; p67 f2 K=9 cost remains >>r^2.

## 1. Rank/color feasibility and singleton obstructions

| curve | factor | singleton ok | fiber | K tested | feasible K | witness |
|---|---:|---:|---|---:|---:|---|
| canonical_p19_r13 | 1 | 13/13 | [13, 13] | [2] | 2 | - |
| canonical_p19_r13 | 2 | 13/13 | [13, 13] | [2] | 2 | - |
| canonical_p19_r13 | 3 | 13/13 | [13, 13] | [2] | 2 | - |
| larger_p37_r31 | 1 | 31/31 | [31, 31] | [2] | 2 | - |
| larger_p37_r31 | 2 | 31/31 | [31, 31] | [2] | 2 | - |
| larger_p37_r31 | 3 | 31/31 | [31, 31] | [2] | 2 | - |
| larger_p67_r73 | 1 | 0/73 | [73, 73] | [] | None | addr=0 rk=43/67 |
| larger_p67_r73 | 2 | 73/73 | [73, 73] | [2, 3, 4, 5, 6, 7, 8, 9] | 9 | - |
| larger_p67_r73 | 3 | 0/73 | [73, 73] | [] | None | addr=0 rk=43/67 |
- Constant coloring ranks/deficits: [('canonical_p19_r13', 169, 169, 0), ('larger_p37_r31', 729, 837, 108), ('larger_p67_r73', 729, 837, 108)].
- All p19/p37/p67 partition rows match candidate `True`; all singleton witnesses verify `True`.
- p19/p37 round-robin K=2 feasible; p67 factors 1 and 3 have 0/73 feasible singletons, so no partition any K. p67 factor 2 is round-robin feasible at tested K=9 (not a proved global minimum); K=2..8 fail in the tested family.

## 2. Pre-aggregation masking and decoder costs

| curve | factor | K | mismatch/405 | dropped cols | dense 405*rank | sparse nnz | exact |
|---|---:|---:|---:|---:|---:|---:|---|
| canonical_p19_r13 | 1 | 2 | 79 | 84 | 68,445 | 13,796 | False |
| canonical_p19_r13 | 2 | 2 | 99 | 84 | 68,445 | 14,177 | False |
| canonical_p19_r13 | 3 | 2 | 80 | 84 | 68,445 | 13,800 | False |
| larger_p37_r31 | 1 | 2 | 105 | 480 | 389,205 | 98,261 | False |
| larger_p37_r31 | 2 | 2 | 103 | 480 | 389,205 | 98,840 | False |
| larger_p37_r31 | 3 | 2 | 105 | 480 | 389,205 | 98,620 | False |
| larger_p67_r73 | 2 | 9 | 107 | 4736 | 2,158,245 | 535,718 | False |
- Candidate preaggregation list matches `True`; endpoint maps bijective `True`; dropped cross-color formula matches direct counts `True`.
- Masking is pre-aggregation: target retains u_f^+ in color, paired kernel requires both endpoints in color; cross-color pairs are lost. `decoder_parity_on_pre_masks` is exact on same-color subsets; full reconstruction mismatches are the omitted cross-color target.
- Dense counts are 405*sum ranks; using only the 108 active rows gives 108*sum ranks, still >r². Sparse nnz is RREF-pivot-decoder dependent, not minimized. 405*1458 is an upper bound for two uncompressed decoders, not a universal lower bound; conditional rank-compressed binary bound 405*837=338,985 is still >> r²=5,329.

## 3. Parity, lifted mask and provider controls

- p19..p313 active-row parity: [('canonical_p19_r13', 108, 0), ('larger_p37_r31', 108, 0), ('larger_p67_r73', 108, 0), ('larger_p313_r349', 108, 0)].
- p15 bounded probe exact `True`: direct=[0, 0, 6179, 0, 0, 0].
- Lifted mask check: masked mismatch 6495/6561, unmasked equal `True`, empty-mask equal/zero `True`/`True`, K identity p19 `True`; candidate match `True`.
- Provider partition/coloring calls exact `True`: [{'curve': 'canonical_p19_r13', 'partition_provider_exact': True, 'coloring_provider_exact': True}, {'curve': 'larger_p37_r31', 'partition_provider_exact': True, 'coloring_provider_exact': True}, {'curve': 'larger_p67_r73', 'partition_provider_exact': True, 'coloring_provider_exact': True}].

## 4. Verdict and receipt

- Verdict fields match `True`; no sub-r²/100x/Lp/256-bit claim. First impossible case: p67 factor 1 (also factor 3) singleton address 0, rank P=43 < rank [P;T]=67.
- Advisor evidence: `reports/s4_preaggregation_binary_partition_verify_advisor.txt` SHA-256 `59133d5d4d57c9370f4ee7ede1efa6bf62f442d05aca0f60431b16e0f8a1251d`; session `01a29923-1c39-7550-b8f2-3d96f5f0714c`, model `gpt-6.3-astra`, provider `openai`, clean scratch `/tmp/astra-preagg-partition-verify.FBIW9L`.
- Wall `130.132 s`; peak RSS `501092` KiB; candidate JSON SHA-256 `231650f60b755f1be4302fb2a2936c2c2844c38d2013f05cc4797878e40e9df7`.

