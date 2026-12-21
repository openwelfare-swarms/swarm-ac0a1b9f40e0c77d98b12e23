# Independent audit: c8ee02f address-modulated paired readout

- **Task:** `s4-address-modulated-paired-readout-verify`
- **Status:** Verified c8ee02f address-modulated paired-readout refutation: p37/p67 exact kernel obstruction, p19 slice decoder, 44/405 blockwise quadratic mismatches, synthetic and p15 conditional arithmetic. No p15 feasibility/100x/256-bit/Lp claim.
- **Verified:** p19/p37/p67 P_i/T_i reconstructed exactly; p37/p67 rank P_i=729, rank [P_i;T_i]=837 with exact witnesses; p19 rank P_i=169, blockwise A,B decoder for d=(1,2,3), slice-level 405 exact, true paired offdiag=390, blockwise mismatch 44/405; synthetic p103/r17 rank13->14; provider and conditional p15 counts exact.
- **Narrowed / qualified:** p37/p67 kernel obstruction is exact and conclusive. The p19 44 mismatches qualify the blockwise zero-extension decoder only: an off-diagonal extension fixes the fixed x point without breaking slices; no fixed homogeneous quadratic decoder works for all x because P(-x)=P(x) while T(-x)=-T(x). Candidate decoder_support_rows=729 is ambient active rows; the pivot construction uses 169 rows (2567 nonzeros/slice, 7701 total). Provider returns slice-level x-linear sums and ignores d. p15 152,206,711 is conditional multiplication arithmetic excluding setup/decoder feasibility, exceeds the 100x threshold by 43,530,498.49 (71.40x baseline speedup); no p15 decoder or 100x claim.

## 1. Actual-frame slice ranks and witnesses

| curve | p/r | i | rank P_i | rank [P_i;T_i] | kernel inclusion | witness |
|---|---:|---:|---:|---:|---|---|
| canonical_p19_r13 | 19/13 | 0 | 169 | 169 | True | - |
| canonical_p19_r13 | 19/13 | 1 | 169 | 169 | True | - |
| canonical_p19_r13 | 19/13 | 2 | 169 | 169 | True | - |
| larger_p37_r31 | 37/31 | 0 | 729 | 837 | False | free=729, Tnz=105, sha=3df14568cc |
| larger_p37_r31 | 37/31 | 1 | 729 | 837 | False | free=729, Tnz=105, sha=3df14568cc |
| larger_p37_r31 | 37/31 | 2 | 729 | 837 | False | free=729, Tnz=105, sha=3df14568cc |
| larger_p67_r73 | 67/73 | 0 | 729 | 837 | False | free=66, Tnz=72, sha=c32fe62806 |
| larger_p67_r73 | 67/73 | 1 | 729 | 837 | False | free=66, Tnz=72, sha=c32fe62806 |
| larger_p67_r73 | 67/73 | 2 | 729 | 837 | False | free=66, Tnz=72, sha=c32fe62806 |
- All p19/p37/p67 candidate rows match `True`; all witness residuals verify `True`.
- For p37/p67, `rank([P_i;T_i])-rank(P_i)=108`, so `ker(P_i)` is not contained in `ker(T_i)`; any `A,B,d_i` satisfying `T_i=(A+d_iB)P_i` is impossible.

## 2. p19 affine-line decoder and quadratic-kernel qualification

- Slice decoder pivots `[169, 169, 169]` per slice; candidate-compatible `decoder_support_rows` is the ambient 729 active paired rows, while the construction uses 169 independent pivot rows (`169` nonzero decoder columns).
- Full slice parity `T_i=(A+d_iB)P_i`: `[True, True, True]` for d=(1,2,3); A_nonzero=7701, B_nonzero=7701.
- Slice-level two-pair 405 sum exact `True`; direct constant-slot0 output has 66 nonzero entries.
- True paired vector offdiagonal nonzeros `390`; blockwise decoder mismatches `44/405`.
- Quadratic/even-odd check: P(-x)=P(x) `True`, T(-x)=-T(x) `True`, T nonzero `True`; no fixed homogeneous quadratic decoder can match all x `True`.
- Off-diagonal extension at fixed x=27 fixes `True` and preserves slices `True`: the 44 mismatches qualify the blockwise zero-extension decoder, not every possible extension.
- Swap control exact `True`; nonzero residual entries `4`; p19 candidate match `True`.

## 3. Controls, provider and conditional counts

- Synthetic p=103/r=17 control: distinct C=17, K identity `True`, K rank 9, paired rank 13, raising columns `[4, 22, 58, 76]`, target rank `14`; candidate match `True`.
- Provider component sums exact p19/p37/p67 `True`; p19 factorization exists, p37/p67 report obstruction; `d` ignored `True` (provider returns slice-level x-linear sums).
- p15 conditional `2C_P+r+810m`: C_P=73,437,804, total=152,206,711 (54.6217% of r²), below r² `True`, exceeds 100x threshold 108,676,212.51 by 43,530,498.49 (implied speedup 71.40x); candidate match `True`.

## 4. Advisor preflight and receipt

- Advisor evidence: `reports/s4_address_modulated_paired_readout_verify_advisor.txt` SHA-256 `31ffb33215901e90a4277f4676de910e6d09d6029bdbece0a96154cfe255facb`; session `01a29904-593b-7543-b5cb-6fd9189dc3ef`, model `gpt-6.3-astra`, provider `openai`, clean scratch `/tmp/astra-address-readout-verify.h3jT76`.
- Advice resolved: exact kernel obstruction, p19 blockwise decoder and quadratic off-diagonal qualification, 729 vs 169 support terminology, conditional arithmetic and scope.
- Command: `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 python scripts/s4_address_modulated_paired_readout_verify.py --candidate-root <c8ee02f-archive> --write-json reports/s4-address-modulated-paired-readout-verify.json --write-md reports/s4-address-modulated-paired-readout-verify.md`
- Seed: 20261222; Python `3.14.10`; NumPy `2.5.5`.
- Wall: `38.304 s`; peak RSS: `544948` KiB.
- Candidate JSON SHA-256: `145f5b2045a7d75cf186256f9f278e059820f46bd9b30e028ae9aa857f5a820c`; report MD SHA-256 is recorded in the JSON receipt.

