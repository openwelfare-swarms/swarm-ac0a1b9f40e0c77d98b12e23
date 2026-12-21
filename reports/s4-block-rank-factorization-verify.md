# Independent audit: 7864f1b crossed-block slot-rank factorization

- **Task:** `s4-block-rank-factorization-verify`
- **Status:** Verified 7864f1b slot identities, full pair-projection injectivity, partial-permutation ranks |B|, p15 129-block partition, 405 parity and r^2+7,560 shared-overhead cost; rank-one all-ones predictions falsified for these flattenings. No sub-r^2 or 100x/256-bit/Lp claim.
- **Verified:** p19..p313 slot identities and bijections exact; six pair determinants [-1,t+n,t,1,1,-n] all units; p15 exhaustive bitset r^2 distinct, 0 collisions + inverse; full c0=0 block 2,170,090 all six pairs distinct and 87x87 block 7,569 partial-permutation ranks; 129 blocks sum r^2; 405 p19..p313 and p15 6-probe exact.
- **Narrowed / refuted:** r^2+7,560 uses one shared 27q+405h' overhead; charging per-block overhead gives r^2+129*7,560=279,631,489 (neither sub-r^2). Rank |B| is for the three fixed-cut flattenings of T_B and any subset B; it falsifies rank-one all-ones predictions (16,822 / 173) but does not prove universal mixed-cut or unrestricted-algorithm lower bounds or overhead sharing. p15 405 is a bounded zero-valued 6-output probe, not full 405.

## 1. Exact slot support, pair determinants, and bijection

| curve | p/r | S | (s1,s3) distinct | cut rows/cols/nnz | pair dets | candidate match |
|---|---:|---:|---:|---|---|---|
| canonical_p19_r13 | 19/13 | 169 | 169 | [(169, 169, 169), (169, 169, 169), (169, 169, 169)] | [12, 1, 10, 1, 1, 9] | True |
| larger_p37_r31 | 37/31 | 961 | 961 | [(961, 961, 961), (961, 961, 961), (961, 961, 961)] | [30, 1, 26, 1, 1, 25] | True |
| larger_p67_r73 | 67/73 | 5,329 | 5,329 | [(5329, 5329, 5329), (5329, 5329, 5329), (5329, 5329, 5329)] | [72, 12, 3, 1, 1, 64] | True |
| larger_p313_r349 | 313/349 | 121,801 | 121,801 | [(121801, 121801, 121801), (121801, 121801, 121801), (121801, 121801, 121801)] | [348, 274, 255, 1, 1, 330] | True |
- All slot identities/bijections exact `True`; all candidate slot fields match `True`; dense rank checks exact `True`.
- Dense rank execution: p19/p37 full-support flattening ranks 169/961 on all three cuts; p67/p313 1,000-point support-subset ranks 1,000 on all three cuts; p15 full-block rank is certified by the exact pair-injection theorem and executed full-block pair counts.
- p15 exhaustive bitset: total S=278,656,249, distinct (s1,s3)=278,656,249, collisions=0; inverse sample 200,000 ok `True`; candidate match `True`.
- Six pair determinants in (s1,s3) coordinates are [-1, t+n, t, 1, 1, -n]; all are units mod r on every tested curve, so all three cut flattenings are partial permutations.

## 2. p15 block partition, ranks and r^2+7560 accounting

- blocks=129 (`128` full + `1` truncated); sizes min/max=[884729, 2170090]; sum ranks=278,656,249=r² `True`.
- full c0=0 block: explicit points 2,170,090, all six pair projections distinct `True`; rank=|B|=2,170,090.
- 87x87 sub-block: explicit points 7,569, all cuts partial permutations `True`; permutation signs `[('12|34', 1), ('13|24', 1), ('14|23', -1)]`.
- overhead 27q+405h' = 27*130+405*10 = 7,560; full strict-below bound 2,162,529, 87x87 strict-below bound 8, truncated strict-below bound 877,168.
- Actual ranks 2,170,090 / 7,569 / 884,729 exceed the strict-below caps; `actual_rank_below_bound` is False for full/87x87/truncated. Shared-overhead total 278,663,809 = r²+7,560; per-block overhead total 279,631,489.
- Rank-one all-ones predictions: full 16,822, 87x87 173, truncated 16,745, all-block sum 2,169,961.
- Candidate accounting match `True`.

## 3. Negative controls

- 2x2 digit-square cut ranks `[4, 4, 4]` (rank four `True`); F3 matrix rank `2`; candidate match `True`.
- Corrupted s0 creating repeated (s0,s1) row detected `True` (distinct rows 3, cols 4, preserves (s1,s3) injection `True`); duplicate tuple detected `True`; corrupted slot relation detected `True`.

## 4. 405-output parity and p15 bounded probe

| curve | p/r | block cells | residual cells | charged L' | 405 exact | candidate match |
|---|---:|---:|---:|---:|---|---|
| canonical_p19_r13 | 19/13 | 52 | 117 | 118 | True | True |
| larger_p37_r31 | 37/31 | 186 | 775 | 776 | True | True |
| larger_p67_r73 | 67/73 | 657 | 4,672 | 4,673 | True | True |
| larger_p313_r349 | 313/349 | 6,631 | 115,170 | 115,171 | True | True |
- Independent block+residual 405 parity all exact `True`; candidate match `True`.
- p15 bounded probe parity `[True, True, True, True, True, True]`, all-zero `True`, counts `{'P': 571220000, 'stage2': 571220000, 'corr': 1967498000, 'dot': 26364000}`, candidate match `True`.

## 5. Advisor preflight and receipt

- Advisor evidence: `reports/s4_block_rank_factorization_verify_advisor.txt` SHA-256 `639f32137eed96c4decc0d4893b6bba60be325da02babbb4833af959cd47892d`; session `01a298b4-8591-7c41-8f6b-b5eee80d9954`, model `gpt-6.3-astra`, provider `openai`, clean scratch `/tmp/astra-block-rank-verify.9f9OtP`.
- Advice resolved: exact T_B flattenings and six pair determinants; partial-permutation rank |B| for every subset; shared vs per-block overhead and rank-one predictions; digit-square/F3/corrupt-row controls; mixed-cut universal lower bound and overhead sharing remain outside this receipt's scope.
- Command: `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 python scripts/s4_block_rank_factorization_verify.py --candidate-root <7864f1b-archive> --write-json reports/s4-block-rank-factorization-verify.json --write-md reports/s4-block-rank-factorization-verify.md`
- Seed: 20261222; Python 3.14.10; NumPy 2.5.5.
- Wall: 44.732 s; peak RSS: 406576 KiB.
- Candidate JSON SHA-256: `65b23ed13647076ed1c58ad6f3981acb00d17dc35a1894f784a9c7e618074b40`; report MD SHA-256 is recorded in the JSON receipt.

