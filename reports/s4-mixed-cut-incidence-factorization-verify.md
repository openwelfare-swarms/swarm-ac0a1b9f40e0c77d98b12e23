# Independent audit: 48b6c2f mixed-cut incidence factorization

- **Task:** `s4-mixed-cut-incidence-factorization-verify`
- **Status:** Verified 48b6c2f 9-term digit identity/L/q/rank counts, fixed-cut rank r^2, r=5 line-bundle 78<79, 405 provider parity and p15 bounded probe; target 27q+405h+L=292,656,604 > r^2 (shortfall 14,000,355) is Refuted under the additive support metric (L>=r^2 universally; 3-term L=r^2 witness). No 100x/256-bit/Lp claim.
- **Verified:** 9-term mixed-cut identity exact on all 285,610,000 entries; L=292,649,449=(n^2+delta)^2; q=H_rank=130; deleted-term counts equal support; fixed-cut ranks r^2 on p19..p15; r=5 90-column rank 78<79 with witness; 405 parity p19..p313 and p15 6-output exact.
- **Narrowed / refuted:** L>r^2 is specific to the overlapping 9-term expansion; every exact additive-support decomposition has L>=r^2, so 27q+405h+L<r^2 is impossible (advisor 3-term identity attains L=r^2). 405 parity uses the 2ebe194 bucket circuit, not a 9-term contraction; p15 is bounded 6-output; point-delta h=25 is an upper bound.

## 1. Digit incidence, 9 terms, support and rank counts

- n=130, r=16693, p=16477, delta=207, k=53; A=1-A1-A2 `True`, B=1-B1-B2 `True`, H(c,d)=1[(c+d)%n>=k] `True`.
- h=9, cuts=`{'13|24': 8, '12|34': 1}`, L=292,649,449 = (n²+delta)² `True`; q=130, H rank=130.
- Exhaustive 130^4 check: 285,610,000 entries, mismatch=0; sample mismatch=0.
- Deleted-term exact mismatch counts: `{'all': 285610000, 'A1': 1301300, 'A2': 2197000, 'B1': 2197000, 'B2': 1301300, 'A1B1': 10010, 'A2B1': 16900, 'A1B2': 5929, 'A2B2': 10010}`.
- Cost: 27q+405h+L = 292,656,604 vs r²=278,656,249; shortfall=14,000,355 (L shortfall 13,993,200); target reached `False`.
- Bucket ideal-MM obstruction 4*5*1066*n² = 360,308,000 > r² `True`.
- Permuted-slot sample mismatch: 1,465 (sample deleted controls candidate-match `True`).

## 2. Advisor strengthening: universal support bound and 3-term identity

- Alternative 3-term decomposition: h=3, cuts=`{'13|24': 2, '12|34': 1}`, L=278,656,249 = r² `True`, exhaustive mismatch 0.
- Because every entry of supp(T) must be covered by some rank-one support, L=sum|supp(U_t)||supp(V_t)| >= |supp(T)|=r² for every exact decomposition. With 27q+405h>0, the strict target 27q+405h+L<r² is unattainable under this additive support metric; the 9-term identity is exact but overlaps (L>r²).

## 3. Fixed-cut address incidence ranks

| curve | p/r | forms relation | cuts bijective | candidate match |
|---|---:|---|---|---|
| canonical_p19_r13 | 19/13 | True | [True, True, True] | True |
| larger_p37_r31 | 37/31 | True | [True, True, True] | True |
| larger_p67_r73 | 67/73 | True | [True, True, True] | True |
| larger_p313_r349 | 313/349 | True | [True, True, True] | True |
| p15_p16477_r16693 | 16477/16693 | True | [True, True, True] | True |
- All p/r prime `True`; all forms relations bijective `True`; all cuts rank r² `True`.
- p19 negative controls: `{'duplicate_form_cut12_pair1_det': 0, 'duplicate_form_cut12_distinct_pair1': 13, 'duplicate_form_cut12_bijective': False, 'row_swap_rank': 169, 'row_swap_changed_entries': 4}`.

## 4. Synthetic r=5 line-bundle obstruction

- fixed-cut ranks `[{'cut': '12|34', 'rank': 25}, {'cut': '13|24', 'rank': 25}, {'cut': '14|23', 'rank': 25}]`; 90 columns distinct `90`, rank=78, augmented=79, spans T `False`.
- separating witness w=1-5T orthogonal `True`, w·T=14 mod 19.
- point-delta rank=25, spans T `True`, h=25 is an upper bound (minimality proved `False`). Duplicate-form negative ranks `[{'cut': '12|34', 'rank': 5}, {'cut': '13|24', 'rank': 25}, {'cut': '14|23', 'rank': 25}]`; candidate fields match `True`.

## 5. 405-output provider parity and p15 bounded probe

| curve | p/r | 405 exact | fp ops | ops/r² | counts match |
|---|---:|---|---:|---:|---|
| canonical_p19_r13 | 19/13 | True | 176,256 | 1042.93 | True |
| larger_p37_r31 | 37/31 | True | 804,816 | 837.48 | True |
| larger_p67_r73 | 67/73 | True | 3,621,672 | 679.62 | True |
| larger_p313_r349 | 313/349 | True | 67,410,252 | 553.45 | True |
- Provider parity all exact `True`, counts exact `True`, candidate match `True`, p19 permutation negative detected `True`.
- p15 bounded probe parity `[True, True, True, True, True, True]`, values `[0, 0, 0, 0, 0, 0]`, all zero `True`, counts `{'P': 571220000, 'stage2': 571220000, 'corr': 1967498000, 'dot': 26364000}`; candidate match `True`.
- Note: the provider calls the existing 2ebe194 bucketed circuit (with mixed-cut metadata); it is not a 9-term mixed-cut contraction circuit. p15 is a bounded zero-valued 6-output probe, not full 405 parity.

## 6. Advisor preflight and receipt

- Advisor evidence: `reports/s4_mixed_cut_incidence_factorization_verify_advisor.txt` SHA-256 `d437bba58bc11dadd89fdbdf5c381aa802e76845f152a3ba35c4ee5775d45d6d`; session `01a29899-7937-7002-950d-944f500ad8a2`, model `gpt-6.3-astra`, provider `openai`, clean scratch `/tmp/astra-mixed-cut-verify.OdVMbz`.
- Advice resolved: exact 9-term identity, L=(n²+delta)², q/H rank 130, L>=r² universal support bound, 3-term L=r² witness, determinant rank certificates, r=5 78<79 witness, and point-delta h=25 as an upper bound.
- Command: `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 python scripts/s4_mixed_cut_incidence_factorization_verify.py --candidate-root <48b6c2f-archive> --write-json reports/s4-mixed-cut-incidence-factorization-verify.json --write-md reports/s4-mixed-cut-incidence-factorization-verify.md`
- Seed: 20261222; Python 3.14.10; NumPy 2.5.5.
- Wall: 40.328 s; peak RSS: 351100 KiB.
- Candidate JSON SHA-256: `9985250cf5f40ad745559986311f20e9df2ee4830a078d2c628c07c793283a93`; report MD SHA-256 is recorded in the JSON receipt.

