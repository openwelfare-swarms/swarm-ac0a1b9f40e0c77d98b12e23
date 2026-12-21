# s4-mixed-cut-incidence-factorization
Status: **Supported, not verified (independent replay pending)**
## Exact p15 two-carry digit incidence factorization (h=9)
- n=130, r=16693, delta=n^2-r=207; A(a,c)=1-A1-A2 exact **True**, B(b,ell)=1-B1-B2 exact **True**, 200k sample exact **True**.
- cuts: `{'13|24': 8, '12|34': 1}`; h=9; total monomial support L=292,649,449 (1.050 r^2).
- exact shared column-space rank q=130, H matrix rank 130; 27q+405h+ L = 292,656,604 vs r^2=278,656,249; < r^2: **False**.
- deleted-collision mismatches: `{'A1': 949, 'A2': 1570, 'B1': 1523, 'B2': 903, 'A1B1': 10, 'A2B1': 17, 'A1B2': 4, 'A2B2': 10}`
## Address incidence tensor fixed-cut ranks (negative control)
| curve | p/r | cuts bijective | explicit permutation check |
|---|---:|---|---|
| canonical_p19_r13 | 19/13 | [True, True, True] | [{'cut': '12|34', 'points': 169, 'permutation_bijection': True, 'exact_rank': 169}, {'cut': '13|24', 'points': 169, 'permutation_bijection': True, 'exact_rank': 169}, {'cut': '14|23', 'points': 169, 'permutation_bijection': True, 'exact_rank': 169}] |
| larger_p37_r31 | 37/31 | [True, True, True] | [{'cut': '12|34', 'points': 961, 'permutation_bijection': True, 'exact_rank': 961}, {'cut': '13|24', 'points': 961, 'permutation_bijection': True, 'exact_rank': 961}, {'cut': '14|23', 'points': 961, 'permutation_bijection': True, 'exact_rank': 961}] |
| larger_p67_r73 | 67/73 | [True, True, True] | None |
| larger_p313_r349 | 313/349 | [True, True, True] | None |
| p15_p16477_r16693 | 16477/16693 | [True, True, True] | None |

## Exact F_p elimination on r=5 synthetic address tensor
- fixed-cut ranks `[{'cut': '12|34', 'rank': 25}, {'cut': '13|24', 'rank': 25}, {'cut': '14|23', 'rank': 25}]`; line-bundle terms 90, span rank 78, augmented rank 79, spans T: False.
- exact point-delta decomposition h=25=r^2; no sub-r^2 exact F_p decomposition found in this seed family.

## 405-output provider parity
| curve | p/r | 405 exact | fp_mul_ops | ops/r^2 | wall |
|---|---:|---|---:|---:|---:|
| canonical_p19_r13 | 19/13 | True | 176,256 | 1042.93 | 0.03s |
| larger_p37_r31 | 37/31 | True | 804,816 | 837.48 | 0.07s |
| larger_p67_r73 | 67/73 | True | 3,621,672 | 679.62 | 0.15s |
| larger_p313_r349 | 313/349 | True | 67,410,252 | 553.45 | 0.78s |

- p15 bounded probe `value triple (0,0,0) x 6 slot3 variants (3 val + 3 deriv)` parity **[True, True, True, True, True, True]** (bucketed 3.92s, direct 11.30s), counts `{'P': 571220000, 'stage2': 571220000, 'corr': 1967498000, 'dot': 26364000}`.

## Verdict / obstruction
- 9-term exact digit mixed-cut identity has monomial support L=292,649,449 > r^2=278,656,249
- fixed-cut address incidence rank is r^2 in all three cuts (permutation matrices / bijective pair maps)
- bucket-only ideal-MM bound 4*5*1066*130^2=360,308,000 > r^2
- r=5 exact elimination: 90 affine line-bundle terms do not span T_addr (rank 78<79); point-delta exact h=25=r^2
- target `27q+405h+L < r^2 = 278,656,249` reached: **False**.

## Interface for brine
- `mixed_cut_component_provider(p,A,B,P,Q,r)` -> `(S81,Sd81)` in original factor order + counts + mixed-cut metadata.
- seam: `scripts/s4_mixed_cut_route_integration.py --provider mixed_cut --provider-module s4_mixed_cut_incidence_factorization --provider-function mixed_cut_component_provider`

## Limits
- The 9-term identity is for the two-carry digit incidence tensor, verified by exact A/B pair factorization and 200k sampled quadruples; it is not yet a sub-r^2 contraction circuit because the four slot tables remain non-factorized under the digit map.
- Exact fixed-cut rank r^2 is proven by bijectivity and explicitly checked as a permutation matrix for p19/r13 and p37/r31.
- The r=5 line-bundle exact elimination is a synthetic generic instance; no exact F_p sub-r^2 mixed-cut decomposition was found in this seed family.
- 405-output provider parity verified on p19..p313; p15 verified on the bounded 6-output probe only. No 100x/256-bit/Lp claim.

Peak RSS: 340700 KiB; wall: 17.647s.
