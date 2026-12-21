# s4-block-rank-factorization
Status: **Supported, not verified (independent replay pending)**
## Exact slot-address structure
- Identities `s0 = s3 + t*s1`, `s2 = s3 - n*s1` (mod r) hold on every valid support point.
- p15 exhaustive r^2 bitset: support 278,656,249, distinct (s1,s3) = 278,656,249, collisions 0; bijection **True**.

## Actual-frame injectivity and cut stats
| curve | p/r | S | (s1,s3) distinct | cut rows/cols/nnz | 405 exact |
|---|---:|---:|---:|---|---|
| canonical_p19_r13 | 19/13 | 169 | 169 | [(169, 169, 169), (169, 169, 169), (169, 169, 169)] | True |
| larger_p37_r31 | 37/31 | 961 | 961 | [(961, 961, 961), (961, 961, 961), (961, 961, 961)] | True |
| larger_p67_r73 | 67/73 | 5329 | 5329 | [(5329, 5329, 5329), (5329, 5329, 5329), (5329, 5329, 5329)] | True |
| larger_p313_r349 | 313/349 | 121801 | 121801 | [(121801, 121801, 121801), (121801, 121801, 121801), (121801, 121801, 121801)] | True |

## p15 block rank accounting (fixed overhead 7,560)
- blocks 129; sum of block ranks 278,656,249 = r^2: **True**.
- full c0=0 block: cells 2,170,090; actual rank 2,170,090; max cost strictly below r^2 2,162,529; rank-one all-ones prediction 16,822; actual below bound: **False**; total 278,663,809.
- 87x87 block: cells 7,569; actual rank 7,569; max cost strictly below r^2 8; rank-one all-ones prediction 173; actual below bound: **False**; total 278,663,809.

## Provider parity and counts
| curve | p/r | 405 exact | counts sum matches total | fp_mul_ops |
|---|---:|---|---|---:|
| canonical_p19_r13 | 19/13 | True | True | 176,256 |
| larger_p37_r31 | 37/31 | True | True | 804,816 |
| larger_p67_r73 | 67/73 | True | True | 3,621,672 |
| larger_p313_r349 | 313/349 | True | True | 67,410,252 |

## Negative controls
- Cartesian 2x2 digit square cut ranks [4, 4, 4]; rank four **True**.
- F_3 matrix [[1, 1], [1, 2]] rank 2; rank two **True**.
- p15 bounded probe parity [True, True, True, True, True, True] (6 outputs).

## Verdict
- slot_map_injective_on_S_p15: **True**
- full_block_actual_rank: **2170090**
- full_block_max_cost_strictly_below_r2: **2162529**
- full_block_rank_defeats_sub_r2: **True**
- block_87x87_actual_rank: **7569**
- block_87x87_max_cost_strictly_below_r2: **8**
- block_87x87_rank_defeats_sub_r2: **True**
- total_rank_over_129_blocks: **278656249**
- actual_cost_total: **278663809**
- actual_sub_r2_cost: **False**
- note: **The slot map is injective on S, so every M_{B,t} is a partial permutation matrix with rank |B|; no rank-one/all-ones compression is possible. Actual cost is r^2+7,560 (or >r^2 with any positive overhead), not <r^2.**

## Limits
- Exact slot map relations and injectivity verified on actual frames p19..p313 and by exhaustive r^2 bitset at p15.
- Rank of a block matrix is full (= block size) because rows and columns are distinct; no rank-one all-ones block occurs.
- Actual 405 parity verified on p19..p313 and bounded p15 6/6; no 100x/256-bit/Lp claim.

Peak RSS: 369096 KiB; wall: 21.321s.
