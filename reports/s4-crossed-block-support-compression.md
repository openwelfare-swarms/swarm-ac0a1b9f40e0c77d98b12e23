# s4-crossed-block-support-compression
Status: **Supported, not verified (independent replay pending)**
## p15 crossed-cut block charging
- r^2=278,656,249; support S has r^2 points; fixed c=c0 blocks in cut 13|24: 129 nonempty.
- 87x87 sub-block: cells 7569, L'=278,648,681 <= target 278,649,093: **True**; total 27q+405h'+L'=278,656,241 below r^2 by **8**.
- full c0=0 block: cells 2,170,090, L'=276,486,160, total=276,493,720, below r^2 by **2,162,529**.
- all 129 c0 blocks partition S: charged L'=129, total=55,884; actual expanded monomials remain 278,656,249=r^2.
- c0=0 block sample containment exact: **True**.

## Actual-frame block+residual 405 parity
| curve | p/r | support | block c=0 | residual | L' charged | actual monomials | 405 exact | wall |
|---|---:|---:|---:|---:|---:|---:|---|---:|
| canonical_p19_r13 | 19/13 | 169 | 52 | 117 | 118 | 169 | True | 0.01s |
| larger_p37_r31 | 37/31 | 961 | 186 | 775 | 776 | 961 | True | 0.01s |
| larger_p67_r73 | 67/73 | 5329 | 657 | 4672 | 4673 | 5329 | True | 0.05s |
| larger_p313_r349 | 313/349 | 121801 | 6631 | 115170 | 115171 | 121801 | True | 1.08s |

## Negative controls
- independent basis rank control: before 169, after 169, preserved **True**.
- diagonal merge off-diagonal cells [(0, 0, 1, 0), (0, 3, 0, 3)] residual values [0, 18], detected **True**.
- p15 bounded probe `value triple (0,0,0) x 6 slot3 variants (3 val + 3 deriv)` parity **[True, True, True, True, True, True]** (counts {'P': 571220000, 'stage2': 571220000, 'corr': 1967498000, 'dot': 26364000}).

## Verdict
- L_prime_below_r2_charged: **True**
- total_below_r2_87x87: **True**
- total_below_r2_full_block: **True**
- actual_expanded_monomials: **278656249**
- actual_operations_below_r2: **False**
- note: **L'<r^2 is achieved in the block-charging model (charged once per exact Cartesian block); actual expanded monomials remain r^2 unless a block's table contraction is further factorized (the four slot addresses do not factor across a digit 2+2 cut).**

## Limits
- The 87x87 and full c0=0 blocks are exact Cartesian blocks contained in the p15 digit support; L' is a charged support, not a claim of r^2 actual multiplications.
- 405 block+residual parity verified on actual frames p19..p313; p15 uses the analytic block identity plus the already verified bounded 6-output probe.
- Independent-basis and diagonal-merge controls pass on p19/r13; no 100x/256-bit/Lp claim.

Peak RSS: 349516 KiB; wall: 17.074s.
