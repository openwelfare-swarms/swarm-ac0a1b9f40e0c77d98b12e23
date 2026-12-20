# s4-k4-cp-term-compression

Exact first-order jet-CP compression of the `bd9231a` K4 derivative recursion. Each jet term stores four factor pairs `(v_f, w_f)` and represents all five channels (value plus four factor derivatives) at once.

## Summary

| curve | p/r | r^2 | D1 jet square pairs | D1 channel-equiv before norm | D1 channel-equiv after norm | final D1 jets | final D1 channel-equiv | candidate parity | wall |
|---|---:|---:|---:|---:|---:|---:|---:|---|---:|
| canonical_p19_r13 | 19/13 | 169 | 521 | 2431 | 1992 | 61 | 277 | 50 keys/250 arrays, mismatches=0 | 0.472s |
| larger_p37_r31 | 37/31 | 961 | 521 | 2521 | 2061 | 61 | 277 | 50 keys/250 arrays, mismatches=0 | 0.535s |
| larger_p67_r73 | 67/73 | 5329 | 521 | 2517 | 2061 | 61 | 277 | 50 keys/250 arrays, mismatches=0 | 0.527s |
| larger_p313_r349 | 313/349 | 121801 | 521 | 2521 | 2061 | 61 | 277 | 50 keys/250 arrays, mismatches=0 | 0.787s |

## What was compressed

- `bd9231a` carried five independent CP lists and expanded every `U'*V + U*V'` derivative product as two separate CP terms. A jet term folds the product rule into `dy_f = T_f(du_f,v_f)+T_f(u_f,dv_f)` and normalizes shared value factors; cancellation emits exact pure-derivative jets.
- The K_D pivot row is selected before multiplication and the selected block is stored as nonzeros. Across the four factors, D=4 uses 7,312 nonzeros instead of 121,500 selected-block entries (and 1,822,500 entries in four full 225x2025 K_D blocks); D=2 uses 468 vs 5,400 (32,400 full); D=1 uses 64 vs 432 (1,296 full).
- The old 303,750-entry materialized K4 row validation is replaced by an exact factorwise rank-one check: 6 rows x 4 factors x 15 entries = 360 per curve, with the shifted-sum negative control still detected.

## Negative controls and exactness

- canonical_p19_r13: corrupt value=True, drop derivative=True, K4 exact=True, K4 negative=True, factorized rows exact=True, factorized negative=True.
- larger_p37_r31: corrupt value=True, drop derivative=True, K4 exact=True, K4 negative=True, factorized rows exact=True, factorized negative=True.
- larger_p67_r73: corrupt value=True, drop derivative=True, K4 exact=True, K4 negative=True, factorized rows exact=True, factorized negative=True.
- larger_p313_r349: corrupt value=True, drop derivative=True, K4 exact=True, K4 negative=True, factorized rows exact=True, factorized negative=True.

## Relation to r^2

- p=19/r=13 (r^2=169): raw D1 square jet pairs 521 > 169, but the final D1 table has 61 jet terms < 169; channel-equiv 277 > 169.
- p=37/r=31 (r^2=961): raw D1 square jet pairs 521 < 961, final D1 jets 61 < 961, and final channel-equiv 277 < 961; normalized square channel-equiv 2061 > 961.
- p=67/r=73 and p=313/r=349: all four measured D1 metrics are below r^2.

All five channels matched independent direct enumeration at every level/mask (`D=4,2,1`) on every curve, and the final D1 tables matched `bd9231a` on all compared keys/channels. `db07187` differs from `bd9231a` only in its replay receipt report line.

## Honest limits

- finite checked curves only (p=19/37/67/313), cutoff H=16, fixed K4 linear shift convention
- D1 square jet-pair count is 521 (constant at these cutoffs) and is below r^2 at p37/p67/p313, not at p19/r13
- final D1 table has 61 jet terms (<169=r^2 at p19) and 277 channel-equivalent components
- no Lp[1/2,O(1)], no 100x, no 256-bit, and no whole-route claim

Peak RSS: 475192 KiB (process including bd9231a parity replay when --candidate-root is supplied); total wall: 35.811 s.
