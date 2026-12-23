# s4-local-klaw-grouping-cutthrough

Status: **Supported, not verified: Q_g is injective on every executed d04f970 row (ker Q_g trivial), so ker Q_g subseteq ker O_label holds; direct mod-p quotient evaluation removes all grouping keys and CRT, exact 405 parity p19..p1033, but remains O(r^2) with direct/B4 ratios ~245-412 r^2 (no sub-r^2 claim).**

| case | p | r | B | direct 405 exact | direct M | d04f970 M | reduction | direct M/r² | wall |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|
| p19_r13 | 19 | 13 | 2 | True | 45396 | 1024875 | 22.6x | 268.6 | 0.008s |
| p37_r31 | 37 | 31 | 4 | True | 471672 | 10613925 | 22.5x | 490.8 | 0.059s |
| p67_r73 | 67 | 73 | 4 | True | 2298897 | 109762335 | 47.7x | 431.4 | 0.29s |
| p313_r349 | 313 | 349 | 4 | True | 50852106 | 3404881935 | 67.0x | 417.5 | 7.508s |
| p1033_r1087 | 1033 | 1087 | 2 | True | 290770326 | 13257595395 | 45.6x | 246.1 | 82.73s |

Q_g maps a block to the reduced three-column corner-seed key used by d04f970 grouping.  In every executed row d04f970 had U=Q*N, so Q_g is injective and ker Q_g is the diagonal; inclusion in ker O_label holds vacuously.  The negative control progressively coarsens Q_g: dropping the third sequence column on p19/B=2 still leaves 39 distinct keys, while keeping only the first sequence column gives 13 keys with 26 colliding blocks; the witness pair (blocks (0,0) and (5,4), q=2) has different output label hashes 86bf36c43c5a097b vs 5d8f68d3b127972f, proving the collapsed state is output-visible.  The direct quotient evaluator above uses the same K-law recurrence over F_p, carries each slot weight per block, and materializes neither grouping dictionaries nor CRT states.  It reduces the d04f970 multiplication count by one to two orders of magnitude (factors shown), but remains ~O(r^2) at finite sizes; no sub-r^2/100x/rho/256-bit claim.

p15 direct quotient projection: B=2 68,345,515,566 muls (245.3 r²), B=4 114,904,875,168 muls (412.4 r²); accepted direct hash `9d621802f4214ef6...`.  p15 local quotient was not executed; this is the termination witness.
