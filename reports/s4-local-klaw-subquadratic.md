# s4-local-klaw-subquadratic

Status: **Supported, not verified: advisor p103/r17/B4 reproduced exactly; local K-law block/CRT exact 405 parity on p19/p37/p67/p313/p1033 (B=2 or 4, exact charged work); p15 is an exact finite-size termination witness with projected B=4 charge ~2.35e12 per channel.**

| case | p | r | B | exact 405 | field muls all5 | muls/r² | field adds all5 | inversions | wall |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|
| advisor_p103_r17_B4 | 103 | 17 | 4 | True | 6689025 | 23145.4 | 4347360 | 325 | None |
| p19_r13 | 19 | 13 | 2 | True | 1024875 | 6064.3 | 876105 | 180 | 0.072 |
| p37_r31 | 37 | 31 | 4 | True | 10613925 | 11044.7 | 6928365 | 360 | 0.48 |
| p67_r73 | 67 | 73 | 4 | True | 109762335 | 20597.2 | 71218230 | 595 | 4.639 |
| p313_r349 | 313 | 349 | 4 | True | 3404881935 | 27954.5 | 2207608965 | 2030 | 190.705 |
| p1033_r1087 | 1033 | 1087 | 2 | True | 13257595395 | 11220.3 | 11313094110 | 5635 | 1269.183 |

Advisor p103/r17/B4 one-channel reproduction: `M=1,337,805`, `A=869,472`, `I=65`, `Q=48`, `N=17`, `U=816`, exactly matching `dc82d89` (value plus four arbitrary-slot variations exact).

For real curves, the block recurrence is exact on p19..p1033; grouping had `U=Q*N` (no seed collisions) in every executed run, so the measured charge is `~O(Q*N*B^2) = O(Q*r^2)`, not sub-r² at these finite sizes.  At p15, B=4 has Q=83 primes and ungrouped one-channel charge `2.354e12` field muls (all five `1.177e13`) vs `r²=278,656,249`; this is the concrete termination witness.  No sub-r²/100x/rho/256-bit claim is made.

The p15 direct 405 hash is the accepted `7c5590d` hash `9d621802f4214ef6...`; p15 local block/CRT was not run.

## Charged bookkeeping

The field `M` columns above include H setup/precontraction, pivot products, grouping additions, recurrence products, recurrence additions, and the CRT scalar multiplications `81*Q` per channel.  Pivot inversions are `5*r` (one per frame per channel), CRT inversions are `5*Q`, and integer reconstruction is `2*81*Q` per channel: p19 18,630; p37 33,210; p67 37,260; p313 46,170; p1033 32,400; advisor p103/r17 38,880.  Integer reconstruction is reported separately from the field-operation counters, exactly as in the advisor probe.

p15 projected ungrouped all-five charges (`U=Q*N`, no collisions): B=2 `3.997e12` muls, B=4 `1.177e13` muls, B=8 `2.217e13` muls; ratios to `r^2` are 2,869 / 8,448 / 15,911.  The p15 local block was therefore not executed; the accepted `7c5590d` direct/reference 405 hash `9d621802f4214ef6...` is the parity witness.
