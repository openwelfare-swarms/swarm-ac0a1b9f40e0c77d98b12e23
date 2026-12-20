# s4-k4-stream-noquadratic

Status: Supported, not verified (independent replay pending).

Exact extended-symmetry support contraction replacing ead964e's r^2 streamed wrapper.

| curve | p/r | r^2 | group | support orbits | 3*orbits | expanded req. entries | 3r^2 baseline | c/a/b/DdD exact | wall |
|---|---:|---:|---:|---:|---:|---:|---:|---|---:|
| canonical_p19_r13 | 19/13 | 169 | 72 | 6 | 18 | 155 | 507 | True/True/True/True | 0.281s |
| larger_p37_r31 | 37/31 | 961 | 24 | 51 | 153 | 1673 | 2883 | True/True/True/True | 0.451s |
| larger_p67_r73 | 67/73 | 5329 | 24 | 223 | 669 | 5331 | 15987 | True/True/True/True | 2.233s |
| larger_p313_r349 | 313/349 | 121801 | 24 | 5076 | 15228 | 121803 | 365403 | True/True/True/True | 2.569s |

Interface: support_route_labels(p,A,B,P,Q,r) accepts public curve data plus Q (no secret scalar) and returns c/gcomp/g1, alpha/beta, D/dD, support counts and zero-setup counters; setup_hs uses E[3] norm_W recovery with base_norm_W / inner_inverse / base_find_E3 counters all 0.

Negative controls: omit-orbit, corrupt-transform, wrong-label, vmod-shift all detected on all curves; transform identity exact on all checked points.

Operation model: exact Fp/Fp2; orbit support is strictly below r^2 (6<169, 51<961, 223<5329, 5076<121801). Expanded selected tensor entries are 155/1673/5331/121803 vs 3r^2 baseline 507/2883/15987/365403; p37 and the p67/p313 totals (r^2+2, fixed origin) remain above r^2 at the expanded-entry level. Exact Fp2/Fp multiplication formulas are in the JSON.

Prior receipt corrections: p37 sparse K_D nnz (D4/D2/D1) = 27,760/1,332/128 (p19/p67/p313 = 7,312/468/64); D1 sparse K muls = 100,032/200,064; input-outer charge = 56,268; vectorized subtotal = 156,300/256,332. ead964e H=40 ball pair breakdown D4/D2/D1 = 201/665/2489 (3355 total), dense-Krow + input-outer vectorized muls = 87,263,244 + 7,755,048 = 95,018,292.

Limits:
- the sub-r^2 claim is for the orbit-support count: 6/51/223/5076 < r^2=169/961/5329/121801; 3 labels per orbit is 18/153/669/15228 < r^2
- expanded required tensor entries are 155/1673/5331/121803 vs 3r^2=507/2883/15987/365403: p19 is 155<169, p37 is 1673>961, p67 is 5331=5329+2, p313 is 121803=121801+2
- the +2 at p67/p313 is the fixed origin orbit (0,0) needing 3 entries; excluding that O(1) origin orbit gives bulk 5328<5329 and 121800<121801, but bulk p37 is 1670>961
- no claim that expanded Fp/Fp2 multiplication count is < r^2 on p37/p67/p313; exact Fp2/Fp formulas are reported in the JSON
- transform identity was checked on every point for r<=73 and a deterministic 128-point sample for r=349; exact full-route parity is checked on all four curves
- no Lp[1/2,O(1)], 100x, or 256-bit claim

Peak RSS: 159284 KiB; wall: 5.542 s.
