# s4-k4-expanded-entry-contraction

Status: Supported, not verified (independent replay pending).

Fused rank-one / contraction-order factorization of 88aa305 orbit coefficient tensors.

| curve | p/r | r^2 | orbits | nonzero entries | fused contractions | <r^2 | Fp2 muls | Fp2<r^2 | c/a/b/DdD exact | wall |
|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|
| canonical_p19_r13 | 19/13 | 169 | 6 | 99 | 46 | True | 171 | False | True/True/True/True | 0.055s |
| larger_p37_r31 | 37/31 | 961 | 51 | 1673 | 752 | True | 2858 | False | True/True/True/True | 0.129s |
| larger_p67_r73 | 67/73 | 5329 | 223 | 3555 | 1779 | True | 6225 | False | True/True/True/True | 0.170s |
| larger_p313_r349 | 313/349 | 121801 | 5076 | 81203 | 50752 | True | 182708 | False | True/True/True/True | 2.550s |
| larger_p1033_r1087 | 1033/1087 | 1181569 | 49233 | 787715 | 393858 | True | 1378504 | False | True/True/True/True | 23.932s |

Interface: `fused_route_labels(p,A,B,P,Q,r)` (no secret scalar) returns c/gcomp/g1, alpha/beta, D/dD, fused-contraction and exact multiplication counts.

Negative controls: omit-orbit, corrupt-contribution, wrong-label, vmod-shift all detected; rank factorizations assert A@B=M mod p.

Limits:
- primary < r^2 verdict: fused vector-valued contractions 46/752/1779/50752/393858 vs r^2 169/961/5329/121801/1181569 (true on all five rungs)
- nonzero expanded entries after orbit coefficient cancellation: 99/1673/3555/81203/787715 vs r^2 169/961/5329/121801/1181569 (below r^2 on p19/p67/p313/p1033; p37 is 1673>961)
- atomic Fp2 multiplications (pair products + final channel products) are 171/2858/6225/182708/1378504 vs r^2 169/961/5329/121801/1181569; they remain above r^2 under this 2+2 plan (p19 is 171 vs 169)
- Fp scalar linear-combination multiplications are counted separately as fp_scalar_muls and are not included in total_fp2_muls
- no claim that Lp[1/2,O(1)], 100x, or 256-bit is reached
- p1033/r1087 is the larger bounded rung; no 15-bit p16477/r16693 claim

Peak RSS: 646844 KiB; wall: 27.260 s.
