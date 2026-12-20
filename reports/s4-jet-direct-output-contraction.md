# s4-jet-direct-output-contraction

Status: Supported, not verified (independent replay pending).

Direct contraction of the verified five-channel jet recurrence into all 81 outputs.

## Declared-ball 5-channel jet-to-81 contraction

| curve | p/r | H | keys | jet terms | pairs | direct eq 5x81 | orbit reps | 24-exp | wall |
|---|---:|---:|---:|---:|---:|---|---:|---:|---:|
| canonical_p19_r13 | 19/13 | 16 | 8 | 13 | 787 | True | 0 | 0 | 1.077s |
| canonical_p19_r13 | 19/13 | 40 | 21 | 37 | 3355 | True | 0 | 0 | 0.436s |
| larger_p37_r31 | 37/31 | 16 | 8 | 13 | 787 | True | 0 | 0 | 1.079s |
| larger_p37_r31 | 37/31 | 40 | 21 | 37 | 3355 | True | 0 | 0 | 0.563s |
| larger_p67_r73 | 67/73 | 16 | 8 | 13 | 787 | True | 0 | 0 | 1.214s |
| larger_p67_r73 | 67/73 | 40 | 21 | 37 | 3355 | True | 0 | 0 | 0.496s |
| larger_p313_r349 | 313/349 | 16 | 8 | 13 | 787 | True | 0 | 0 | 1.506s |
| larger_p313_r349 | 313/349 | 40 | 21 | 37 | 3355 | True | 0 | 0 | 0.609s |
| larger_p1033_r1087 | 1033/1087 | 16 | 8 | 13 | 787 | True | 0 | 0 | 2.906s |
| larger_p1033_r1087 | 1033/1087 | 40 | 21 | 37 | 3355 | True | 0 | 0 | 0.831s |
| p15_p16477_r16693 | 16477/16693 | 16 | 8 | 13 | 787 | True | 0 | 0 | 7.485s |
| p15_p16477_r16693 | 16477/16693 | 40 | 21 | 37 | 3355 | True | 0 | 0 | 6.851s |

## Full [0,r)^2 direct 5-channel contraction via G-invariant output basis

| curve | p/r | r^2 | value dim | deriv dim | pivot comps/pt | Fp muls | total<r^2 | orbit reps | 24-exp | D analytic exact | 81 D/dD vs 4db | wall |
|---|---:|---:|---:|---:|---:|---:|---|---:|---:|---|---|---:|
| canonical_p19_r13 | 19/13 | 169 | 3 | 6 | 9 | 117456 | False | 0 | 0 | True | True | 0.809s |
| larger_p37_r31 | 37/31 | 961 | 7 | 16 | 23 | 67902 | False | 0 | 0 | True | True | 0.366s |
| larger_p67_r73 | 67/73 | 5329 | 3 | 16 | 19 | 321231 | False | 0 | 0 | True | True | 0.453s |
| larger_p313_r349 | 313/349 | 121801 | 3 | 16 | 19 | 4863639 | False | 0 | 0 | True | True | 2.407s |
| larger_p1033_r1087 | 1033/1087 | 1181569 | 3 | 16 | 19 | 46108731 | False | 0 | 0 | True | True | 3.834s |
| p15_p16477_r16693 | 16477/16693 | 278656249 | 3 | 16 | 19 | 10867621251 | False | 0 | 0 | True | None | 91.802s |

Advisor preflight: official Astra from clean finite-ring scratch repo; see reports/s4-jet-direct-output-contraction-advisor.txt. The advisor identified a rank obstruction if the 19 selected output forms are independent, and its bilinear-K collapse (<=3 distinct C[u]) is falsified by the bidegree-(2,2) K and >3 distinct C[u].

Limits:
- declared-ball recurrence is H=16/40 (8/21 support keys, 13/37 plane points); it is not the full [0,r)^2 box
- full [0,r)^2 direct contraction still enumerates r^2 plane points and its measured total Fp work is > r^2; no sub-r^2 total-work claim
- zero orbit representatives and zero per-orbit 24-entry expansions are reported explicitly
- the direct full-box 81-output contraction is exact on p19..p313 and verified against 4db063b; p1033 added as scaling rung; p15/r16693 ball recurrence and full-box invariant contraction are recorded when --include-p15 is used
- on p15/r16693 the full 4db063b route comparator was skipped for runtime (route_ok/route_eq_ok/D_dD_exact_vs_4db = null); D_analytic_equal, K rank 323/rows 328, B orthogonality, plane witness, t_hat=7 and [t_hat]P=Q all pass
- negative vmod-shift control is executed on p19/p37/p67/p313 (r<=349) and is null on p1033/p15 by declared bound; omit-origin, corrupt-component and wrong-label controls run on all six rows
- the 19-component G-invariant direct box contraction is an exact per-point linear reconstruction; it does not claim a lower bound below 19 products per point, and the full-box total Fp work is 39*r^2 + constant for j=0 curves (not below r^2)
- no Lp/100x/256-bit claim

Peak RSS: 525000 KiB; wall: 124.744 s.
