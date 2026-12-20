# s4-lifted-kernel-separation

Status: Supported, not verified.

| curve | p/r | K1 rank | K4 rank | lifted identity | paired direct exact | lifted muls | 39r^2 | wall |
|---|---:|---:|---:|---|---|---:|---:|---:|
| canonical_p19_r13 | 19/13 | 9 | 6561 | True | True | 21796524 | 6591 | 0.178s |
| larger_p37_r31 | 37/31 | 9 | 6561 | True | True | 21852252 | 37479 | 0.177s |
| larger_p67_r73 | 67/73 | 9 | 6561 | True | True | 21982284 | 207831 | 0.914s |
| larger_p313_r349 | 313/349 | 9 | 6561 | True | True | 22836780 | 4750239 | 6.716s |
| larger_p1033_r1087 | 1033/1087 | 9 | 6561 | True | None | 25121628 | 46081191 | 0.167s |
| p15_p16477_r16693 | 16477/16693 | 9 | 6561 | True | None | 73437804 | 10867593711 | 1.374s |

Advisor counterexample (no universal linear readout):
- p=103, r=17, distinct C=17, K identity exact=True, paired matrix rank=13, unpaired target coordinate 4 raises rank to 14.

Advisor evidence: reports/s4-lifted-kernel-separation-advisor.txt. Sharp elementwise residual bound B >= max(0, rank(P)-R); quadratic (rank(P)-R)^2 requires rectangular residual support.

Limits:
- lifted paired kernel computes W_sum=sum T(h,j) outer T(h,-j), not the unpaired S=sum T(h,j); advisor counterexample proves no universal linear readout exists
- total_lifted_muls is a naive upper-bound count including the constant 1296^2 outer-product and four 36-way tensordot stages; the asymptotic X_sum/Y_sum cost is 1548*r per sum (O(r)) plus O(1) K4 application, not an optimized circuit count
- p15 lifted value total 73,437,804 Fp muls vs 39*r^2=10,867,593,711 is for the 6561-coordinate paired value tensor only, not the unpaired 405 route outputs and not a total-route 100x claim
- physical dC fixed-K linearization check is recorded separately; the 5-channel recurrence uses the formal jet lift, not this physical fixed-K linearization
- raw scalar kernel ranks are exact for r<=73; nonzero minors refute R=19/30 on p67; for a rectangular residual Q of area B the bound is B >= (rank(P)-R)^2, while for arbitrary elementwise support the sharp bound is B >= max(0, rank(P)-R)
- advisor counterexample p=103/r=17 proves no universal linear readout from paired sums to unpaired S (paired rank 13, target unpaired coordinate raises rank to 14)
- no Lp/100x/256-bit claim

Peak RSS: 135940 KiB; wall: 11.361s.
