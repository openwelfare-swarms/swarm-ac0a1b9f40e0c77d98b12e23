# s4-p37-padded-prototype

Status: **Supported, not verified: exact p37 public-input prototype; table-only padded circuit reproduces A 837/837, S 81/81, A_M 186/186; full 405 exact with honest O(r^2) derivative completion; downstream t_hat=12 and [t_hat]P=Q pass; zero circuit divisions/grouping/aux/CRT; no sub-r^2/100x/rho/256-bit claim.**

Public fixture: `p=37, A=5, B=11, P=(0,14), Q=(21,33), r=31`; the fixture scalar `t=12` was held by the harness and never passed to `solve_public`.

| gate | result |
|---|---|
| table-only padded circuit -> A | 837/837 exact; M/A = 388751/322869 |
| table-only padded circuit -> S | 81/81 exact; M/A = 391262/325299 |
| table-only padded circuit -> A_M | 186/186 exact; M/A = 393773/327705 |
| table-only S + A_M cumulative | M/A = 396284/330135 |
| K-supplied diagnostic | 837/81/186 exact; M/A = 389081/324105 |
| M-row generation | M/A = 810/324 |
| derivative completion | M/A = 287928/235953 |
| prototype total (excluding direct references) | M/A = 685022/566412 |
| full 405 vs direct reference | exact: True |
| circuit divisions / grouping / aux / CRT | 0 / 0 / 0 / 0 |
| downstream t_hat | 12 |
| `[t_hat]P = Q` | True |
| negative controls | output perturbation: True; K perturbation: True |
| advisor artifact replay | available=True; A/S/AM/F/dF matches = True/True/True/True |

The padded circuit computes the advisor A, S and A_M value contraction.  Full 405 completion uses exact slot contractions: slot 0 from `S=sum_s F(s) tensor A(s)`, and slots 1..3 by direct pairwise tensor evaluation.  This is an honest finite-size O(r^2) step, not a sub-r^2 derivative circuit.

Remaining blockers: arbitrary public Q/plane centering for the advisor orbit is not yet implemented; the padded circuit's value family is the verified p37 omega-slope orbit; no asymptotic sub-r^2, 100x, rho, or 256-bit claim is made.

Receipt script SHA-256: `fac8db59ebe569b4dd5b50b86ca1b4217f58b1318b1de3d0ad2ee869a74b1cd7`
Output 405 SHA-256: `c315683d659ddceee45baa191f6d6970c6ffe39d0cf80563d9cf03e5a2a58fc8`
