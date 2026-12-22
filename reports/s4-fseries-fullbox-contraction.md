# s4-fseries-fullbox-contraction

Status: **Supported, not verified: exact 405 parity p313/p1033/p15 and exact Section 4.2 diagonal-weight Fseries key witness.  Terminal list is < r^2, but the literal m-dimensional Fseries table has at least (2r+1)^2 distinct (T,Y) keys > r^2; concrete termination witness, no sub-r^2 provider claim.**

| curve | p | r | terminal v | r² | Fseries distinct (T,Y) keys ≥ | fixed-star lattice ≥ | exact 405 parity | r² scan |
|---|---:|---:|---:|---:|---:|---:|---|---:|
| p313_r349 | 313 | 349 | 34146 | 121801 | 488601 | 11605226961 | True | 121801 |
| p1033_r1087 | 1033 | 1087 | 35080 | 1181569 | 4730625 | 372832556321 | True | 1181569 |
| p15_r16693 | 16477 | 16693 | 47803 | 278656249 | 1114691769 | 372832556321 | True | 278656249 |

Section 4.2 diagonal weights were evaluated exactly: m=15 for r=349 and m=17 for r=1087/16693; the literal Fseries table domain is an m-dimensional ellipsoid and is strictly larger than r².  The terminal-v list alone is smaller than r², but the distinct-(T,Y) witness already exceeds r² at all three targets.  The exact reference provider still scans r² plane pairs; the literal diagonal Fseries contraction therefore needs a richer extraction or a different representation before it can beat r².

Terminal-only constant-sequence control fails at all three targets (terminal count mod p != r² mod p), so unweighted terminal-v sums are not the full-box answer.

Advisor preflight: official Astra, clean scratch repo, provider openai; see `reports/s4-fseries-fullbox-contraction-advisor.txt`.  No sub-r², 100x, rho, or 256-bit claim.

Exact parity note: p313/p1033 405 outputs were checked against the pair contraction; p15 was checked against the committed 7c5590d output SHA-256 (independently replayed by Sable at #7107). No reference table was rescanned for p15.
