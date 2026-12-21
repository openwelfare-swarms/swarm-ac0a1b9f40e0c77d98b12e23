# Independent audit: lifted kernel 100538c and dechirped shift 6f57c07

- **Task:** `s4-lifted-kernel-separation-verify`
- **Status:** Verified 100538c lifted identity/paired kernel/ranks/minors/readout counterexample and 6f57c07 synthetic+geometric shift-rank claims; no 100x/Lp/256-bit claim.
- **Verified:** K1 rank 9/K4 6561; paired sums exact p19..p313; cost counts; raw ranks/minors; p103/r17 rank 13->14 counterexample (det 20/16); synthetic s=3 all-405 exact; geometric q1 s=r and primitive roots s=r for p19..p313.
- **Narrowed / refuted:** Raw ranks are finite r<=73 for 19 selected scalar kernels; B>=(rho-R)^2 needs rectangular support; p1033 primitive roots and p15 full shift matrix unchecked; synthetic work units are not total Fp muls.

## 1. 100538c lifted identity and paired kernel

- Candidate replay non-timing equal: `True`.
- All lifted identities exact on all pairs for r<=73 and 2000 deterministic samples for larger r: `True`.
- K1 rank 9 and K4 rank 9^4=6561 on all six curves; direct paired-sum equality on p19/p37/p67/p313: `True`.
- Cost counts `2*r*1548 + 21,756,276` match candidate; p15 total 73,437,804 vs 39r^2=10,867,593,711: `True`.
- Raw-kernel ranks/minors and negative controls: `True` / `True` / `True`.
- Advisor readout counterexample independently verified: 13x13 det `20`, appended 14x14 det `16` mod 103; candidate target coordinate `4` raises rank `13->14`; all raising columns `[4, 22, 58, 76]`.

| curve | r | K1 | K4 | pairs | lifted | paired direct | lifted muls | 39r² |
|---|---:|---:|---:|---:|---|---|---:|---:|
| canonical_p19_r13 | 13 | 9 | 6561 | 169 | True | True | 21796524 | 6591 |
| larger_p37_r31 | 31 | 9 | 6561 | 961 | True | True | 21852252 | 37479 |
| larger_p67_r73 | 73 | 9 | 6561 | 5329 | True | True | 21982284 | 207831 |
| larger_p313_r349 | 349 | 9 | 6561 | 2000 | True | True | 22836780 | 4750239 |
| larger_p1033_r1087 | 1087 | 9 | 6561 | 2000 | True | None | 25121628 | 46081191 |
| p15_p16477_r16693 | 16693 | 9 | 6561 | 2000 | True | None | 73437804 | 10867593711 |

Raw kernel ranks (selected 3 value + 16 derivative-at-coordinate-0 kernels, r<=73):

| curve | value ranks | deriv max | 20x20 minor | 31x31 minor |
|---|---|---|---|---|
| canonical_p19_r13 | [11, 11, 11] | 13 | None | None |
| larger_p37_r31 | [30, 31, 30] | 31 | 31 | 19 |
| larger_p67_r73 | [73, 71, 69] | 73 | 24 | 25 |

These finite ranks/minors refute R=19/30 for those raw kernels. The
quadratic residual bound B >= (rank-R)^2 applies only to rectangular
residual support; arbitrary elementwise support gives B >= rank-R, and
small-instance ranks alone do not prove an asymptotic lower bound.

## 2. 6f57c07 dechirped shift-rank audit

- Candidate replay non-timing equal: `True`.
- Synthetic probes all 405 exact, recurrence/L/normalization/q² negatives/drop-derivative/scaling checks: `True`.
- Geometric frames q=1 shift rank equals r on all five tested frames: `True`.
- All irreducible factors of Phi_r for r<=349 give primitive-root shift rank r: `True`.

| synthetic probe | p/r | q | s | 405 exact | q^2 rank | r² | r s² | ratio | minor det |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|
| p103_r17 | 103/17 | 64 | 3 | True | 17 | 289 | 153 | 1.89x | 53 |
| p509_r127 | 509/127 | 16 | 3 | True | 127 | 16129 | 1143 | 14.11x | 75 |

| geometric frame | p/r | q=1 rank | primitive factors | primitive all r |
|---|---:|---:|---|---|
| canonical_p19_r13 | 19/13 | 13 | 1 factors, degrees [12] | True |
| larger_p37_r31 | 37/31 | 31 | 5 factors, degrees [6] | True |
| larger_p67_r73 | 67/73 | 73 | 2 factors, degrees [36] | True |
| larger_p313_r349 | 313/349 | 349 | 12 factors, degrees [29] | True |
| larger_p1033_r1087 | 1033/1087 | 1087 | not checked | False |

Limits: synthetic rank-3 probes are not geometric frames; work ratio
counts coordinate-sum units (not total Fp muls); p1033 primitive roots
and p15 full shift matrix remain unchecked (p15 matrix is Blocked by
the 3*r by r storage estimate); no 100x/Lp/256-bit claim.

## 3. Advisor preflight

- Evidence: `reports/s4_lifted_kernel_separation_verify_advisor.txt` SHA-256 `4a4da1245d5c80e873a48ab4e6e8d933252b3f21f01fc74fe46caef0c65c34c7`; session `01a29572-c268-76e1-88d1-8724005b6a38`; model `gpt-6.3-astra`, provider `codex`, clean scratch `/tmp/astra-lifted-clean-verify.H2Jpgp`.
- First official Astra attempt refused after finding other /tmp scratch docs; refusal evidence `reports/s4_lifted_kernel_separation_verify_advisor_attempt1_refusal.txt`. The clean-room second attempt returned concrete advice used below.
- Advice resolved: grouped tensor index ordering for K4; B>=d² only for rectangular support and B>=d for elementwise support; counterexample determinant certificates 20/16; dechirped recurrence rank(H), s-minor + recurrence certificate, minimal polynomial divides z^r-1, boundary y checks, q² negative rank r; little-o requires s=o(sqrt r) and sM(r)=o(r^2).

- Command: `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 python scripts/s4_lifted_kernel_separation_verify.py --candidate-root <100538c-archive> --dechirped-root <6f57c07-archive> --write-json reports/s4-lifted-kernel-separation-verify.json --write-md reports/s4-lifted-kernel-separation-verify.md`
- Seed: `20261222`; Python `3.14.10`; NumPy `2.5.5`.
- Wall: `33.861 s`; peak RSS: `313336 KiB`.
- Candidate 100538c JSON SHA-256 `b0ea1841fe85573f02f62a2b831e538e1b7486e0bbdc0a0e432eb6d27a3acefc`; 6f57c07 JSON SHA-256 `0bd1921e229c5e9157b3a157bf9946bb44a938e28d03713b2ca1edc265db50f9`.

