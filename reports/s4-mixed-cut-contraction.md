# s4-mixed-cut-contraction

Status: **Supported, not verified: exact shared pair-product contraction parity p19..p313, exact output flattening ranks, and exact support-preserving mixed-cut r^2 obstruction; field work > r^2 (no sub-r^2 or 100x claim).**

Mixed-cut definition: a four-index coefficient tensor `K` is split on `01|23`, `02|13`, and `03|12`; each separated summand contributes a Cartesian product of its two pair supports.

| curve | p | r | r^2 | shared 405 exact | S ranks (3 cuts) | D0 ranks (3 cuts) | all-5 total muls | muls/r^2 | wall |
|---|---:|---:|---:|---|---|---|---:|---:|---:|
| canonical_p19_r13 | 19 | 13 | 169 | True | 4/4/4 | 5/5/5 | 70746 | 418.615 | 0.017s |
| larger_p37_r31 | 37 | 31 | 961 | True | 1/1/1 | 2/2/2 | 402225 | 418.548 | 0.037s |
| larger_p67_r73 | 67 | 73 | 5329 | True | 4/4/4 | 6/5/6 | 2230296 | 418.521 | 0.198s |
| larger_p313_r349 | 313 | 349 | 121801 | True | 4/4/4 | 6/6/6 | 50974242 | 418.504 | 7.258s |

Advisor preflight: official Astra, clean scratch repo, provider openai, `CODEX_HOME=/home/majorplayer/.codex`; full advice and witness are in `reports/s4-mixed-cut-contraction-advisor.txt`.

General obstruction: when all six pairwise form determinants are nonzero, each `2+2` flattening of the coefficient tensor `K` is an `r^2 x r^2` permutation matrix, so its rank is `r^2`.  Every support-preserving separated summand is a Cartesian rectangle inside that permutation support, hence covers one coefficient position; the tight support-preserving mixed-cut width is `r^2`.

The shared pair-product contraction shares `B_{ij}=f_i f_j` and `E_{ij}=g_i f_j`, but still performs `405 r^2` final multiplications (plus `n(n+1)/2+n^2` precompute multiplications, `n=3r`) and `405(r^2-1)` additions.  It is a constant-factor improvement, not sub-r^2.  No 100x, rho, or 256-bit claim.
