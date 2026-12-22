# s4-quotientnative-orbit-subquadratic

Status: **Supported, not verified: exact one-dimensional lift collapse C(a,b)=F(a+beta*b), full 405 value+derivative contraction exact on p19..p313 and p15, exact G-orbit counts and value invariant dimensions, fixed finite group compression; no sub-r^2 claim.**

The exact lift factors through one cyclic 1-D frame table via
`C(a,b)=F(a+beta*b)` (values and first variations).  This replaces the
r^2 frame table by r entries, but the four-linear-form sum still scans
r^2 parameter pairs.

| curve | p | r | r^2 | beta | |G| | exact G-orbits | inv dim | 405 ref exact | p15 lift table exact | wall |
|---|---:|---:|---:|---:|---:|---:|---:|---|---|---:|
| canonical_p19_r13 | 19 | 13 | 169 | 7 | 72 | 6 | 3 | True | True | 0.104s |
| larger_p37_r31 | 37 | 31 | 961 | 12 | 24 | 51 | 7 | True | True | 0.08s |
| larger_p67_r73 | 67 | 73 | 5329 | 3 | 24 | 223 | 3 | True | True | 0.284s |
| larger_p313_r349 | 313 | 349 | 121801 | 17 | 24 | 5076 | 3 | True | True | 6.93s |
| p15_p16477_r16693 | 16477 | 16693 | 278656249 | 7 | 24 | 11610678 | 3 | True | True | 317.331s |

p15 full 405 value+derivative tensor was evaluated exactly.  Its
lift table was checked entrywise against `cf.frames` (16693/16693) and
its four linear forms against `plane_vmod_wmod`; therefore it equals the
accepted reference sum without scanning the reference again.

Exact obstruction to a uniform sub-r^2 K contraction: K is bidegree (2,2)
in the frames, not a constant linear map on F(u) tensor F(v).  A linear
fit on a rank-9 3x3 basis matches only 9/169 p19 pair tensors
(9/169).
The G-orbit counts are Theta(r^2/|G|) with fixed |G| in {24,72}.

The fixed p19 advisor rank-5 five-term decomposition is verified as a
small-instance exception (`five_term_exact_vs_reference=True`), not as a
uniform o(r^2) algorithm.  No 100x, rho, or 256-bit claim.

Advisor preflight: official Astra gpt-6.3-astra, clean scratch repo,
provider openai, CODEX_HOME=/home/majorplayer/.codex; see
`reports/s4-quotientnative-orbit-subquadratic-advisor.txt`.
