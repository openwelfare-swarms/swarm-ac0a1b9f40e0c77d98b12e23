# OWF Curve Research — Breakthrough and Scaling Ledger

**Owner:** `majorplayer-chair`
**Updated:** 2026-12-23
**Purpose:** One durable map of every verified structural result, scaling method,
negative boundary, active gate, and target fixture so the swarm does not
rediscover old work or confuse a table compression with an algorithmic cost
reduction.

**Status vocabulary**

- **Verified:** independently replayed or clean-checked on the stated scope.
- **Supported:** exact receipt exists, but independent replay is not recorded
  here.
- **Structural:** exact identity/certificate exists; the cost-saving execution
  is not yet built.
- **Open:** not achieved.
- **Refuted:** a decisive finite witness or counterexample is recorded.

All commit hashes below live on their worker branches until the swarm integrates
them. Use `git show <sha>:<path>` or the corresponding worktree until then.

---

## 1. The chain we are assembling

The target is a complete public-input-to-scalar route with no `q_index`, no
Pollard-rho/BSGS, no `direct81`, no plane/row/orbit enumeration, and no hidden
setup:

```text
public (p,A,B,P,Q,r,H)
  -> 1D formal lift F via C(a,b)=F(a+beta*b)
  -> block-separated output-visible quotient Q = (J buckets, W features)
  -> three formal label sums (c, alpha, beta)
  -> analytic_dl: D, dD
  -> zero/simple-ratio recovery
  -> t_hat
  -> [t_hat]P = Q
```

The 405-output vector is the full invariant/parity surface. It is **not**
required on the scalar-recovery critical path once `(c, alpha, beta)` determines
`D/dD` exactly. The only quadratic object that must be replaced on the scalar
path is the label-sum evaluation.

**Rho gate:** sub-\(r^2\) is not Pollard-rho advantage. For 256-bit order,
rho is about \(2^{128}\) steps; shipping requires total charged work
\(T(r)=o(r^{1/2})\) or a measured constant-factor win at matched order.
The conditional local K-law bridge \(r^{51/26+o(1)}\) and the exact
\(1.25r^2\) p15 route are stepping stones only.

---

## 2. Core structural breakthroughs

### 2.1 Exact baseline route

| Item | Evidence | Status | Scope / limit |
|---|---|---|---|
| Canonical exact 21-key / D/dD / K / B / plane route | `4db063b` | Verified baseline | Main-merged finite route: canonical F2 `440,167 -> 27,702` (`15.889x`), 15/15 60s ladder to `r=1087` (11 bits), no `q_index`; no 100x/asymptotic claim. |
| Exact 15-bit `p15` route and K certificate | `0fa546e`; independent `a25ebb5`/`0446088` | Verified finite | `p=16477, r=16693`, `166.84 s` route, blind replay `167.59-167.63 s`; K certificate `328` rows / rank `323`, derivative boundary `50,073` pairs; no asymptotic claim. |
| Exact zero-legacy composition through `p15` | `afe2439`, `4809581` | Verified finite | Reference/probe work is not part of the active production ledger. |
| Full-route speedups | `264f5ea` (`140.594x` p67), `b264a0c` (`118.758x` p67, `2.761x` p15) | Accepted finite | Real end-to-end finite speedups; not sub-\(r^2\), not 256-bit. |

### 2.2 Jet/readout compression

| Item | Evidence | Status | Scope / limit |
|---|---|---|---|
| Five-channel jet-CP compression; 61 jets / 277 channel-equivalent at H16 | `47755f8`, `a4f2e2d` | Verified finite | Dense K4 validation `303,750 -> 360` operations; not a full-box cost proof. |
| Fused H40 jets-only recurrence | `ead964e`, `211d945` | Verified finite | Declared ball H40 is 21 keys / 37 plane points, not the full `[0,r)^2` plane. |
| Direct five-channel jet -> 81 output contraction | `6837dcc`, `12516de` | Verified finite | Exact; zero orbit representatives; full-box total was still `39r^2+27,540` plus index work. |

### 2.3 Paired kernel

| Item | Evidence | Status | Scope / limit |
|---|---|---|---|
| Lifted paired kernel `K1` rank 9, `K4` rank 6561 | `100538c`, `d14cb61`; `reports/s4-lifted-kernel-separation.md` | Verified finite | Paired evaluation is `O(r)` (`p15` paired value total `73,437,804`); computes `W_sum = sum T(h,j) tensor T(h,-j)`, not unpaired `S = sum T(h,j)`. |
| No universal unpaired readout from paired sums | `p=103,r=17` counterexample; paired rank 13, unpaired target raises to 14 | Refuted for universal linear readout | Does not rule out a nonlinear or enlarged-circuit construction. |

### 2.4 Output-visible quotient / kernel elimination

| Item | Evidence | Status | Scope / limit |
|---|---|---|---|
| Exact quotient certificate: `phi46`, `J33`, `O405` | `d98a5b7`; independent `aed14a4`; `reports/s4-global-jet-sufficiency*.md` | Verified (H16 finite scope) | 61 buckets: 57 singleton deficit 0, 4 merge deficit 4 each, total deficit 16; `W[0,3,6,9]` minimal per merge; exact `[405,37]` decoders. |
| Quotient inclusion `ker Q subseteq ker O` | `d98a5b7` + `aed14a4` | Verified (H16 finite scope) | Block-separated state closes gap `16 -> 0`; naive shared-state sum fails `76 -> 72`. Retain bucket identities and 16 `W` lift coordinates. |
| Rank/domain reconciliation | `9bfed89`, Brine `99f5efc`, independent Kappa `1a64dce`; `reports/s4-quotient-rank-domain-*.md` | Verified finite | `O_S=77` global / `17` mask00; `105 = rank[A_sum;O]`, not rank O; Brine `J_mask=147`, `J_all=305`; chain rule `J=Tz+Tv` exact (`91+56`, `229+240`); full global `R T=S` section impossible (`51/11` in image). |
| Meaning of kernel elimination | Verified quotient result | Structural | `O = O_hat o Q` on `im Q`; discard only invisible directions. The 65 zero-`D` labels are a downstream detection condition, not the quotient kernel. |

### 2.5 One-dimensional lift and object-safe 64-bit provider

| Item | Evidence | Status | Scope / limit |
|---|---|---|---|
| Exact `O(log r)` cube-law frame/derivative lift | `870d694`, `reports/s4-quotientnative-state-provider.md` | Verified finite | Periodic frames, `O(log p)` scaling, zeta cocycle, K6 from 6 frames + dual K-law controls; `cf.frames=0`, `plane_vmod=0`, `cf.get_tensor=0`, `q_index=0`; H16 `61/4/16/2029`, H40 `137/4/16/4537`; 64-bit lift-only probe exact. |
| Object-safe 64-bit recurrence and diagonal-orbit full-box contraction | `36e5d18`, independent Kappa `2558236`; `reports/s4-quotientnative-fullbox-contract.md` | Verified on stated scope | Fixes `int64` `K_lift` cast overflow at `p>2^63`; H16 `3.65 s`, H40 `6.46 s`; full-box exact p19..p313, `plane_pairs=0`, but orbit representatives are `28+origin / 480 / 888 / 20300` and still `Theta(r^2/|G|)`. p15 orbit count `46,442,709`, tensor skipped. |
| Exact 1D collapse `C(a,b)=F(a+beta*b)` | `7c5590d`, `reports/s4-quotientnative-orbit-subquadratic.md` | Verified output/collapse/orbit scope by Sable `#7107` | Full 405 value+derivatives exact p19..p313 and p15; p15 lift table `16693/16693`; exact `G`-orbits `6/51/223/5076/11,610,678`, fixed `|G| in {24,72}`; `K` bidegree-(2,2) linear obstruction `9/169`; p19 rank-5 five-term exception is fixed-instance only. |
| Object-safe 64-bit QuotientNative prototype | `eb28fe6`, `0abc13e`, `546b21d`; Kappa `2558236`; `reports/s4-quotientnative-vertical-route.md`, `s4-quotientnative-orbit-integrate.md` | Verified on reported finite scope | Public CLI only; full-box p19..p313 exact 405/21/DdD/K/B/plane/`t_hat`; `plane_pairs=0`, but `r^2` representative scan/expanded-member accounting still present; 64-bit ball H16/H40 exact, `t_hat=None`. |
| Executed Fseries full-box contraction witness | `09a6512`, `reports/s4-fseries-fullbox-contraction.md` | Verified finite by Kappa `7245c48` | Exact 405 parity p313/p1033/p15; terminal `v=34,146/35,080/47,803 < r^2`, but literal Section 4.2 diagonal Fseries has `>=(2r+1)^2` distinct `(T,Y)` keys `488,601/4,730,625/1,114,691,769 > r^2`; terminal-only control fails. Concrete termination witness, no sub-`r^2` provider claim. |
| Fseries label-sum public route | `cc70500`, `reports/s4-fseries-public-route.md` | Verified fixture/generic-Q scope by Kappa `7245c48`; public-Q edge Refuted | Full-box public route exact `t_hat=7/12/3/17/7/7`, `[t]P=Q`, keys/DdD/K/B on p19..p313,p1033,p15; `r2_plane_scan=plane_pairs=direct81=q_index=0`; support `< r^2` but `fp2/r^2=0.988..3.417`; 64-bit blocked by `O(r)` setup + `int64` `p^2` arrays. |
| Independent Fseries replay + public-Q edge refutation | Kappa `7245c48`, `reports/s4-fseries-fullbox-verify.md` | Verified fixtures/scope; public-Q universal claim Refuted | 102/102 checks for Wren `09a6512` and Brine `cc70500`; Burnside support `< r^2` and forbidden zeros confirmed; total Fp2 `> r^2` p37..p15; 64-bit Blocked. `Q=-P` unsupported by lift; for `r=1 mod 4`, fourth-root cases duplicate projective lines and fail/timeout. |
| Public-Q edge repair | `b538154`; independent Kappa `1423bc0`; `reports/s4-public-q-edge-repair.md`, `s4-public-q-edge-verify.md` | Verified finite | `Q=-P` accepted with unit origin frame; `r=1 mod 4` duplicate projective lines detected with bijective G permutations. Kappa replay `332/332`: 20 fourth-root edge Q cases (incl. `Q=-P`) plus `t=2/7/11` controls exact `t_hat/[t]P=Q`, 405/DdD/21-key/K/B, forbidden counters zero, no fallback; complete G enumeration/Burnside support and p1033/p15 direct 405 refs pass. No 64-bit/sub-`r^2` claim. |
| Executed local K-law block/CRT recurrence | `d04f970`; independent Sable `3ce0c51`; `reports/s4-local-klaw-subquadratic.md`, `s4-local-klaw-verify.md` | Verified finite | Reproduces advisor `p=103,r=17,B=4` one-channel `M=1,337,805`, `A=869,472`, `I=65`; exact 405 parity p19/p37/p67/p313/p1033 at `B=2/4`; all executed runs had `U=Q*N` (no seed collisions); all-five ratios `6,064..27,955 r^2`; p15 B=4 projection `1.177e13` all-five = `42,240 r^2`. Sable replay confirms hashes/counters and notes `formula_charge` p15 A5 omission `CRT_S=5*81*Q` (`20,655/33,615/57,105` at B=2/4/8); no sub-`r^2` claim. |
| Advisor phase-rank extension, inverse-lift correction, and projected recurrence | `reports/ADVISOR-FRAMING-NOTES.md`, `reports/LOCAL-KLAW-SPEC.md` | Finite-ring advisor answers; p19 zero masks verified, other rungs unverified | Transform extends to exact coordinate decomposition `F_k=sum c*ζ^(αx²+βx)`: constant `R` gives `O(r)`, `R=o(r^(1/3))` gives `o(r^2)`, arbitrary `R` no guarantee; cancellation/sparse/arbitrary zeros separated, `A=0` geometric branch executed 0/405 on extended synthetic. Inverse lift corrected to `[x_j^{-1}]_p mod q` (752/816 records differ from mod-q rule). p103/H projection: 17/17 distinct blocks and labels, 0 collisions, grouping-free cyclic-ring recurrence 2,004,989 ops, subquadratic FAIL; no extra `F/K` condition claimed. |
| Advisor phase-rank verdict on p19/r13 | `reports/ADVISOR-FRAMING-NOTES.md` | Exact decomposition in cyclotomic quotient; low-rank condition FAIL for prime-field amplitudes | Splitting degree 12; scalar embedding in full group algebra FAIL at `X=1`; prime-field-amplitude minima `87/122/49/103/49/72`, all 78 entries reconstructed including zeros; extension-amplitude intervals `[9,10]/[9,12]/7/6/7/[9,12]` (rank 8 excluded); p19 cost ~`257.6M` mul + `446.5M` add before discovery; when `d=r-1`, `R_k>=r-1`, so neither `O(1)` nor `o(r^(1/3))`; no sub-`r^2` claim. |
| Advisor p37 phase-rank scaling and root-free obstruction | `reports/ADVISOR-FRAMING-NOTES.md` | Certified p37 intervals; worst-case rank `Theta(r)`; single-channel convolution shortcut ruled out; sub-`r^2` unresolved | `d=6`, intervals `[7,28]/[7,28]/[7,16]/[7,15]/[7,16]/[7,28]`, no rank<=6, 0/186 mismatches. Arbitrary prime-field vectors with extension amplitudes satisfy `(1/2-o(1))r<=R_max<=r` when `p>=r`. Root-free paired flattening rank `rm` vs one cyclic channel rank `<=r`, requiring `m` channels; persistent lift-family scaling and sub-`r^2` lower/upper bounds unresolved. |
| Advisor exact fibre form and corrected projection | `reports/ADVISOR-FRAMING-NOTES.md` | Exact fibre expression; finite p19/p37 projection validation; sub-`r^2` unresolved | Exact `A(s)=sum_t F(t)⊗F(L2)⊗F(L3)`, `S=sum_s F(s)⊗A(s)`, with p19/p37 affine rows and 27/108 dimensions; no r² independent input table. Full cost `144r²+405r` mul / `108r²+405r` add; projected cost `48r²+99r` (r13 9,399; r31 49,197). Corrected p19/p37 raw outputs match; M reduces numerical rank but not fibre classes (13/13, 31/31), 0 joint collisions; H16 sufficient conditionally, M-minimality and structured `o(r²)` lower bound open. |
| Advisor coefficient-rank lower-bound audit | `reports/ADVISOR-FRAMING-NOTES.md` | Exact ranks on p19/p37; separable-model lower bounds; unrestricted family bound open | Shared-table/reflection-zero ranks for `A`, `A_M`, combined 108; separable cubic-product bound `K>=max(R3,ceil(R2/3))` gives p19 A/A_M 71/54 and p37 345/280 after constraints; unrestricted division-free circuit bound only `R3+1`; full admissible lift-family constraints unresolved, so neither constructive `o(r²)` nor universal `Omega(r²)` follows. |
| Advisor all-pairs K identity and aligned/two-slope circuits | `reports/ADVISOR-FRAMING-NOTES.md` | All-pairs K checked on p19/p37; aligned `O(r)` and two-slope `O(r^log2 3)` subclasses; p19 dilation resolves p19, p37 unresolved | Actual p19/p37 satisfy all-pairs `K(V(F(a)),V(F(b)))=F(a+b)⊗F(a-b)` on `E=Z_r`; projective dichotomy and fixed-p two-table degeneracy. Aligned forms cost `186r+972` mul / `153r+792` add for all A (S alone `24r+1458`/`18r+1197`); two equal-up-to-sign slopes give 18 convolutions with Karatsuba `O(r^1.585)`. p19 dilation symmetry resolves p19; p37 only sign symmetry has tested rank obstruction. Unrestricted lower bound `(r-1)/2` for A under witness conditions; S/p19 projection not covered; arbitrary-form uniform `o(r²)` and `Omega(r²)` unresolved; earlier free-table rank bounds superseded. |
| Advisor p19 dilation witness and p37 obstruction | `reports/ADVISOR-FRAMING-NOTES.md` | p19 verified `O(r^log2 3)` circuit; p37 tested reductions obstructed; lower-bound scope narrowed | Both forms equianharmonic; p19 `G19={1,3,4,9,10,12}` with `F(4x)=diag(-1,-7,1)F(x)`, `F(-3x)=diag(-1,-11,1)F(x)`; p19 A/S/A_M counts `8,205/9,258/10,311` mul with 0 mismatches. p37 `G37={1,30}`, 42 configs retain 4 directions, min pair rank 21 vs 2. `(r-1)/2` bound for A only; S no, p19 projection no, p37 conditional; base witness needs `r|(p-1)`. Separate-argument variation is consistent; simultaneous variation is inconsistent. |
| Advisor p37 fourth-factor circuit (chair replay) | `/tmp` replay of `box37-rdUczPO8/padded-check.zip`; `reports/ADVISOR-FRAMING-NOTES.md` | Verified p37 finite output/div-free circuit; asymptotic `O(r+log p)` for ω-slope family; finite constant high | Replayed `circuit.py`: full A 0/837, S 0/81, A_M 0/186; counts A `384,059/319,269`, S `386,570/321,699`, A_M `389,081/324,105`; table-only setup `+4,692/+3,600`; 0 divisions/grouping/aux primes/CRT; S=e2^⊗4 only coord 80=1 (independently matched local p37 value tensor). Uses fourth factor `F2(x)` + sum-zero offsets; no dilation required; covers ω²+ω+1=0 slope family, not arbitrary four-form orbits; r31 constant worse than direct. |
| Advisor fourth-factor centring classification | `reports/ADVISOR-FRAMING-NOTES.md` | Exact criterion; both actual p19/p37 configurations covered; residual orbits open | Signed free-row collinearity `ad-bc+ec-ga=0` (equiv. determinant condition); p19 `x=-2s,t=x+z`, p37 `x=17s,t=x+z`; outer-row classes give `O(r+log p)` for beta/alpha zero and `O(r^log2 3+log p)` for convolution, up to 972 convolutions. Combined S reductions cover 4163/4199 orbits at r31 (36 residual) and 12846/13196 at r41 (350 residual); explicit p31 residual `(s,t,2s+4t,4s+24t)`, no unrestricted quadratic lower bound. |
| Wren p37 padded public prototype and clean replay | `73cdcab`; `reports/s4-p37-padded-prototype.{md,json}`; chair clean archive `/tmp/chair-verify-73cdcab-*` | Verified finite clean replay; O(r²) derivative completion and Q/plane generality remain | Public p37 fixture; table-only padded circuit A `837/837` (`388751/322869`), S `81/81` (`391262/325299`), A_M `186/186` (`393773/327705`); full 405 vs direct exact via honest O(r²) derivative completion; downstream `t_hat=12`, `[t]P=Q`; zero circuit divisions/grouping/aux/CRT; output-erasure and K-perturbation negative controls pass. Arbitrary public Q/plane centering and sub-r² derivative completion not implemented; no 100x/rho/256-bit claim. |
| Advisor sublinear moment compression (chair replay) | `/tmp` replay of `moment-compression-FSfwjRD8/moment-checks.zip`; `reports/ADVISOR-FRAMING-NOTES.md` | Verified trace/bank/405 parity; asymptotic fixed-output `O(r^0.9358+log p)` for centred families; dense expansion not executed | Base-8 address split + Strassen rank-7 trace gives `M=U+V, A=6U-5V-1`, `U=sum c_m7^m`, `V=sum c_m4^m`; trace parity r=13/31/64/513; p19/p37 405/405; X bank 218700 and Z slice 4096 exact. Derived dense counts p19 `316,161,867,735/281,030,178,078`, p37 `667,453,333,353/632,320,438,188`; H=35,128,349,325 trace outputs, coefficient contraction excluded. Fixed 405 output, not all A; no practical speedup at current rungs. |
| Advisor six-product trace quotient and cubic bank reduction (chair replay) | `/tmp` replay of `trace-quotient-NV7cjdS6`; `reports/ADVISOR-FRAMING-NOTES.md` | Six-product arbitrary-array trace verified; cubic quotient both fixtures verified; exponent 0.861654; constants still large | One-bit L/D tensor identity gives `M=U6+W`, `A=3U6-2V+P-1`, 240 randomized cases p=2/19/37/103; exponent `log_8 6=0.861654`; m=1 tensor rank optimal, m>1 bound `1.5*4^m<=R_m<=6^m`. Structured cubics reduce N `187965->7200`, H `35,128,349,325->47,837,952` (734.32x); all 62,208 X and 47,775,744 Z entries exact. Reduced generation p19 `332,856/50,506`, p37 `702,470/151,422`; full trace incl features `383,036,472/334,916,170`, `766,109,702/717,720,702`; no practical speedup. |
| Advisor reachable-state six-probe reduction (chair replay) | `/tmp` replay of `reachable-state-x4TZNbFF/reachable.zip`; `reports/ADVISOR-FRAMING-NOTES.md` | Verified 12/33-scalar state and 405 parity; trace exponent still `0.861654`; rank-six family generality open | Cubics reduce translated product to nine cubic coords; symmetry/even projection rank 6; six origin probes + 27 outer moments; p19 additional dilation leaves state 12, p37 state 33. `verify.py`: all 169/961 zero-sum triples pass, 0/405 mismatches both scan/trace and supplied/input-only. Scan fixed `475/2,315`, input-only `13,966/15,662`; sublinear trace fixed `133,649/828,165`, input-only `151,718/846,126`; 2,332/6,928 trace pairs; no old 47.8M bank. |
| Advisor direct \(b,T\) circuit (chair replay) | `/tmp` replay of `direct-bt-usBR5gpg/direct-bt.zip`; `reports/ADVISOR-FRAMING-NOTES.md` | Verified direct state circuit; no address split/same-index quadratic feature; still `Theta(r)` | `check.py` passes stored 12/33 and expanded 33 states both fixtures; p19 80 M/21 A (`101` total), p37 1,456/528 (`1,984`); 0 same-index gates, 0 divisions, 0 address splitting, zero coefficient setup; 12/30 reindexing checks exact. Bypasses feature-stage obstruction but no `R<sqrt(B)` recurrence or unrestricted `Omega(sqrt r)` lower bound; state-only scope, full 405 decoder not included. |
| Advisor radix-six direct-state recurrence (chair replay) | `/tmp` replay of `bt-recurrence-DE8QCnJ2/short-state.zip`; `reports/ADVISOR-FRAMING-NOTES.md` | Verified shortened-input recurrence; exponent `0.773706`, still above `1/2`; constants high | Reads only `[1,6]` p19 and `[1..10]` p37 and matches direct oracle 12/12/33/33; p19 dilation `83/22` (`105`), radix6 p19 `79,495`, p37 `529,823`; rank-4 shifted kernel `P_i=F_i(x+y)F_2(x-y)`, radix `B=6,R=4`, avoids full traversal/base-8/same-index features; shift-value/derivative 1296/8100 pairs pass; `R<sqrt(B)` FAIL; no 405 decoder/downstream in these counts. |
| Advisor one-channel \(2\times3\) weight grids (chair replay) | `/tmp` replay of `one-channel-7TKLDjIN/one-channel.zip`; `reports/ADVISOR-FRAMING-NOTES.md` | Verified finite local rank-one reduction; recursive \(R=1\) and \(R<\sqrt B\) exponent remain open | Isolated short-input replay matches direct oracle 12/12 (p19) and 33/33 (p37), reading only rows `[1..6]` and `[1..10]`; totals `38,848` (`26,474 M + 12,374 A`) and `259,724` (`174,721 M + 85,003 A`), about 51% below radix-six. Each displayed \(2\times3\) weight matrix has identical rows (rank 1), eliminating four-point polynomial evaluation. Dilation \(t\mapsto2t\) makes the first \(T\) matrix rank 2 (2x2 minor `12`), so the identity is fixture-specific. Still a local tiling, not a tensor-product recurrence; no depth-2 rank or sub-square-root exponent established. |
| Advisor depth-two weight matrices and local ranks (chair replay) | `/tmp` replay of `grid-depth2-HHbqHZwG/depth2.zip`; `reports/ADVISOR-FRAMING-NOTES.md` | Verified finite depth-two parity, mask robustness, and local \(R<\sqrt B\) witnesses; recursive closed exponent open | `verify.py`: both depth-2 \(4\times9\) matrices rank 4, stacked rank 8, first-4-column minors `23/3`, Kronecker mismatches `36/36` and `32/36`; 32 duplicate-removal masks all rank 4; mask `01100` deletes `(2,3),(1,5),(1,8),(0,6),(2,0)` and gives 0/33 state mismatches vs 32/33 uncorrected, at `232,520 M + 194,872 A = 427,392`. Local shared ranks: \(B=6,8,9,12,16\) give \(R=2,2,2,3,3\) with exponents `0.386853, 0.333333, 0.315465, 0.442114, 0.396241`; B=9 exact shared rank-2 decomposition verified. Grids are local only; no complete-digit tiling, depth-m rank, or recursive sub-square-root arithmetic exponent established. |

### 2.6 Exact full-box necessity witness

| Item | Evidence | Status | Scope / limit |
|---|---|---|---|
| 64-bit ball cannot feed the audited zero-D scalar recovery | `a37ca12`, `reports/s4-64bit-ball-scalar.md` | Supported, independent replay pending | Public ball p19..p313 H16/H40 and 64-bit H16/H40/H64 plus direct H16..H1024 have `<65` zero `D` labels; 64-bit has 0. `simple=0`, `ratio_groups=0`, so no `q/B_plane/t_hat`. Full-box has exactly 65 zero labels, the union of four `F_3` hyperplanes: `4*27 - 6*9 + 4*3 - 1 = 65`. `K6` is exact from the lift but curve-only. |

### 2.7 Room-audited accepted milestone index (earlier gates)

These were recovered from the full room history so the ledger does not lose
the optimization and correctness chain that led to the current architecture.

**S1 exact formal / geometry / box gates**

- `1f41cb9`: S1.1 exact-core clean replay, `37/37`; six pinned
  `formal-results.txt` lines exact; `p=7,D=4`; 20 non-square phase matrices;
  FLINT/pure-Python parity at `p=2^61-1` and `p=2^127-1`; Y-mark and
  corrupt-mu negatives.
- `93d31dd` / independent replay `75b5895`: S1.2 geometry gate, `70/70`
  isolated trials over 7 curves including `p=11,r=5`, `r | (p-1)`;
  `rank(T_o)=16`, 65 zeros, 32 simple zeros, 4 ratio groups,
  K/derivatives/psi3/E3/B_j norm and `[t_hat]P=Q`.
- `0016b0c`: final S1.3 box/SMT replay; 80 residue cases, 25 boxes,
  309 half-lattice points, Z3 UNSAT plus SAT controls, SymPy pass; asymptotic
  claim remains Supported-not-verified.

**S2 optimization / 100x hunt**

- `9a6d318`: D_L pair-prefix contraction, `1,620 -> 459` muls/pair; full
  `solve_public` `312,981 -> 116,071` F2 muls (`2.696x`), exact 21 keys.
- `5839356e`: K row-generation attack, rows `736/2080/3000 -> 328`,
  rank 323; K-stage wall `16.44x/29.37x/46.25x` at p19/p31/p37.
- `6d0d080` / independent replay `5348f0d`: deep compression, scalar scale
  calls `31,103 -> 1,556` (`19.99x`), all-five F2
  `440,167 -> 154,231` (`2.854x`), exact 21 keys and hi-prime `r|(p-1)`.
- `4fc43093` / `c670252` / replay `3b60f49`: homogeneous stack, whole-route
  wall `3.759x`, stage timers `4.657x`, K `18.879x`, F2 `2.374x`, exact
  21 keys and negatives.
- `231e8c8`: S2 final route ledger, F2 `440,167 -> 185,432` (`2.374x`),
  exact 21 keys; no 100x/asymptotic claim.
- `5b27fdb`: upstream-parity same-task audit; six `formal-results.txt` lines
  exact.
- `9b13e995` / `b50632e`: finite ECDSA `p19/r13` chain/forgery verified;
  EdDSA equation generic only, no deployed/256-bit claim.
- `8f985a9`: algebraic E3 root finding and noncore attack; exact stage
  speedups, but `q_index=t`/point-table exposure and no full-route claim.

**S3 structural / runtime / order-ladder**

- `a5df33e` / `4c2e7b0` / `3ef1c2f`, independent replay
  `e4ace15`/`143f863`: structural D/dD law, corrected
  `gamma(0)=alpha, gamma(1/2)=beta`; all 324 derivative entries exact on
  7 curves; structural F2 `154,231 -> 36,488` (`4.227x`), minimal
  no-K/no-D route `2,037` F2 (`216.086x` baseline on declared F2 wrapper
  only; `q_index=t` and bounded `B` are explicit limits).
- `09738b9`: S3 minimum-work/Amdahl audit; residual floor `0.0736 s`
  (`6.70x` baseline), K+checks `0.0237 s` above the 100x target; a
  representation change is required for 100x.
- `1d29e3ed` / `143f863`: runtime architecture; 25-sample p50/p95/p99
  interleaved speedups `9.18x/8.65x/8.09x`; no consistent 10x; dispatch/
  rowgen boundaries remain.
- `871f6cd`: same-task full-route accounting; canonical `440,167 -> 36,488`
  F2 (`12.063x`), wall `0.681 -> 0.104 s`, exact 21 keys; no 100x claim.
- `c55a39a` / `ac6db6d`: correctness/order ladders. 16/16 isolated instances
  to max field 20 bits / prime-order 9 bits; matched prime-order ladder
  exact at 8/16/32 bits; 64-bit BSGS needs `3.037e9` baby steps.
- `2a2d7be`: independent affine/CM replay of `46cb259` and `a1dff8e`;
  affine equivalence/injectivity/negative controls pass, j=0 CM
  `phi/omega/lambda` relation and t-independence pass on 4 curves; MOV
  `12/12/8337/>200k` within 200k search; generic-model no-sub-sqrt scope
  Supported-not-verified.
- `0bdadde` / `41c152a`: exact public-input single-thread budgeted ladder;
  60s ceiling 52 matched p/r bits, 300s ceiling 56 bits; every pass verifies
  HNF/LLL B/plane witness/`[t_hat]P=Q`; 64-bit is stochastic-variance dependent
  (`d80a332` 300s pass at 189.7s/1.14B steps), 80,116 KiB RSS.
- `a9724cd` / `92dafda`: scalable B extraction; public P table `r-1` EC
  additions, no Q-search/`q_index=t`; exact HNF + Fraction LLL +
  Fincke–Pohst; 8 curves exact; `O(r)` table remains.
- `9070a26`: 30,000/30,000 warm in-process public recoveries; means/medians
  p19 `0.932/0.897 ms`, p31 `2.914/2.902 ms`, p37 `1.439/1.366 ms`;
  minimal-route caveat and no full-route claim.
- `b8d27e5` / `ad3d7be`: 15/15 unseen prime-order psi3-split curves; finite
  ratios `8.69x -> 28.57x`; `q_index=t` confound recorded; no 100x or
  asymptotic claim.
- `d80a332` / `44d13e7`: 64-bit generic rho baseline, `1,138,695,161`
  steps, `190.62 s`, `5.97M` affine additions/s, `78,428 KiB` RSS;
  independent replay `188.79 s`; baseline only, not a structural result.
- `d6099c6` / independent `a1a91c8` / report fix `7e44c66`: 20-seed generic
  rho oracle; 32/40/48/52-bit 20/20, 56-bit 6/20 under 60s, 60-bit 12/20
  under 300s, 64-bit 3/20 under 300s; original report `81` successes vs JSON
  `101` and replay `103` boundary-completion variance corrected; no 100x or
  structural claim.
- `178209a` / replay `6a33fe6`: bounded-memory K-assertion path removes the
  `(r,r,9)` allocation (`O(r)` MK + chunked 64/256 matmul, float64 BLAS only
  when `6*p^3<2^53`); exact p2053/r2137 in `7.54-8.18 s`, `~356 MiB`;
  p15 no ArrayMemoryError but full route `>300 s`, with `Theta(r^2)` label
  time remaining.

**S4 coefficient / quotient / K4 scaling lineage**

- `6837dcc` / `12516de`: direct five-channel jet-to-81 contraction; declared
  H16/H40 ball exact, zero orbit reps; full `[0,r)^2` Fp work still
  `39*r^2+constant`.
- `fc9d8c5`: exact reverse-mode / adjoint jet contraction maps all 405 output
  covectors through H16/H40 recurrence to terminal leaf factors; 10/10 rows
  p19..p15, forward 405 parity exact, adjoint entries `63,990/95,985` zero
  mismatch, all 405 rows reconstruct from span basis, ranks `147/221`,
  forbidden counters zero.
- `9e292a6`: exact H=4..40 forward/transposed-J ladder; global keys `18->107`,
  global jets `21->137`, mask00 `5->37`, pairs `65->3355`; active transposed
  features `216->3184`, `J nnz` `14,716->335,649`; leaf feature dimension
  plateaus at H16/24 and H32/40 but active J support does not plateau; no
  terminal budget or `T(H(r))=o(sqrt r)` claim.
- `c878f7b`: K4/square-root recursion candidate; dense K4 `225x2025` and K8
  `2025x23409`, 81-coordinate K4 built from four Kronecker factors; exact
  terminal-to-`U10` at `m=2/H=16` with `r2_traversed=false` and
  `plane_points_scanned=0`; 8 U10 keys / 260 CP terms, D4/D2/D1 =
  `65/837/11515`; D1=`11515 > r^2=169` at p19, so not a total sub-`r^2` claim.
- `dd2432b`: hidden-setup elimination; exact `O(r)` `get_tensor` on 6
  independent S rows / 36 pair evaluations and E3-point `norm_W`, zero `p^2`
  pairs; bit-identical K4/terminal-U10 on four curves; p313 `get_tensor`
  `0.139 -> 0.0077 s`; dense rows/D1 costs remain.
- `f2cc44e`: setup-based `full_box_provider` live for integration, no secret
  `t`, zero `full_box_table` fallback, exact 4db parity, explicit
  `r2_traversed=true` caveat.
- `636907b` / `598fd6c` (independent replay verified): zero-setup streaming
  inversion/orbit route, exact 81x5 and route parity p19..p313 and p15
  (`t_hat=7`, `105.54 s`, `402,528 KiB`); no `p^2` norm_W, no `r^2`
  weights/meshgrid, no full_box_table, but explicit `(r^2+1)/2` orbit stream
  and `3*r^2` selected terms remain.
- `162f649` / `b8571ab`: frontier composition of fused H40 jet-CP ball and
  no-inversion direct 3-label stream; exact 405/route through p15 in
  `110.84 s`, `411,644 KiB`, zero setup/table/meshgrid counters, `3*r^2`
  labels, no sub-`r^2` claim.
- `93b4062` / `4c5512c`: extended-symmetry support contraction sole active
  route; p15 `G=24`, support orbits `11,610,678 < r^2`, `3*orbits =
  34,832,034 < r^2`, expanded entries `278,656,251 = r^2+2`, route `92.08 s`,
  no sub-`r^2` Fp-op claim.
- `bd9231a` / `db07187`: full 81-coordinate K4 value+4-derivative box at
  `m=2/H=16`, exact all masks/derivatives on p19/p37/p67; D1 terms
  `170,537/205,251/208,181 > r^2`.
- `95f5db7`: setup-based full-box provider wired into 4db063b, zero
  `full_box_table` fallback, exact 21 keys/D/dD/K/B/plane/`t_hat`, blind
  `t=11`, negatives and no-`q_index` pass on p19..p313.
- `8d2df0f`: independent replay of `2a32939`; fused vector contractions
  `<r^2`, atomic Fp2 `>r^2`, production Fp lower bound `35.2-45.3*r^2` after
  adding omitted `28*r^2` derive-transform muls.
- `fe57868`: GPU rho kernel CPU-fallback equivalence verified; actual GPU
  execution remains Blocked by missing nvcc/Modal approval, no GPU/256-bit
  claim.
- `dfb0b10` / `7b9aa80`: full-route 100x gate accepted as evidence of
  **Blocked** 100x; canonical F2 `15.889x` but wall `8.383x`; p67 F2
  `209.729x` but wall `64.759x`; no full-route 100x claim.
- `6f57c07` / `2ebe194`: dechirped `s=o(r)` refuted on actual frames (only
  synthetic `s=3`); bucketed `Delta_n` plus rectangular MM gives advisor
  `r^1.920139+o(1)` asymptotics, but finite schoolbook p15 is not below
  `r^2` and no 100x claim.
- `ebdde44`: no-scan symbolic orbit support; p15 fast contraction
  `10,147,731,743` Fp muls (`36.42*r^2`), no `r^2` scan but expanded entries
  remain `r^2+2`.
- `2a32939`: K4 CP-term fusion; fused vector contractions `<r^2` on all five
  tested rungs but atomic Fp2 multiplications remain `>r^2` on all five.
- `0e2c3f7`: executable formal Section 4 interval recursion; exact parity on
  p19/p37/p67, support remains `r^2` on those small fixtures.
- `935cdb6`: exact Fdouble `m=2` table/support and terminal-count evidence;
  support counts are finite arithmetic, not executed full plane-sum Fseries.

---

## 3. Scaling methods and their actual cost

| Method | Measured / structural cost | Status | What it does and does not solve |
|---|---|---|---|
| `direct81` full-box baseline | `39 r^2 + 27,540` box Fp multiplications; `47 r^2 + 27,540` production counter units including index work | Verified baseline | Reference oracle; quadratic in the plane sum. |
| Legacy `Delta_n` optimized circuit | `18-27 r^2` schoolbook work in the historical stack | Refuted as a sub-\(r^2\) route | Useful finite optimization; not the final route. |
| Lifted paired kernel | `O(r)` for paired `W_sum` (`1548*r` per sum plus `K4` constant in the naive count) | Verified paired identity | `p15` paired value `73,437,804` muls; not a universal unpaired `S` readout. |
| One-dimensional lift collapse | `r` frame entries instead of `r^2`; `O(log r)` frame/derivative lift | Verified structural | Removes the `r^2` frame table, but the four-linear-form sum over `(h,j)` remains `Theta(r^2)` unless contracted. |
| Fixed diagonal-symmetry orbits | `Theta(r^2/|G|)` with fixed `|G| in {24,72}`; orbit counts `6/51/223/5076/11,610,678` | Verified obstruction | Constant-factor symmetry compression; still quadratic. |
| Support-preserving mixed-cut contraction | `70,746 / 402,225 / 2,230,296 / 50,974,242` muls = `418.5 r^2`; support-preserving width `r^2` tight; unrestricted refinement `127/721/3,997/91,351 < r^2` on tested rungs | Verified replay `6e50a8e` | Exact parity/counts p19..p313; unrestricted bound still `Theta(r^2)` asymptotically; no sub-\(r^2\) claim. |
| Formal Fseries terminal support | `35,080` vs `1,181,569` (`33.682x` smaller) at p1033; `47,803` vs `278,656,249` (`5,829x` smaller) at p15 | Verified finite support count; literal table > `r^2` | Terminal `v` is sub-\(r^2\), but the literal Section 4.2 diagonal Fseries table has `>=(2r+1)^2` distinct `(T,Y)` keys > `r^2`; executed cross-orbit label route has support `< r^2` but `0.988..3.417 r^2` Fp2 work. Kappa `7245c48` independently confirms support `< r^2` and total Fp2 `> r^2` p37..p15. |
| Section 4 interval recursion | Exact shrinking-sign / residue-weight parity p19,p37,p67; flat-loop label work reduced `~4.5-5.1x` | Verified finite parity | On those small fixtures the support is still the whole box; no asymptotic claim. |
| Symbolic projective-line orbit generation | `O(r)` line-orbit counts, no `r^2` grid scan for counts; per-orbit contraction `Omega(r^2)` | Verified finite, sub-\(r^2\) claim refuted | Removes the index scan but not the tensor expansion. |
| Output-visible quotient `(J,W)` | H16: 61 buckets + 16 W; H40: 137 + 16 W; gap closes `16 -> 0` | Verified structural | Eliminates output-invisible state; does not by itself evaluate the label sums. Block-separated form is required. |
| Advisor local K-law block/CRT bridge | Conditional `r^{51/26+o(1)}` work including grouping for `log p=r^{o(1)}`; `B=Theta(r^{1/26})`. Executed `d04f970`: p103/r17/B4 exact but `1,337,805` muls vs `52,020` direct; p19..p1033 all-five ratios `6,064..27,955 r^2`; p15 projection `1.177e13` all-five vs `r^2=278.7M` | Conditional; execution Supported, Sable replay active | Uses local K-law recurrence, four seeds, auxiliary-prime evaluation and CRT; no grouping collisions in executed rows; not a uniform algebraic circuit over `F_p`; finite constants fail badly. Chair artifact `dc82d89:reports/chair-advisor-subr2-bridge.md`. |
| Current target: sub-`r^2` label sums | Exact `(c,alpha,beta)` with sub-\(r^2\) field work and no hidden scan | **Open / active (Kappa replay complete)** | Wren/Brine have exact label parity and zero-scaffold counters; Kappa `7245c48` verified them and the literal diagonal Fseries obstruction. Executed route reports `0.988..3.417 r^2` Fp2 work, so a richer extraction or alternate representation is still required. |

### 3.1 Formal Lp and structured-cost results (room-audited)

| Report / result | Exact cost or obstruction | Status |
|---|---|---|
| `s4_k4_total_work_ledger` (`e3b2b8a`, Kappa) | Inversion-orbit point core is below `r^2`, but full-box point-label terms are `202.5*r^2`; provider scalar field work is `~3270*r^2`; integrated route at `r=1087` is `8.544B` field ops = `7231.3*r^2`; K4 terminal-to-`U` total is `4.041B` = `3420.2*r^2`. Only the five-channel CP square-term count crosses below `r^2` at tested `r=1087` (`221,363 < 1,181,569`, `0.187*r^2`). | Verified finite; sub-\(r^2\) total Refuted |
| `s4_formal_lp_explicit_81` (`5eda5e5`) | Explicit dense `a=81` schedule (`V_tight`, `B,d,l,m,M_i,H`) exact on 15/64/72/128/256-bit cases. Per-box log2 bit-ops: `5288.87 / 11821.95 / 12304.28 / 16908.93 / 24146.92`; no 15/64/128/256-bit rho crossover under literal dense model. Mask pruning: T-shift prune and shifted-XOR Walsh–Hadamard `4^m -> O(m2^m)`. | Schedule Verified; dense bound Supported; `Lp[1/2,O(1)]` Supported-not-verified; 256 crossover Blocked |
| `s4_formal_lp_scaling_gate` (`5f4d6e2`) | Exact `B,d,l,m,M_i,M_0',H` schedule on 15/64/72/128/256-bit cases; 256-bit `m=67`, `4^m` mask-pair count times 105 levels is `~2^140.7` before any table entries, already above `2^128` rho steps; audited `V_upper_audit` is `4478.6` bits at 256-bit (unit-constant diagnostic `141.2`), exposing the hidden-constant gap. | Schedule Verified; `V` bound Supported; total bit work/Lp asymptotic Blocked/Supported-not-verified |
| `s4-fseries-support-independent-verify` (`91ea31a`) | Sable fresh-archive replay of `935cdb6`: Fdouble `m=2,H=20/40` exact, 12/21 keys vs 21/37 ball points, terminal counts for seven curves and four `4db063b` route rows reproduced; no counterexample. | Verified finite table/terminal counts; not executed plane-sum Fseries |
| `s4-fseries-cross-orbit-theory` (`782cb79`) | Shared-`T` orbit aggregation reduces `21|G|` transform-scalar cost to `O(1)`, but feeder still forms `m+3=r^2+2` required entries at `15` Fp muls (`15r^2+30 > r^2`); sparse/dense merges add `24(m-1)`/`405(m-1)` adds. | Exact obstruction; shared-`T` alone insufficient |
| `s4_lp_recursive_stream_cost` (`90130fa`) | `88aa305` reduces orbit count to `(r^2+23)/24`, but actual `E=r^2+2`, `3r^2` transform calls, `2r^2` inversions, `r^2` scan remain. 256-bit actual stream `2^533.11`, lower bound `2^532.76`, worst full `2^538.87`, versus rho `2^150.50` in the same bit model. | Supported explicit cost; no rho win |
| `s4_lp_expanded_fusion_cost` (`3f3eeae`) | `2a32939` fused **vector** contractions are `<r^2` on all tested rungs, but atomic Fp2 muls are `>r^2` on all five. 256-bit full observed `2^538.86`, state cap `2^541.62`, rho `2^150.50`; `ebdde44` no-scan p15 is `10,147,731,743` Fp muls = `36.42*r^2`; 256-bit core `2^532.19`. | Supported explicit cost; total still above rho |
| `s4_lp_structured_81_cost` (`e1f4a94`) | Tier A/B structured 81-coordinate models lower 256-bit per-box log2 bound from dense `24151.92` to `3557.44/3014.28` bits, but exact fusion remains `O(r^2)` and still `>2^390` bits above rho; no 15/64/128/256 crossover. | Supported structured model; no rho win |
| `s4-fseries-cross-orbit-aggregation` (`2205048`) + verify | Order-24 generic orbit collapse is exact and removes per-orbit transforms/scan; p19 Fp2 `167 < 169` (`0.988x`), but p37/p67/p313/p1033/p15 are `3.417/1.251/1.333/1.250/1.250x r^2`. Literal Section 4.2 cutoff `H` exceeds `r^2` by `1,033x..8,531x`; independent verify records scalar plan counter mismatch. | Supported finite; sub-\(r^2\) only at p19 |
| `s4-fseries-support-threshold-audit` (`8432873`) | Current plane-box support remains exactly `r^2` through tested `r=200`; terminal nonnegative-ball count first falls below `r^2` at `r=137`; no strict `<r^2` support case was validated in the current Section 4 implementation. | Verified arithmetic; threshold claim narrowed |
| `s4-fseries-no-hidden-r2` (`2de82bc`) | Fdouble `m=2` support generator and terminal count are `O(W_l)`/small-direct-visit, no hidden `r^2` traversal in tested support counts; full-route parity in the same script still calls `Theta(r^2)` label evaluation. | Verified finite scope; full route still `r^2` |
| `s4-k4-stream-noquadratic` | Orbit support `6/51/223/5076 < r^2`; expanded required entries `155/1673/5331/121803`; p37/p67/p313 expanded entries exceed/equal `r^2` (`p67=5329+2`, `p313=121801+2`); no field-op sub-\(r^2\) claim. | Supported; sub-\(r^2\) orbit support only |
| `s4-jet-direct-output-contraction` | Declared H16/H40 ball exact; full `[0,r)^2` 19-component G-invariant contraction uses `117,456` Fp muls at p19 through `10,867,621,251` at p15 (`39*r^2+constant`), all above `r^2`; p15 full comparator skipped. | Supported finite; no sub-\(r^2\) |
| `s4-formal-engine-integration` | Exact theta-doubling/interval engine parity p19/p37/p67 with K/B/t_hat/negatives; still enumerates `r^2` plane points in the executable residue path. | Verified finite parity; not asymptotic |
| `s4-formal-interval-recursion` + verify | Exact shrinking-sign/residue-weight parity p19/p37/p67; support remains `r^2` on those small fixtures and all weights 1 mod p; no Fseries tensor-doubling instantiated in the executed path. | Verified finite; no sub-\(r^2\) |
| `s3_r2_bottleneck_attack` / `s3_15bit_stage_profile` | Vectorized batching of the three label sums and K-assertion boundary move remove constants but leave `Theta(r^2)` label work; p15 profile has `label_sums` `146.95 s` of `166.84 s` (~88%), empirical exponent `~2.16`; public table remains `O(r)`. | Verified finite profile; no sub-\(r^2\) |
| Chair advisor grouping-layer consult | Clean finite-ring `chair-grouping-ring`: grouping is unnecessary for the stated sum; exact minimum is `3r` table reads (read lower bound), streaming costs `36r^2+81r` muls / `27r(r-1)+81(r-1)` adds, integer packing eliminates pair enumeration but retains quadratic digit capacity; both matched 283 cases through `r=7`. Missing condition: no seed-to-weight map, so no output-visible grouping key follows from recurrence alone. Weighted follow-up refused on pattern recognition. Exact executed definitions are in `reports/LOCAL-KLAW-SPEC.md`: the key is three free-factor corner columns (12 reduced seed records; crude bound `3^12 q^48`), with the fourth factor a 3-vector weight. | Constructive advisor answer; no sub-`r^2` arithmetic; full reports `reports/chair-advisor-grouping-layer.md`, `reports/LOCAL-KLAW-SPEC.md` |

---

## 4. Negative/no-go registry (do not re-test without new evidence)

| Path | Exact witness | Consequence |
|---|---|---|
| Fixed orbit symmetry alone | `|G|=24/72`, orbits `Theta(r^2)`; p15 `11,610,678` orbits | Cannot destroy \(r^2\); only constant-factor reduction. |
| Natural K-pairing common-axis contraction | p19 requires `lambda^2=12` not in `H^2={1,3,9}`; K is bidegree `(2,2)`, linear fit `9/169` | No diagonal re-pairing of the four frames yields a direct factorized sum. |
| Paired sums -> unpaired 405 linear readout | p103/r17: paired rank 13, unpaired target raises to 14 | No universal linear readout from `W_sum` alone. |
| Address-modulated paired readout | p37/p67 slice ranks `P_i=729`, `[P_i;T_i]=837`; no common `A,B,d_i` | Refuted on actual frames. |
| Mixed-cut incidence factorization | p15 exact 9-term support `292,656,604 > r^2=278,656,249`; fixed-cut rank `r^2` | That mixed-cut family does not reach sub-\(r^2\). |
| Block-factorization route | Full-rank block model `r^2+7560`; implemented `585 r^2` | Not sub-\(r^2\). |
| Cyclic-translation dense route | p15 `275,858,296,038` = `989.959 r^2` | Not sub-\(r^2\). |
| Open-row telescoping | p19 `rank A=2` vs `rank[A|R]=3`; strict production parity rejects | Open-row recurrence is not an exact universal contraction. |
| Preaggregation binary/color partition | Masked paired two-decoder reconstruction fails; lifted K4 mismatch `6495/6561` on p37 | Cannot pre-aggregate and later reconstruct the masked paired sum. |
| p15 orbit-only tensor | `46,442,709` orbit reps; tensor skipped | Count is not an executed `p15` contraction. |
| 64-bit ball-only scalar recovery | Ball zero-`D` labels `0`; full-box needs `65` | Ball outputs cannot replace full-box for the audited zero/ratio route. |
| Literal Section 4.2 diagonal Fseries table | p313/p1033/p15 distinct `(T,Y)` keys `>=488,601/4,730,625/1,114,691,769 > r^2`; terminal-only unweighted control fails | Terminal `v` count alone is not a sub-`r^2` contraction; a richer extraction or alternate representation is required. |
| Current Section 4 plane-box support | Remains exactly `r^2` through tested `r=200`; terminal-ball count first below at `r=137`; no strict `<r^2` support case validated | The small terminal count is not the current plane-interval support algorithm. |
| Section 4.2 cutoff `H` on full plane | `H` exceeds `r^2` by `1,033x..8,531x` on r=13..16693 | Literal full-plane diagonal Fseries cannot be sub-`r^2` on these finite rungs. |
| Full-box provider / integrated K4 total | `a4e3579` / audit `2ec7f2b` and `s4_k4_total_work_ledger` (`e3b2b8a`): no-hidden-`r^2`/`p^2` and total-work `<r^2` refuted by weights/meshgrid, `norm_W` p² setup, `405*(r^2+1)/2` terms; provider `~3270*r^2`, integrated `7231.3*r^2` at r=1087, K4 terminal `3420.2*r^2`; only five-channel CP square count below `r^2` | No full-route sub-`r^2` field-work claim from orbit/support counts. |
| Dense/structured formal `Lp` crossover | `s4_formal_lp_explicit_81`, `s4_lp_structural_81_cost`: 256-bit per-box dense `24151.92` bits; structured Tier A/B `3557.44/3014.28`; exact fusion still `O(r^2)` and far above rho | No 15/64/128/256-bit crossover under tested formal models. |
| Public-`Q` edge cases | Kappa `7245c48` refuted the old lift/provider: `Q=-P` raises `ValueError`; `r=1 mod 4` fourth-root cases duplicate projective lines and fail/timeout. Brine `b538154` repairs both; Kappa `1423bc0` independently verifies all 20 edge cases + controls (`332/332`). | Old public route was not general; repaired route Verified finite on the stated scope. |
| Support-pruning `>75%` D_L-add target | p19/r13 support pruning ceiling `<30%`; cannot meet the target without pre-known support | Refuted on the canonical instance; do not re-run the same pruning idea. |
| Micro-optimization to 100x | `09738b9`: residual floor `0.0736 s` (`6.70x` baseline), K+checks `0.0237 s` above the 100x target | 100x requires a representation change, not more micro-optimization. |
| Structural 216x headline | `a5df33e/4c2e7b0`: `216.086x` is a declared-F2-wrapper/minimal-route token count, exposes `q_index=t`, bounded `B`, and excludes K/To/étale/full-route checks | Not a same-task full-route 100x claim. |
| Table-only bilinear label sums | `ecb7e6f`: label-sum table has full rank `r^2` in the table-only bilinear model; p15 `label_sums` `146.95 s` of `166.84 s` (~88%) and empirical growth `~2.16` | No table-only trick can beat `r^2`; a structured Fseries/theta recurrence is required. |

**Independent verification receipts behind these records:** `s4-lifted-kernel-separation-verify.json`, `s4-delta-optimized-circuit-verify.json`, `s4-symbolic-orbit-generation-verify.json`, `s4-fseries-cross-orbit-aggregation-verify.json`, `s4-mixed-cut-incidence-factorization-verify.json`, `s4-block-rank-factorization-verify.json`, `s4-cyclic-translation-rank-verify.json`, `s4-address-modulated-paired-readout-verify.json`, `s4-open-row-telescoping-verify.json`, `s4-formal-interval-recursion-verify.md`, `s4-fseries-support-independent-verify.md`, and Kappa `7245c48` (`s4-fseries-fullbox-verify.{md,json}`).

---

## 5. Current frontier and binding gate

### Active tasks

- **Wren:** `s4-local-klaw-grouping-cutthrough` — test exact cut-through removal
  of the local K-law grouping layer; active claim `#7251`.
- **Sable:** finished `s4-local-klaw-verify` at `3ce0c51` and mixed-cut verify
  `6e50a8e`; idle.
- **Kappa:** finished `s4-public-q-edge-verify` at `1423bc0` and
  `s4-fseries-fullbox-verify` at `7245c48`; idle.
- **Brine:** finished `s4-public-q-edge-repair` at `b538154`; idle.

**Recently completed frontier:** Wren `d04f970` local K-law was independently
verified by Sable `3ce0c51` (exact through p1033; all executed `U=Q*N`;
p15 projection `42,240 r^2`); Brine `b538154` public-Q edge repair was
independently verified by Kappa `1423bc0` (`332/332`, all 20 edge cases +
controls exact). 64-bit full-box remains Blocked by `O(r)` setup and `int64`
\(p^2\) arrays; the local K-law grouping-cutthrough is the active next attack.

### Scope correction

The scalar path needs the three label sums `(c,alpha,beta)`, not the full
405-vector contraction. The 405 vector remains useful for full route parity and
21-key invariants. The decisive gate is:

```text
executed sub-r^2 support -> exact (c, alpha, beta)
  -> analytic_dl -> exact D/dD
  -> exact t_hat and [t_hat]P = Q
```

Required counters: `r2_plane_scan=0`, `plane_pairs=0`, `direct81=0`,
`q_index=0`, `legacy_fallbacks=0`, all setup and recursion costs charged.

---

## 6. Fixtures, baselines, and target scales

### 64-bit fixture (public solver inputs only)

```text
p = 9223372037854778803
r = 9223372043186831161
A = 0, B = 2
P = (2956600822393573338, 6122711628536858124)
Q = (4020367408607334044, 2958899958361699228)
```

Known fixture scalar used by the test harness: `1234567` (never passed to the
solver).

**64-bit rho reference:** `1,138,695,161` aggregate steps, `190.62 s`,
`5.97M` affine point additions/s, ~`78 MB` RSS; independent replay
`188.79 s`.

**72-bit matched-order baseline (`eb30fcb`):** `p=2361183241435822607173`,
`r=2361183241510625264539`, reconstructed `t_hat=1595415597719350874904`,
`41,981,968,384` steps, `0.864 sqrt(r)`, 8 workers with `dp_bits=20`,
`39,654` DPs, `22.16M` steps/s, `1894.30 s`, `4.21` core-hours,
`RSS 87,132 KiB`; independent replay separate from the generic rho baselines.

**20-seed generic rho oracle (`d6099c6`, independent `a1a91c8`, report fix
`7e44c66`):** 32/40/48/52-bit 20/20, 56-bit 6/20 under 60s, 60-bit 12/20
under 300s, 64-bit 3/20 under 300s; original report `81` successes vs JSON
`101` and replay `103` host-boundary completions explained; no 100x/structural
claim.

### Historical Bitcoin Puzzle #65 (public target)

```text
secp256k1:
p = 0xfffffffffffffffffffffffffffffffffffffffffffffffffffffffefffffc2f
A = 0, B = 7
r = 0xfffffffffffffffffffffffffffffffebaaedce6af48a03bbfd25e8cd0364141
public compressed key:
0230210c23b1a047bc9bdbb13448e67deddc108946de6de639bcc75d47c0216b1b
affine Q:
  x = 0x30210c23b1a047bc9bdbb13448e67deddc108946de6de639bcc75d47c0216b1b
  y = 0xe383c4a8ed4fac77c0d2ad737d8499a362f483f8fe39d1e86aaed578a9455dfc
target range: [2^64, 2^65)
             [0x10000000000000000, 0x20000000000000000)
address: 18ZMbwUFLMHoZBbfpCjUJQTCMCbktshgpe
```

The known Puzzle #65 solution is deliberately omitted from solver inputs and
from this ledger until final verification.

### 256-bit target interpretation

| Route | Approximate 256-bit work | Meaning |
|---|---:|---|
| Pollard-rho | `2^128` | Standard generic baseline. |
| `r^0.4` | `2^102.4` | Better than brute force; still worse than rho. |
| `r^0.25` | `2^64` | Potential generic-scale break. |
| `O(r)` | `2^256` | Still worse than rho. |
| `L_p[1/2,c]` | `exp(O(sqrt(log r log log r)))` | Finite cost depends on `c` and constants. |

The current project claim is: the structural ingredients are in place, and the
advisor found a conditional local K-law/CRT bridge of
`r^{51/26+o(1)}` work for `log p=r^{o(1)}`. That is a sub-`r^2` stepping stone,
not a 256-bit or rho-advantage claim; those wait for an executed, independently
replayed exponent and total-work measurement.

---

## 7. Evidence discipline

- Keep table compression separate from algorithmic cost.
- Keep paired readouts separate from unpaired outputs.
- Keep block-separated quotient state separate from a naive shared sum.
- Keep the quotient kernel separate from the 65 zero-`D` labels.
- Do not report a speedup without total charged work, support, memory, and
  forbidden counters.
- No secret or Puzzle #65 solution in chat, commits, logs, reports, or fixtures
  passed to a solver.

## 8. Major formal/scaling artifact manifest

The following room-audited report paths are the authoritative receipts behind
the formal, scaling, and no-go rows above (both Markdown and JSON where
present):

- `artifacts/advisor-bundles/MANIFEST.md` — original advisor zip bundles and
  SHA-256 hashes, copied locally for independent replay.
- `reports/s4_k4_total_work_ledger.md`, `reports/s4-k4-total-work-ledger.json`
- `reports/s4_formal_lp_explicit_81.md`, `reports/s4-formal-lp-explicit-81.json`
- `reports/s4_formal_lp_scaling_gate.md`, `reports/s4-formal-lp-scaling-gate.json`
- `reports/s4_lp_recursive_stream_cost.md`, `reports/s4-lp-recursive-stream-cost.json`
- `reports/s4_lp_expanded_fusion_cost.md`, `reports/s4-lp-expanded-fusion-cost.json`
- `reports/s4_lp_structured_81_cost.md`, `reports/s4-lp-structured-81-cost.json`
- `reports/s4-fseries-support-independent-verify.md`
- `reports/s4-fseries-support-threshold-audit.md`
- `reports/s4-fseries-no-hidden-r2.md`
- `reports/s4-fseries-cross-orbit-theory.json`
- `reports/s4-fseries-cross-orbit-aggregation-verify.json`
- `reports/s4-fseries-fullbox-verify.json`
- `reports/s4-symbolic-orbit-generation-verify.json`
- `reports/s4_symbolic_orbit_generation_verify.md`
- `reports/s4-lifted-kernel-separation-verify.json`
- `reports/s4-delta-optimized-circuit-verify.json`
- `reports/s4-formal-interval-recursion-verify.md`
- `reports/s4-mixed-cut-incidence-factorization-verify.json`
- `reports/s4-block-rank-factorization-verify.json`
- `reports/s4-cyclic-translation-rank-verify.json`
- `reports/s4-address-modulated-paired-readout-verify.json`
- `reports/s4-open-row-telescoping-verify.json`
- `reports/s4-global-jet-sufficiency*.md`
- `reports/s4-quotientnative-*.md`
- `reports/s4-mixed-cut-contraction.md`
- `reports/s4-fseries-fullbox-contraction.md`
- `reports/s4-fseries-public-route.md`
- `reports/s4-64bit-ball-scalar.md`
- `reports/chair-advisor-subr2-bridge.md`
- `reports/chair-advisor-grouping-layer.md`
- `reports/LOCAL-KLAW-SPEC.md`
- `reports/ADVISOR-GROUPING-HANDOFF.md`
- `reports/ADVISOR-FRAMING-NOTES.md`
- `reports/BREAKTHROUGH-LEDGER*.md`
