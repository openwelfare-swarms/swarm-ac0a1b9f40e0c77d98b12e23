# OWF Curve Research — Breakthrough and Scaling Ledger

**Owner:** `majorplayer-chair`
**Updated:** 2026-12-29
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

## 1A. Current frontier: seed aggregation and ordered readout (2026-12-29)

Full report: `reports/2026-12-29-ordered-degree-readout.md`.

| Item | Evidence | Status | Scope / limit |
|---|---|---|---|
| Advisor seed-multiplicity recurrence | Sanitized advisor result; `p_delta`, `S_j`, `C_{j+1}` | Supported, not verified | Eliminates explicit \(9^m\) seed pairs and makes the coefficient state independent of \(D\); p67 diagnostic widths 37/703/1,369; actual scale depends on the supplied map. |
| Cedar seed-lazy top-level replacement | Cedar `f061869`; chair clean replay | Verified finite | p67 \(D=8\) top layer `921,175,740 -> 737,262` (`1,249.5x`), full \(H=48\) recursion `954,970,276 -> 34,531,798` (`27.65x`); at \(m=67\), \(9^{67}=2^{212.385}\) and the zero-mask \(5^{67}=2^{155.569}\), so explicit seed pairs still fail. |
| Cedar actual-map seed aggregation closure | Cedar `f837732`, report correction `968f39a`; chair replay | Verified finite parity; schedule projection Supported | Actual \(L_{\rm raw}\) maps have only \(d+1\) active columns. 27 map cases at \(m=3,15\), \(D=1,2,4,8\): 0 value/var1/var2 mismatches. Max actual p67 width 6/21/rank 6; p313/p15 14/105/rank 8. Fixed-\(\mathbb F_{67}\) bounds: \(m=15\) \(2^{34.716}\), \(m=67\) \(2^{63.149}\), both below \(2^{128}\); generic explicit readout remains \(b_D^2\approx2^{406}\). |
| Advisor ordered-degree residue propagation | Cedar `154b786`; chair clean replay | Verified finite | Exact \(\mathcal K_{D/2}(\mathcal B_D(G))=\mathcal B_{D/2}(\pi_*G)\) on p67 `D=2,4,8` and `D=8->1`: 0 value/var1/var2 mismatches; support remains 81. Terminal contractions cost \(33s\) mul and \(27s+O(1)\) add; no ordered \(K_D\) materialization. |
| Advisor one-column square-zero extraction | Cedar `154b786`; chair clean replay | Verified finite | 810 ring entries across constant plus four variations recovered with 0 mismatches. One 81-component column replaces all \(81^2=6,561\) entries per coefficient. General cost `737 + 729P + 1449(N-1)` mul and `321 + 729P + 1044(N-1) + 405(k-1)` add; storage \(405N+1{,}247\). |
| Cedar 64-bit ordered contraction | Cedar `154b786`; chair clean replay | Verified finite witness; scalar not recovered | Context `m=37,D=2^51,s=6,561` reduces in 51 steps to rank-one `B_1[2,2]=3,017,246,548,654,582,142` using `216,513` mul + `177,120` add = `393,633` field ops. Removes explicit `b_D^2=2^202` tensor and rho fallback, but the terminal even-only square has no odd-coordinate information. |
| \(K_1\)-to-81 interface obstruction | p67 minor columns `(5,1,2,16,3,4,12,13,0)`; Cedar and chair replay | Verified finite obstruction | \(\det=23\bmod67\), so \(\operatorname{rank}K_1=9\); five \(R\)-variation copies have rank 45. The normalized last-column variation has \(\det\operatorname{diag}(1,\ldots,1,2)=2\), rank 81. Mixed-child witness minor is 30. Does not force a dense \(81^2\) tensor. |
| Remaining exact interface | Latest advisor report | Open | Three sanitized contexts define \(F:\mathbb Z_r\to\mathbb F_p^3\), degree maps on its Veronese space, and \(F:\mathbb Z^s\to R^{81}\), but not the exact map from the former to the latter. \(M,N,Q,L\) records and per-index normalizations are also required before full 405-coordinate certification. |

The immediate technical frontier is therefore not another obstruction to the
state recurrence. It is the exact multi-factor map from the three-coordinate
tables to the 81-component square-zero frame, followed by the charged
one-column generic-field readout.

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
| Advisor centered-digit four-state transition (chair replay) | `artifacts/advisor-bundles/centered-digits-KfNoCYZL/`; `reports/ADVISOR-FRAMING-NOTES.md` | Verified fixed-31 all-depth identity; width 4/fan-in 2; initialization blocks uniform sub-square-root claim | `verify.py` passes depths `0..1024` and all 33 corrected entries, reading rows `1..10`; base 26 (`A=(0,1)`, `C=(3,5,...,27)`) gives a 4-state recurrence \(z_{d+1}=(y,t,Bt+u,Bx-y)\) of order 4, with width 4 and fan-in 2 below \(\sqrt{26}=5.099\); base 6 also has order 4 but width \(4>\sqrt6\). `screen.py` finds no base 6/8/9/12/16 recurrence below sqrt(B), and four base-26 candidates. Total at fixed r is `10,244+133d` (B6) / `10,343+133d` (B26); the initializer's four class sums partition all 31 residues and already determine the answer, so this is a fixed-31 aggregation identity, not an established uniform sub-square-root algorithm. |
| Wren `s4-direct-state-gates` (chair replay) | Wren `8f27e94`; `reports/s4-direct-state-gates.{md,json}` | Verified p19/p37 direct state and p67/p313/p15 405/blind recovery; 12/33 extension Refuted on the larger rungs | Chair replay reproduces p19/p37 direct 12/33 state (`101/1984` ops), p67/p313 exact 405 hashes and blind `t_hat=3/17` with `[t_hat]P=Q`; p15 committed 184.2s lift receipt matches accepted hash `9d621802...` and blind `t_hat=7` (chair did not rerun the 184s lift). The unchanged 12/33 direct-bt extension is Refuted by the non-equianharmonic L cross-ratio (six cross-ratio values have no root of \(\lambda^2-\lambda+1\); `Q(lambda)=42/65/5899`), with p67 candidate value 81/81 but 65/81 derivative channels. No sub-\(r^2\)/rho claim. |
| Cedar-span `s4-b6-carry-closure` (chair replay) | Cedar `13bdb6c` (`refs/heads/work/45`); `scripts/s4_b6_carry_closure.py`; `reports/s4-b6-carry-closure.{md,json}` | Verified finite obstruction; supplied B=6 grid has \(\rho(M)>\sqrt6\) | Chair replay reproduces 186 quotient / 5,766 full states, strongly connected; 6 zero-carry quotient states rank 2 and all 180 nonzero-carry states rank 3; six-step numerator minimum row sum `19,822,308 > 10,077,696`, hence \(\rho(M)\approx2.970455>\sqrt6\). Both negative controls pass; direct oracle 33/33; depth coverage 6/20/31 and joint ranks 2/7/12. No two-channel depth-2/3 parity claimed. |
| Advisor exact direct labels and fixed-box affine maps | `label-ranks-kzylAH0i/label-tests.zip`; `label-fibres-R45QsMGp/label-fibres.zip`; archived in `6a0b596` | Verified direct labels and exact fixed-K/fixed-form identities; no credited first-evaluation shortcut | Direct 405 labels are `(25,57u,0)`, `(166,6u,0)`, `(7487,11486u,0)` for `p=67/313/16477,r=73/349/16693`; the six-probe candidate labels differ in four of nine coordinates and match `341/330/333` of 405 entries. Fixed K and public forms determine the nonconstant complete-box labels up to reindexing; exact affine formulas include the degenerate branches, but setup is `42,742/406,252/2,229,266,716` versus direct `42,638/406,005/2,229,249,997`. The 12 totals are insufficient as a reusable arbitrarily weighted additive state: exact defects are `1/2/2`, even for nonlinear decoding; minimum extra-coordinate Hankel ranks are `1` and `(49,49)/(213,213)`. |
| Advisor table-free normalized K-law seed and branch obstruction | `k-only-lerICDVd/k-only.zip`; archived in `6a0b596` | Verified \(\Theta(\log p+\log r)\) seed; reference-label contraction and uniform lower bound remain open | The K-law recurrence builds the normalized seed in `1,240/1,614/2,843` charged field operations at the three rungs, with no reference-table reads; rebuilding the two K slices adds `2` multiplications and `5` additions. K/cubic/normalization alone cannot select the constant versus nonconstant branch because both satisfy the same public identities; one nonzero coordinate `F_0(1)^(p-1)` selects the branch. The normalized seed does not yet collapse the two reference-label aggregates. |
| Advisor bounded-degree translation-merge obstruction | `additive-obstruction-nH5KJ52t/additive-obstruction.zip` | Verified \(\Omega(\sqrt r)\) for degree-2/4 reusable merge rules and shift-invariant sampling; direct complete-sum circuit remains open | K-law mixed ranks (`16/32/64`) plus public-form symmetries force translation dimension `(72,36)`, `(1044,522)`, `(8,713,224,4,356,612)` for `c/g` at the three rungs. A degree-`d` reusable merge needs \(\Omega(r^{2/d})\) operations (`118/99` for `d=4` at `r=16693`). Shift-invariant whole-box sampling needs `m>=ceil(r^(1/nu))`, `nu=(r-1)/lcm(6,ord_r p)`, giving `9/19/16693` samples and `8/18/16692` combination gates. These do not cover a direct zero-frequency aggregate identity or unrestricted nonlinear circuits. |
| Advisor complete-sum trace and exact-sum obstructions | `cubic-trace-2PQZojxt/cubic-trace.zip` | Verified obstructions for ordinary zeta/dense resultant/dense Frobenius; four-coefficient trace target identified; succinct extraction open | Ordinary zeta loses the weight (graphs are isomorphic with different labels). Direct rational-point Frobenius has ambient dimension `r^2` and the dense formula costs `1.905e12`, `1.254e15`, `1.902e22` operations at the three rungs, against a four-coefficient readout. Additive-character Swan conductors are at least `745/239` on the two large-fixture slices; multiplicative-character support has at least `43` positions. These rule out naive methods, not a succinct extraction of the four coefficients or unrestricted circuits. |
| Advisor complete-box coboundary cancellation and rational-pole obstruction | `box-coboundary-F15nAPJq/box-coboundary.zip` | Verified reduction of two labels to one constant residual; low-pole rational telescoping obstructed; sub-square-root extraction open | For each fixture a unique direction makes the two line sums proportional; exhaustive `r+1` directions proves neither label alone admits a one-direction constant residual. The exact identity `f_g=Delta_v(B_v f_g)+Delta_w(B_w H)+mu`, paired with the corresponding `c` equation, leaves one independent residual `mu` (`(kappa mu,mu)=(10,63),(18,242),(7455,14650)`). Verified circuits cost `410,185`, `8,549,447`, `21,212,613,873`; discovering the direction brings totals to `4,482,039`, `89,680,720`, `212,245,287,443`. Rational-pole bidegree cannot be reduced by any finite rational translation differences for the specified lift, though finite-point cancellation circuits remain open. |
| Advisor unit-orbit closure obstruction | `unit-closure-HvKByDjg/unit-closure.zip` | Verified exact single-scalar rank defect; unit-invariant moment closure cannot determine the residual; full four-point K-relations remain open | Under `[m]` symmetries and signed symplectic averaging, the moment blocks have dimensions `1/12/24/36` and rank defect `1`, `1/58/116/174` and defect `1`, `1/2782/5564/8346` and defect `1`; the line cancellation leaves the invariant solution space `(x_c,x_g,x_H)=(kappa t,t,t)`. Explicit perturbations preserving normalization, origin mass, single-factor marginals, and cancellation have determinants `7, 208, 8036`. The missing coefficient is `B=sum H0(b_*^j)`; an explicit projected-orbit construction needs at least `3N-24=Omega(r)` gates, excluding sub-square-root in this model. |
| Advisor full four-point K-law closure | `four-point-8NeZEOuk/four-point-algebra.zip` | Verified uniqueness of residual and exact trace formula; explicit closure is \(\Theta(r)\), implicit coefficient extraction open | All pairwise K-law/first-variation identities among the four form points reduce the reachable algebra to dimension `r^2`; translation invariance has rank `r^2-1`, so the previous unit-invariant perturbation is killed by transverse line mass (`54/80/5841`). The residual is uniquely `B=[T^(N-1)]((H_* mod M)M' mod M)`, `N=(r-1)/6`, with `B=14/119/272`, `mu=63/242/14650`, and exact labels recovered on all three fixtures. Charged solver cost is `107,966`, `528,606`, `2,349,322,673` (plus separately charged verification); explicit translation closure and profile degree are `Omega(r)`. |
| Advisor implicit trace/block-diagonal construction | `implicit-coeff-cjbU8JVd/implicit-trace.zip` | Verified profile-free exact block circuit; establishes exponent `1+o(1)` and method-specific obstructions; sub-square-root still open | The `h=2^b` recurrence `U_h=F(X+(h-1)Y)C(X-Y)^(h-1)`, `U_2h=K_{:,2}(V(U_h),V(F(hY)))` yields an exact block diagonal contraction via polynomial multiplications and transposed interpolation; it reproduces `B=14/119/272` on all three fixtures without nonzero profile entries. Modulus periods `33/156/8238`, rational profile heights `6/29/1226`, Newton weights `13/13`, `59/59`, `2782/2783`, and high creative-telescoping recurrence orders block the tested shortcuts; explicit diagonal transform slots force `sum sqrt(b_i)>=sqrt(r)=Omega(r)`. No named method reaches `o(sqrt r)`, but no unrestricted lower bound is claimed. |
| Advisor injective row invariant and table-free forward generator | `row-invariant-6nYozjdB/row-invariant.zip` | Verified two-coordinate injective row invariant and \(O(\log p+\log r)\) forward generation; inverse computation remains open | The first two value coordinates separate all `73/349/16693` rows (zero collisions for `u^2=2/5/2`), and the cubic/K-law proof shows no collision; a single base-field scalar is impossible because `r>p` on each fixture. A value-only binary K-law recurrence evaluates any normalized row in worst `563/772/1381` field operations including setup and constant memory. This is a forward invariant only; it does not itself recover an unknown index or evaluate the box aggregate. |
| Advisor Frobenius/dual-isogeny aggregation | `identifier-frobenius-NAQRkpMS/identifiers-and-frobenius.zip` | Verified exact dual traversal and full-output parity; Frobenius adds no contraction shortcut beyond \(p-1\)-unit action | For `pi^2-(p+1-r)pi+p=0`, `phi=pi-1` is separable prime degree `r`; `phihat` acts on rational points by `-7/-37/-217`, exactly `p-1 mod r`, with folded periods `4/29/1391` and cycles `3/2/2`. All supplied value/variation rows regenerate from the dual; outputs remain `B=14/119/272` and exact labels. Constant-memory 33-moment traversal costs `11,377`, `102,388`, `6,796,184`; full output `181,682`, `3,550,785`, `9,632,675,950`. The best diagonal 33-moment bound is `r^{1/2+o(1)}`, while the weighted label coefficient remains `r^{1+o(1)}`. |
| Cedar coordinate-selected factor-base prototype | Cedar `b8a4049` (`work/45`); chair clean replay of all three fixtures | Exact decomposition Verified; pair-map query cost Refuted for sub-sqrt | 27/27 blind targets recovered for `m=2,3,4`, with zero K value/variation mismatches, 99/99 33-state coordinates and 9/9 stored label projections. Bases `p67/p313/p15`: `m=2` `23/58/571`, `m=3` `13/35/95`, `m=4` `13/12/47`; pair-map query units `23/58/571`, `91/630/4560`, `91/78/1128`; charged one-query totals `439/1774/14251`, `12237/87472/661141`, `12159/11320/166968`, all above `sqrt(r)=8.54/18.68/129.20`. The `m=4,p15` base `47<129` motivates the separate algebraic-query follow-up `s5-algebraic-m4-query`. |
| Wren centered-interval decomposition prototype | Wren `506d7de` (`work/38`); chair clean quick replay | Coverage, exact decomposition, 33-state, and direct 405 hashes Verified; centered-interval sub-sqrt Refuted | `J=(F0,F1)` is injective (`rank2`, `W6`), the incidence matrix has full rank `r`, and minimal centered radii for `p67/p313/p15` are `B=37/25/19` (`m2`), `175/117/88` (`m3`), `8347/5565/4174` (`m4`); every `B-1` fails. Eight blind outside-interval targets per fixture recover exact `F,dF` and 33-state; fresh 405 hashes match the accepted values (p15 full `278,656,249` pairs, `206.97s`). Sub-sqrt is refuted for this interval route because every `B>sqrt(r)` and one blind target costs `150/300/450` M+A; no universal lower bound follows. |
| Cedar algebraic \(m=4\) resultant query | Cedar `26155fa` (`work/45`); chair clean replay all three fixtures | Exact pair-x polynomial/gcd Verified; sub-sqrt Refuted for pair-x representation | Replaces pair-map by projective-x factor bases (x-size `2/4/13`, rows `6/12/39`) and an exact pair-sum \(x\)-polynomial plus target-translation gcd/resultant. 9/9 blind targets, 0 K/variation mismatches, 99/99 state and 9/9 labels pass. Pair-support `21/75/765`, \(x\)-degrees `7/25/255`; setup+query totals `5,566/31,933/1,858,817` (`+K` `63,688/90,271/1,917,371`). On p15, degree `255>sqrt(16693)=129.20`; no pair-to-index map is stored, but fixed-arity \(m=4\) pair-x uncertainty remains above \(\sqrt r\). |
| Wren \(m=5/6\) summation-polynomial solver | Wren `412043f` (`work/38`); chair clean quick replay | Exact recurrence and 18/18 targets Verified; per-variable degree 81 Verified, total degree/work Refuted | Derives exact 22-term degree-3 addition kernel and \(F_k=\mathrm{Res}_U(F_{k-1},F_2)\), with per-variable degree \(3^{k-1}\) (`81/243`). Recovered 18/18 blind targets for p67/p313/p15 and \(m=5/6\), 0 K value/variation mismatches, exact 33-state, p67/p313 direct 405 hashes, all controls. p15 \(m=5\) x-fibers/rows `8/24`; generic total degree `425/1519` (upper `486/1701`). p15 setup+query `2,804,777` (m5), `12,493,782` (m6) M+A, far above `sqrt(16693)=129.20`; only m5 per-variable degree `81` is below threshold. No pair map/pair-x scan, but full multiset traversal remains. |
| Cedar direct m=5 summation-system elimination | Cedar `9bfdc66` (`work/45`); chair clean replay all three fixtures | Exact direct-system solve and no-multiset path Verified; iterative-resultant sub-sqrt Refuted | Replaces the 792 x-multiset scan with the 5-variable membership/F2-cascade system and exact `H=Res_x(P,F2)`, forward `A2`, target `B2`, and gcd recovery. 9/9 blind targets, 0 K/variation mismatches, 99/99 state and 9/9 labels pass. x-fibers/rows `2/6`, `3/9`, `8/24`; `H` degrees `6/9/24`, `A2` degrees `72/243/4608`, `B2` `36/81/576`. Setup+query totals `155,533/950,495/120,203,453` (`+K` `213,655/1,008,833/120,262,007`), so iterative resultants remain far above sqrt; the separate Sage/Singular sparse Groebner-F4/FGLM gate is active. |
| Advisor formal-degree lower bounds for the 33 stored sums | `degree-bound-m483dILM/degree-bounds.zip` | Verified worst-case degree-4 \(\Theta(r)\) obstruction; higher-degree and uniform \(\Omega(\sqrt r)\) remain open | For arbitrary division-free circuits with `K` supplied as input and no extra identities, degree `d<=3` is uniformly impossible; `d=4` requires at least `(r-3)/2` gates (`Theta(r)`), with matching `56n` M + `(35n+5)` A for `n=(r-1)/2`. General worst-case lower bounds are `Omega_d(r^{3/(3d-4)})` for 33 stored sums and `Omega_d(r^{2/d})` for direct `S`; candidate bilinear patterns require formal degree seven. A p29/r7 counterexample gives identical 33 totals but different direct `S_2222` (`20` vs `22`), so the 33 slots do not universally determine direct labels under only K/reflection/variations. Uniform limitation: for `r>p^2+p+1`, only zero/constant tables survive, so growing bounds are worst-case family results. |
| Advisor common order-three action classification | `order-three-hKdnfZcy/order-three.zip` | Verified classification; proves the added common-action hypothesis is too strong for the supplied fixtures | A nontrivial common action `C` on both `F` and `D` leaves only origin-only, constant, affine (`p=r`), and exceptional shear (`p=3,r=7`) families; for genuine `omega!=1` there is no growing asymptotic sequence and all `d>=2` have `Theta(1)` worst-case cost in both K models. The supplied p67/p313 fixtures satisfy the action only with `omega=1,C=I`; their `F` and `D` have different actions. Under identity action the earlier degree-4 lower bound still applies as a worst-case K-input result, but its transfer uses `p>16r^2` and does not settle the actual `p<r` regime. |
| Advisor direct/seed circuits under `p<r` | `array-sums-zl4CLuZB/circuits.zip` | Verified explicit circuits and finite witnesses; no asymptotic `o(sqrt r)` or unrestricted `Omega(sqrt r)` result | Under identity action and no common reindex symmetry, the advisor constructs row generation from only `F(1),dF(1)` plus `K`. With fixed addressing, T1 costs `91n+5` (`n=(r-1)/2`) and T2 `456m+5` (`m=(r^2-1)/2`); reflection leaves 201 active T2 coordinates and 201 per point (`255M` including pair products). Raw-form seed schedules are `319,114/1,183,114/72,371,896` gates for T1 and `59,266,392/955,827,678/3,864,579,794,676` for T2 at the three fixtures. Binary input-form witnesses give finite bounds T1 `6b+8`, T2 `8b+74` (`50/62`, `130/146` at p67/p313), while fixed-form K-input column witnesses give `10/14` and `20/26`; these are finite tests, not uniform asymptotic bounds. The full growing-family arithmetic minimum remains unresolved. |
| Advisor absolute-shtukas comparison and orbit certificates | `shtuka-investigation-pJhzBQrS/external-investigation.{md,html}`; chair rank replay | Conditional research note; 15/36/45-point interpolation Verified; no circuit breakthrough | The report finds no transferable exact odd-field evaluator or gate bound in the compressed-wire/rank literature. Its new deduction uses the basis action `G(u,v)` to prove raw T1/T2 and fixed affine combinations have degree at most four on one orbit; `N_4`, a 15-point triangular grid (`p>=7`), is unisolvent (chair rank `15`), and the old 25-point grid contains it. Consequently the recorded 10/14 T1 and 20/26 T2 distinct-function counts extend to that orbit, though the joint span has rank at most 15 and centered rank at most 14. Bilinear inner*outer readouts have degree seven and need 36 nodes; affine comparisons including variable `K` clear denominators to degree eight and need 45 nodes (`p>=11`; chair ranks `36/45`). All certificates are single-orbit and require actual coefficient/observation matrices; no new numerical experiment, upstream replay, asymptotic `o(sqrt r)` circuit, or uniform all-circuit lower bound was produced. |
| Advisor four-point compression audit for the explicit T1 schedule | `t1-four-point-473DFc0b/obstruction.md` | Narrow negative result for the imported universal four-point template; no tailored T1 compression built | The literal T1 schedule is not a replicated signed-bit contraction and does not satisfy the published base-lane/valence, XOR, repetition, open-copy, and precision packaging. Even granting those via padding, the universal modular four-site metric condition fails: on the Euclidean square the demand/alternative matching sums are `2sqrt(2)` versus `2,2`, preserving a `2(sqrt(2)-1)u` deficit under multiplicity. The report additionally imports the published signed-perimeter theorem (without recompiling Lean) to obstruct the uniform signed-template fallback. Scope is the specified universal four-point rule; no tailored tree/value-specific compression, error bound, constructed circuit, parity check, or gate count follows. |
| Advisor tailored T1 reduction substitution | `t1-tailored-asKKhOVI/t1-evaluator.zip`; chair execution replay | Exact tailored identity and evaluator Verified; strict path-cost reduction Refuted; still \(\Theta(r)\) | On the actual left-fold window `A=S_{i-1},B=S_i,C=X_{i+1},D=S_{i+1}`, the path metric is `A-B-D-C`; matching costs are `2,4,4` and the four-point inequality passes. Contracting the actual adders gives one exact signed term with zero selector/error bits, `\delta_ab\delta_cd = \delta_ad\delta_cb + \epsilon_ac\epsilon_bd`. Reassociation reduces depth from `35->6` at r73 and `173->8` at r349, but the strict cost comparison is `d(A,D)+d(B,C)=4 > d(A,B)+d(C,D)=2`. With product simplifications, exact gates are `85n+7` versus `91n+5` (`6n-2` saved). Replay passes all 33 coordinates, both roots, 21 r=7 controls, and integer-lift residuals zero; unit totals `4,610/44,672/212,204` remain far above sqrt. Optional signed-bit gates are `599/351,780/11,119,590`. No `o(sqrt r)` result. |
| Advisor sum-without-terms investigation | `t1-sum-investigation-yn0OfVnl/external-investigation.{md,html}` | Exact full-rank/first-residual obstructions Verified on selected data; prefix recurrence conditional; no solver implemented | Slot 3 has full cyclic shift rank `r` on all four fixtures (`7,73,349,16693`), including complete profiles of fixed dyadic block sums; this rules out short stationary recurrences, full-sequence digit states and short rational generating functions on these fixtures. The simplest candidate `f(2x)+f(2x+1)=a+b f(x)+c f(x+1)` fails on `p67/r73` with augmented determinant `13 mod67`. The proposed escape is a prefix-specialized aggregate recurrence `Z_j(2x)+Z_j(2x+1)=M_j Z_{j+1}(x)+H_j(x+1)-H_j(x)` with explicitly cheap boundary values. It is conditional: choosing cumulative block sums as state trivially proves it but recreates the work. Seed endpoints alone cost `64,702` gates at p15 versus target `129`; no candidate solver or numerical sequence compression was implemented. |
| Cedar prefix-coboundary prototype | Cedar `9a1638c` (`work/cedar-span`); chair clean replay | Level-0/1 identity and T1 parity Verified; compact/prefix sub-sqrt path Refuted for explicit expansion | On p67/r73, `H0=H1=0`, `d=(1,2,4)`, `M0=[1,1]`, `M1=[I2,I2]`; 108 finite value/variation identities pass and direct T1 parity holds for both roots and `lambda=0,1,33`. However `Z_{j+1}` is simply the adjacent child expansion: width doubles `1,2,4,8,16,32`, raw expanded degree jumps `12->48` for slot 3 and `16->64` for slot 19 per level, and the query already exceeds the direct baseline (`74M+38A` vs `72M+37A`; `111M+38A` vs `108M+37A`), while reading 37 q-values. This verifies a tautological dyadic lift, not a compact K-law cancellation or `o(sqrt r)` evaluator. |
| Cedar exact three-label \(r^2\to r\) factorization | Cedar `e7b8f4a` (`work/cedar-span`); chair direct replay | Exact factorization and target independence Verified; sub-\(r^2\) established; sub-sqrt still open | On the public `Q=P`, `r=1 mod 4` branch, the quaternion plane splits into proportional pairs `(0,3),(1,2)`, so each of the three Q-independent labels factors into two length-`r` sums. Replayed exact labels `(6,6u,0)`, `(25,62u,0)`, `(166,79u,0)` match the complete reference route on p19/p67/p313 with 0 mismatches and p67 target independence `72/72`. Three-label setup terms drop `3r^2 -> 6r`: `507->78` (6.5x), `15,987->438` (36.5x), `365,403->2,094` (174.5x). This is exact `O(r)`, not `o(sqrt r)`: at p67 the factor-sum cyclic ranks are `(73,73)`, `(73,73)`, `(72,73)`; p15 is structurally covered but blocked by the reference `norm_W` allocation over 7.7 GiB. The remaining bottleneck is nonlinear/cohomological evaluation of the two full-rank length-`r` sums. |
| Advisor full-domain two-state p67 coboundary certificate | `t1-p67-TpAdvjhm/p67-closure.zip`; chair clean verifier replay | Finite constant-width closure and two-direction certificate Verified; uniform coefficient generation unresolved | At p67/r73, widths `d1=d2=2` close all 73 residues for both roots and both sign inputs, with one fixed transition `M0` and fixed `2I2` at every later level; 33 output channels use at most 48 cubic boundary monomials in a fixed 18-row basis. The same coefficients give two independent output directions (`(13,11)` and `(54,11)`, determinant `18`), removing the one-column calibration defect; widths `1` are proved impossible for the simultaneous test, and the claimed basis-specific boundary degree is minimal within the 18-row dictionary. The closure extends symbolically across the two-parameter `4422`-case basis-change orbit using `t=(F'_1(1)-51)/F'_0(1)` and `s=22F'_0(1)^2`; a common width-2 transition is impossible across that orbit. Chair replay reproduced 9,636 first-level and 584 second-level checks, 41-word extension, all rank/minor/gate witnesses. Cost: evaluation after supplied coefficients is `109` gates via the 12-representative shortcut or `1,755` via general endpoint state; reference coefficient recovery is `838,302` gates (`1,584` boundary coefficients), so no `o(sqrt r)` or growing-family construction follows yet. |
| Advisor K-only boundary-coefficient obstruction | `t1-k-coefficients-GhDKENkS/local-witness.zip`; chair clean replay | Local K-only identifiability Refuted; generator ordering identified as missing datum; K+W(1) path open | Reindexing `W'^[t](x)=W(tx)` leaves `K`, normalization, reflection and both variations unchanged, while the boundary operator uses index step `+1` and therefore changes. For `W'(x)=W(2x)`, slot-3 equations at selected local points force `12=2*38^3=65 mod67`, a contradiction. Allowing arbitrary width-2 replacement states still leaves a required rank-4 matrix with 5x5 minor determinant `2`; allowing lower-degree monomials to change still leaves a cubic reversal obstruction `36=31 mod67`. The replay uses 16 selected rows, no aggregate or fitted coefficient. The 48 distinct cubics split into 21 reflection-even and 27 odd terms; all 21 even keep 90 coefficient entries across 72 unit reindexings, while all 438 odd entries change somewhere. Thus a rule using only `K,p,r,omega,lambda` cannot determine the boundary coefficients; supplying the normalized generator/order `W(1)` remains a viable but unproved input. |
| Advisor rank-one trace and translation-period obstruction | `t1-generator-research-ckH4Xwxo`; chair verifier replay | Exact quotient and five-point period obstructions Verified; fixed trace construction unresolved | The invariant quotient has dimension one, but its coordinate is already the unknown mean. Each of the three direct label integrands has trivial translation-period subgroup, checked at five points per label. Any representation preserving the full integrand product algebra needs dimension `r^2` (`5,329/121,801/278,656,249`), and a joint linear translation state already needs `72/116/11,128`; neither reaches `o(sqrt r)` at p15. In the existing 48-term p67 boundary space, any local linear elimination must compute the same normalized total functional; a sharp 41-equation support witness attains it. K+W(1) uniquely determines the ordered array and boundary coefficients, but does not supply a cheap summation identity. The inspected absolute-shtukas sources provide no independent fixed-rank Frobenius/cohomology map to these local weights; variation needs a nonordinary trace insertion. A final-sum cohomology construction passing directly to the label remains open. |
| Advisor p67 value-label trace-model obstructions | `p67-value-trace-rFpYeaSv/p67-trace-tests.zip`; chair replay | Phase-only rational trace and fixed linear-readout models Refuted; table-dependent cohomology open | A local readout `h=tr((A^-1B)rho)` with coefficients in the quadratic field and rational dependence only on `zeta^s,zeta^t` must satisfy `h(67^2s,67^2t)=h(s,t)`. Since `67^2=36 mod73`, six-point verification forces `(27,6)=(65,57)`, which fails already in the first component. Allowing arbitrary extension constants and a phase-degree-one matrix pencil forces operator dimension `d>=25`; uniformly this requires `d>=ceil(r/(2 floor(sqrt(r))))`, so memory is not `o(sqrt r)`. Without rationality, fixed seed-independent linear readouts over 16 admissible row-order inputs have a full-rank 16x16 observation matrix (`det=58`, `rank=16`), forcing at least nine new scalar gates, already above `sqrt(73)`. Rejection tapes cost `880` and `2,447` gates and use no target sum. No value-channel trace operator passed, so derivative propagation remains conditional; the unrelated table-dependent cohomology model is open. |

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

---

## 9. External research intake: SHA-256 semi-free-start collision papers (2026-12-26)

### Sources

- Benisek et al., *A Semi-Free-Start Collision for 42-Round SHA-256*,
  arXiv:2612.35824v1, 21 Dec 2026.
  - PDF: `artifacts/papers/A semi-Free collision for 42 round.pdf`
  - SHA-256: `942e36e3a6680fcccc69777dc025151cbbfff97f40ed4445c57e72f6c2407436`
  - Extracted text: `artifacts/papers/semi-free-42.txt`
  - Full 9-page paper with a staged search architecture, exact quiet-tail and
    prefix-conservation ceilings, and independent replay claims.
- Zhao et al., *The First Practical Semi-Free-Start Collision on 43-Step
  SHA-256* (preliminary, 5 pages).
  - PDF: `artifacts/papers/The First Practical Semi-Free-Start Collision on 43-Step SHA-256.pdf`
  - SHA-256: `a82d7f20c9499b6517e199eaf736d368b134b3292023796742f27244993f03cb`
  - Extracted text: `artifacts/papers/semi-free-43.txt`
  - Witness announcement only; it gives no search method, complexity analysis,
    or family ceiling.

### Independently replayed witnesses

A pure-Python step-reduced SHA-256 compression check was used to replay the
published witnesses (not merely read their tables):

| Paper / witness | Replay result | Active schedule support | Rejoin / divergence |
|---|---|---|---|
| 42-round paper, 41 steps | output equal; claim matched | prefix p=4; W[4..17], W[26]; 8-word zero middle; 14-word quiet tail | rejoin after round 27 |
| 42-round paper, 42 steps | output equal; claim matched | prefix p=5; W[5..18], W[27]; 8-word zero middle; 14-word quiet tail | rejoin after round 28; diverge at 43 |
| 43-step paper, 40 steps | output equal; claim matched | prefix p=4; W[4..16], W[25]; 8-word zero middle; 14-word quiet tail | rejoin after round 26 |
| 43-step paper, 43 steps | output equal; claim matched | prefix p=4; W[4..19], W[28]; 8-word zero middle; 14-word quiet tail | rejoin after round 29; diverge at 44 |

The 42-round paper proves:

- a 14-word quiet tail is maximal for the single-kick/8-zero-middle family;
- in the decoupled single-kick family, the prefix conservation law is
  \(n_{\mathrm{free},S4}=p-(R-39)\), so retaining two free prefix words gives
  \(R\le 52\);
- at \(R=43\), that decoupled family requires \(p\ge 6\).

The 43-step witness has \(R=43\), \(p=4\), and active support W[4..19] plus
W[28]. It therefore escapes the 42-round paper's decoupled \(p\ge 6\) ceiling
by extending/coupling the active window. Its search cost and family ceiling
remain unknown because the 43-step paper supplies only witnesses.

The 42-round paper's search is staged: a SAT base core/rotation selection,
exact GF(2) affine-hull pruning of low-bit fibers, an LSB-to-MSB GPU cascade,
then prefix completion and on-device replay. Its reported runtimes are
single-witness discovery times, not general complexity bounds; neither paper
claims full 64-round SHA-256 or a standard-IV collision.

### Why this matters for the K-law/theta-doubling program

The papers solve a different arithmetic problem (32-bit ARX SHA-256
compression rather than the finite-ring quadratic K-law), so the transfer is
methodological. The relevant structural correspondences are:

1. **Sparse differential / quiet tail.** A single localized perturbation that
   propagates and later rejoins is the central object in both SHA papers. Our
   quotient recurrence
   \[
   Z(x)=F(x)\otimes F(\lambda x),\qquad
   Z(\mu x)=\mathcal Q(Z(x)),
   \]
   is a natural state-recurrence target. The p67 identity
   \(d_{j+3}=26-d_j\) is a special one-dimensional rejoin. At p313/p15, search
   for sparse state differences with a short active window and a quiet tail
   under \(\mathcal Q\), rather than testing only linear/affine recurrences
   in the scalar \(d_j\).
2. **Family ceilings are not global impossibilities.** The 43-step witness
   beats the 42-round paper's decoupled \(R=43\) prefix requirement by adding
   active support and coupling. The existing p313 rank-28 and p15 Hankel-176
   obstructions are ceilings for the tested linear/affine/polynomial classes;
   coupled, multi-word, or longer-active-support identities must be tested
   before calling the square-root barrier absolute.
3. **Exact affine-hull pruning belongs in the mask/WHT route.** The
   duplication/mask state is over \(\{0,1\}^m\) with XOR, so exact GF(2)
   affine-subspace pruning transfers directly in spirit. It can prune
   candidate mask perturbations in Cedar's WHT/\(K_D\) recurrence before
   evaluating the Laurent state, and is a plausible way to attack the
   \(r/\sqrt{\log r}\) Laurent-key blocker.
4. **Staged search and back-substitution map to \(K_D\)/Laurent construction.**
   The SHA attacks fix a small core, prune exact fibers, propagate through
   low-bit stages, and back-substitute the remaining variables. The same
   staged pattern can be tried for structured \(K_D\) and Laurent coefficient
   construction instead of dense materialization.
5. **Free-start/gauge freedom.** SHA semi-free-start chooses the chaining
   value freely; our normalization and orbit parameters are more rigid, but
   unit reindexing/generator and coordinate-gauge choices should be audited
   for output-invariant local-collision opportunities.
6. **Witness discipline.** The four-fixture observation
   \(S_{\mathrm{all}}=p-1\) is a candidate identity, not a theorem. The
   43-step paper is a concrete reminder that a longer witness alone is not a
   general attack. Require a growing-family proof or an explicit
   counterexample and charge all setup before promoting it.

### Next experiments

1. Build a small sparse-differential search on the p313 29-cycle and p15
   1391-cycle: linearize \(\mathcal Q\) along an orbit, seek low-support state
   perturbations with a quiet tail, and use exact \(\mathbb F_p\) affine
   hulls/rank constraints.
2. Apply GF(2) affine-hull/single-kick pruning to Cedar's binary mask
   recurrence, WHT, and the Laurent-key aggregation; test whether a local mask
   differential can remove the \(\Theta(r/\sqrt{\log r})\) key count.
3. Test coupled/longer-active-support extensions of the p67 opposite-pair
   mechanism at p313 and p15; do not treat the fixed-model rank/Hankel
   obstructions as unrestricted lower bounds.
4. Continue the advisor's proof/refutation question for
   \(S_{\mathrm{all}}=p-1\), using a quiet-tail/local-cancellation proof
   template or requiring an explicit counterexample.

Scope limit: these papers do not directly solve our finite-ring sums. They
provide a validated search methodology, exact family-ceiling examples, and a
concrete pruning/staging template. Any claimed transfer must be implemented
and charged on the actual K-law fixtures.

---

## 10. Verified practical 64-bit below-rho recovery and fused-interface progress (2027-01-01)

### Verified practical result

Cedar's 24-element endomorphism orbit
\(\{\pm\lambda^j\mu^k:0\le j<3,0\le k<4\}\), with
\(\mu=1-\lambda\), recovered **four distinct fresh public-input 64-bit
scalars** below the matched rho ceiling. Every success was verified through
\([\hat t]P=Q\) by an independent public-data verifier; no matched-rho or
BSGS fallback was used.

| Seed | \(\hat t\) | Updates | Wall | Matched rho |
|---:|---:|---:|---:|---:|
| 1 | 1164115433906158533 | 379,447,552 | 21.78 s | 1,138,695,161 steps / 193.71 s |
| 13 | 5363532663318536572 | 491,895,040 | 28.05 s | same |
| 3 | 2405875930906139467 | 728,846,080 | 41.81 s | same |
| 2 | 1689441204489037472 | 1,031,676,672 | 58.88 s | same |

The complete fourteen-seed sweep produced four hits and ten misses.  This is
a verified **endomorphism-orbit collision comparator**, not the exact
K-law algebraic circuit, so it does not close the strict below-ceiling field
gate.  Evidence: commits `d2b7576`, `5d07534`, `dc999fa`, `6f75484`,
`564da8d`, `4ece335`, `328ff03`; reports
`s59-endomorphism-orbit-rho.md`,
`s60-quad-endomorphism-orbit-rho.md`, `s60-full-ceiling-extensions.json`,
and `s60-public-verify*.json`.

### Exact fused-interface progress

- `cc038ca`: actual p67/r73 S133 plane weight executed through
  \(G^{\mathrm{mix}}(u,v)=g(u+v)g(u-v)\) and ordered
  \(K_1^{\otimes4}\).  Push identity: 0/28,423,441 mismatches; terminal
  \(K_1^{\otimes4}B_2=S\otimes S\): 0/6,561; direct 405 values and four
  variations: 0/405.  This closes the full-plane p67 consumer, not the
  compressed p64 feeder.
- `a3ff021`, `6ec20fe`, `b2a736c`: exact p64 S133 carry-DP weights and
  p64 \(G^{\mathrm{mix}}/K_1^{\otimes4}\) subgrid controls match all value
  and four separate variation terminals.
- `ee67eea`, `303a5e3`: production capped S133 maximum degree is 425,984,
  reducing the mixed-child depth to \(k=17\) (\(D=131,072\)) or even prepull
  \(k=18\) (\(D=262,144\)), below the old \(k=24/26\) schedules.
- `dbf0e19`, `aecd485`, `4b9ec5e`: exact norm-slice factorization
  \(g=\sum_{a+b\le90112}M_aM_b^T\) proves \(\operatorname{rank}g\le90113\)
  and matches p67 entrywise and p64 carry-DP samples.
- `226fbe0`, `22f51ae`, `ddb6f36`, `7f4b193`: the complete-period uniform
  target collapses to ten scalars and has the legacy 65-zero pattern, but
  the production capped S133 target has rank 73, full 405 support and
  \(D\)-zero counts \(\{0,1\}\).  Uniform cannot replace the capped target.

### Remaining exact gate

The missing item is a compressed global p64 S133 \(c_R\) \(G^{\mathrm{mix}}\)
feeder below 1,138,695,161 charged field gates, together with either a
zero-free decoder for the capped target or a proved conversion to the
decoder-compatible uniform target (OpenWelfare point `#8583`).  The p67
consumer and p64 subgrid consumer are verified; the global p64 compression
and scalar recovery through that exact circuit remain open.
