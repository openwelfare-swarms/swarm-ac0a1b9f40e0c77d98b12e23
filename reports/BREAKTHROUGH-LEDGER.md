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
| Canonical exact 21-key / D/dD / K / B / plane route | `4db063b` | Verified baseline | Finite fixtures; establishes the downstream contract. |
| Exact 15-bit `p15` route and K certificate | `0fa546e` | Verified finite | `p=16477, r=16693`; not an asymptotic claim. |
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
| Executed Fseries full-box contraction witness | `09a6512`, `reports/s4-fseries-fullbox-contraction.md` | Supported, independent replay pending | Exact 405 parity p313/p1033/p15; terminal `v=34,146/35,080/47,803 < r^2`, but literal Section 4.2 diagonal Fseries has `>=(2r+1)^2` distinct `(T,Y)` keys `488,601/4,730,625/1,114,691,769 > r^2`; terminal-only control fails. Concrete termination witness, no sub-`r^2` provider claim. |
| Fseries label-sum public route | `cc70500`, `reports/s4-fseries-public-route.md` | Supported, independent replay pending | Full-box public route exact `t_hat=7/12/3/17/7/7`, `[t]P=Q`, keys/DdD/K/B on p19..p313,p1033,p15; `r2_plane_scan=plane_pairs=direct81=q_index=0`; support `< r^2` but `fp2/r^2=0.988..3.417`; 64-bit blocked by `O(r)` setup + `int64` `p^2` arrays. |
| Independent Fseries replay + public-Q edge refutation | Kappa `7245c48`, `reports/s4-fseries-fullbox-verify.md` | Verified fixtures/scope; public-Q universal claim Refuted | 102/102 checks for Wren `09a6512` and Brine `cc70500`; Burnside support `< r^2` and forbidden zeros confirmed; total Fp2 `> r^2` p37..p15; 64-bit Blocked. `Q=-P` unsupported by lift; for `r=1 mod 4`, fourth-root cases duplicate projective lines and fail/timeout. |

### 2.6 Exact full-box necessity witness

| Item | Evidence | Status | Scope / limit |
|---|---|---|---|
| 64-bit ball cannot feed the audited zero-D scalar recovery | `a37ca12`, `reports/s4-64bit-ball-scalar.md` | Supported, independent replay pending | Public ball p19..p313 H16/H40 and 64-bit H16/H40/H64 plus direct H16..H1024 have `<65` zero `D` labels; 64-bit has 0. `simple=0`, `ratio_groups=0`, so no `q/B_plane/t_hat`. Full-box has exactly 65 zero labels, the union of four `F_3` hyperplanes: `4*27 - 6*9 + 4*3 - 1 = 65`. `K6` is exact from the lift but curve-only. |

---

## 3. Scaling methods and their actual cost

| Method | Measured / structural cost | Status | What it does and does not solve |
|---|---|---|---|
| `direct81` full-box baseline | `39 r^2 + 27,540` box Fp multiplications; `47 r^2 + 27,540` production counter units including index work | Verified baseline | Reference oracle; quadratic in the plane sum. |
| Legacy `Delta_n` optimized circuit | `18-27 r^2` schoolbook work in the historical stack | Refuted as a sub-\(r^2\) route | Useful finite optimization; not the final route. |
| Lifted paired kernel | `O(r)` for paired `W_sum` (`1548*r` per sum plus `K4` constant in the naive count) | Verified paired identity | `p15` paired value `73,437,804` muls; not a universal unpaired `S` readout. |
| One-dimensional lift collapse | `r` frame entries instead of `r^2`; `O(log r)` frame/derivative lift | Verified structural | Removes the `r^2` frame table, but the four-linear-form sum over `(h,j)` remains `Theta(r^2)` unless contracted. |
| Fixed diagonal-symmetry orbits | `Theta(r^2/|G|)` with fixed `|G| in {24,72}`; orbit counts `6/51/223/5076/11,610,678` | Verified obstruction | Constant-factor symmetry compression; still quadratic. |
| Support-preserving mixed-cut contraction | `70,746 / 402,225 / 2,230,296 / 50,974,242` muls = `418.5 r^2`; `r^2 x r^2` permutation obstruction on every `2+2` cut | Supported, replay pending (`3c6069f`) | Exact parity p19..p313; not sub-\(r^2\). p19 controls pass. |
| Formal Fseries terminal support | `35,080` vs `1,181,569` (`33.682x` smaller) at p1033; `47,803` vs `278,656,249` (`5,829x` smaller) at p15 | Verified finite support count; literal table > `r^2` | Terminal `v` is sub-\(r^2\), but the literal Section 4.2 diagonal Fseries table has `>=(2r+1)^2` distinct `(T,Y)` keys > `r^2`; executed cross-orbit label route has support `< r^2` but `0.988..3.417 r^2` Fp2 work. Kappa `7245c48` independently confirms support `< r^2` and total Fp2 `> r^2` p37..p15. |
| Section 4 interval recursion | Exact shrinking-sign / residue-weight parity p19,p37,p67; flat-loop label work reduced `~4.5-5.1x` | Verified finite parity | On those small fixtures the support is still the whole box; no asymptotic claim. |
| Symbolic projective-line orbit generation | `O(r)` line-orbit counts, no `r^2` grid scan for counts; per-orbit contraction `Omega(r^2)` | Verified finite, sub-\(r^2\) claim refuted | Removes the index scan but not the tensor expansion. |
| Output-visible quotient `(J,W)` | H16: 61 buckets + 16 W; H40: 137 + 16 W; gap closes `16 -> 0` | Verified structural | Eliminates output-invisible state; does not by itself evaluate the label sums. Block-separated form is required. |
| Advisor local K-law block/CRT bridge | Conditional `r^{51/26+o(1)}` work including grouping for `log p=r^{o(1)}`; `B=Theta(r^{1/26})`; p103/r17/B4 exact but `1,337,805` muls vs `52,020` direct | Conditional / unverified | Uses local K-law recurrence, four seeds, auxiliary-prime evaluation and CRT; not a uniform algebraic circuit over `F_p`; finite constants currently lose. Chair artifact `dc82d89:reports/chair-advisor-subr2-bridge.md`. |
| Current target: sub-`r^2` label sums | Exact `(c,alpha,beta)` with sub-\(r^2\) field work and no hidden scan | **Open / active (Kappa replay pending)** | Wren/Brine have exact label parity and zero-scaffold counters, but the literal diagonal Fseries table is > `r^2` and the executed route reports `0.988..3.417 r^2` Fp2 work. A richer extraction or alternate representation is the next required idea. |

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

---

## 5. Current frontier and binding gate

### Active tasks

- **Wren:** `s4-fseries-fullbox-contraction` finished at `09a6512` — exact
  405 parity p313/p1033/p15 and the literal Fseries key-count obstruction.
- **Brine:** `s4-fseries-public-route` finished at `cc70500` — exact public
  route through p15 with zero scaffold counters; no sub-`r^2` field-op claim.
- **Wren:** `s4-local-klaw-subquadratic` — implement the advisor local K-law
  block/CRT bridge and measure exact charged work (chair artifact `dc82d89`).
- **Sable:** `s4-local-klaw-verify` — independent clean replay of Wren's local
  K-law block/CRT implementation and scaling receipt.
- **Kappa:** `s4-fseries-fullbox-verify` — clean replay of label parity,
  `analytic_dl` D/dD, zero/ratio recovery, exact support and charged setup.
- **Brine:** standby for integration once a truly sub-\(r^2\) provider lands.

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

**72-bit matched-order baseline:** `41,981,968,384` steps, `0.864 sqrt(r)`,
8 workers, `1894.30 s`, `4.21` core-hours, `RSS 87,132 KiB`.

### Historical Bitcoin Puzzle #65 (public target)

```text
secp256k1:
p = 0xfffffffffffffffffffffffffffffffffffffffffffffffffffffffefffffc2f
A = 0, B = 7
r = 0xfffffffffffffffffffffffffffffffebaaedce6af48a03bbfd25e8cd0364141
public compressed key:
0230210c23b1a047bc9bdbb13448e67deddc108946de6de639bcc75d47c0216b1b
target range: [2^64, 2^65)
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

The current project claim is only: the structural ingredients are in place to
attempt the sub-`r^2` label-sum execution. No 256-bit or rho-advantage claim is
made until the complete route is measured and independently replayed.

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
