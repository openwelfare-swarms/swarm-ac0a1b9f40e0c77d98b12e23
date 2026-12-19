# First-Slice Plan: Exact Micro-Pipeline & Adversarial Proof-Audit Gate

- **Companion to:** [`external-investigation.md`](external-investigation.md) and [`tool-skill-matrix.md`](tool-skill-matrix.md)
- **Pinned target:** `DavidBurkett/clanker-vs-the-curve` commit `0b7fffa1c49b961a9c1b328b8a5c92d3425865b440ce9e628eafc12ed1e8726b`
- **Objective of Slice 1:** Establish—or decisively refute—the **end-to-end executable validity** of `Prime-field-formal.pdf` on small primes *before* spending swarm budget on large-scale C++/FFLAS optimization or Lean 4 formalization. The shared swarm objective is in [`AGENTS.draft.md`](../AGENTS.draft.md): a verified total-cost reduction (100x is the first milestone), all three cost senses kept separate, and **zero unaccounted bits** as the long-range target.

---

## Why This Slice First

`[observed]` The pinned repository leaves three decisive verification gaps:
1. `check_formal.py` uses overflow-prone `numpy.int64`, tests only $a=3$ (not $a=81$), uses triangular-grid interpolation that breaks at $2d \ge p$, and tests only $l=1$ in 2D.
2. The actual **ECDLP geometric pipeline** (Sections 6–10: quaternion right ideal $\to$ periodic frames $\to$ $b_0(Z), b_1(Z)$ $\to$ rank-16 Riemann tensor $K$ $\to$ $D_L(Z)$ $\to$ $E[3]$ étale algebra $\to$ simple-zero gradient $\to$ $B_j$ $\to$ $t$) has **no executable code** anywhere in the repository.
3. The **multi-step box recursion** ($l \ge 2$, single diagonal weights $w_i = (M_0'/M_i)^2$, Section 4) and the **exact constant/exponents** of eqs. `\eqref{Fcost}`, `\eqref{Fvol}`, and Section 3 modular-form bounds have no machine-checked audit.

Slice 1 closes all three gaps with independent verification and zero secret-scalar leakage.

---

## Orthogonal Task Portfolio (4 Independent Tracks + 1 Independent Verifier)

| Task ID | Track / Role | Owner (Swarm Slot) | Exact Objective | Budget Cap | Stop Condition |
| --- | --- | --- | --- | --- | --- |
| `s1-exact-core` | Track A: Exact Core & Mutation Tests | Worker 1 | Implement `ExactRing` (`FlintAdapter` + `PurePyReferenceAdapter`) and `FormalDoubler` with polynomial-expansion `lift(d)` (no grid singularity) + arbitrary quadratic phase rule (Section 2.3). | 45 min / 2 GiB RAM | Gate S1.1 passes or concrete defect documented; exact baseline and negative tests recorded. |
| `s1-geom-e2e` | Track B: 81-Coord Geometric End-to-End Pipeline | Worker 2 | Implement `CurveGeometry` (Sections 6–10) using `DirectEnumerationOracle` and deterministic $E[3]$ finite étale algebra (Section 10.3), recovering $t$ from $(E, P, Q, r)$ without $t$ ever entering the solver. | 90 min / 3 GiB RAM | Gate S1.2 passes across all test families or counterexample isolated; cost terms recorded. |
| `s1-box-smt` | Track C: Multi-Step Box Recursion & Z3/Symbolic Audit | Worker 3 | Implement `BoxResidue` (univariate-DP residue solver for both $H_b$ cutoffs + $l \ge 2$ sign-shrinking + diagonal weights) and audit Sections 2–4 inequalities & asymptotic exponents with Z3 + SymPy/Sage. | 60 min / 2 GiB RAM | Gate S1.3 passes or exact bound flaw / counterexample emitted; old/new cost and exponent recorded. |
| `s1-proof-referee` | Track D: Adversarial Proof Audit & Independent Verifier | Worker 4 (Verifier) | Independently audit Section 3 (Deligne–Rapoport valuation argument, $\Gamma_1(4b^2)$ vs $\Gamma_0(4b^2)\cap\Gamma_1(b)$), Section 7 (symmetric splitting uniqueness), Section 8.1 (injectivity lemma), and replay Gates S1.1–S1.3 in clean processes with fresh seeds/keys. | 90 min / 3 GiB RAM | Signed verification receipt (`Verified` / `Refuted` / `Blocked`) per gate; same cost and proof-status fields. |

---

## Measurable Acceptance Gates & Preservation Checks

### Gate S1.1 — Exact Baseline Parity, Large-$p$ Safety & Negative Mutation Suite
- **Preservation check:** Reproduce all **6 lines** of `prime-field-formal-source/formal-results.txt` identically:
  - `p=19 r=13 dimension=3 levels through D=4 coefficient vectors=324 vanishing unmarked minima=0`
  - `p=31 r=37 dimension=2 levels through D=4 coefficient vectors=97 vanishing unmarked minima=0`
  - `p=37 r=31 dimension=3 levels through D=4 coefficient vectors=219 vanishing unmarked minima=1`
  - `p=19 modulus=3 residue classes=9 rank=3 sign pairs=841`
  - `p=31 modulus=4 residue classes=16 rank=6 sign pairs=2809`
  - `p=37 modulus=5 residue classes=25 rank=6 sign pairs=5929`
- **New exactness checks:**
  1. **Large-prime overflow check:** Run `FormalDoubler` on $p = 2^{61}-1$ and $p = 2^{127}-1$ (small $r \in \{7, 11, 13\}$, $a=3$, $D \le 4$) and verify 100% agreement between `FlintAdapter`, `PurePyReferenceAdapter`, and direct lattice enumeration.
  2. **Small-prime $p \le 2D$ check:** Run polynomial-expansion `lift(d)` with $p=7, D=4$ (where `check_formal.py`'s triangular grid fails) and confirm exact agreement with direct enumeration.
  3. **Arbitrary quadratic phase check (Section 2.3):** Test non-square $g_{ij} \in \mathbb{F}_p^\times$ with the $D=4, D=2, D=1$ parity-correction rule against direct enumeration across $\ge 20$ random phase matrices.
- **Mandatory negative (deliberate-mistake) checks (must FAIL when safeguard is disabled):**
  - Disabling the $Y$-mark causes square-root extraction failure on `p=37, r=31` (vanishing unmarked minimum).
  - Perturbing the $\mu = 1 - \varepsilon d/r$ dual-number correction (Section 9.1) breaks first-derivative agreement with direct enumeration.
- **Pass threshold:** 100% exact equality on all positive checks; 100% detection on all negative checks; zero `int64` overflow warnings.

### Gate S1.2 — End-to-End 81-Coordinate Geometric ECDLP Recovery (Zero Leakage)
- **Test matrix (fresh random $t \in [1, r-1]$ generated *outside* the solver process):**
  - At least **6 curves** spanning:
    - $r \equiv 1 \pmod 4$ (Schoof $\sqrt{-1}$ path) and $r \equiv 3 \pmod 4$ ($\mathbb{F}_r[i]$ iterative norm-$-1$ path);
    - $E[3]$ fully rational over $\mathbb{F}_p$ (e.g., $p=229, r=7$ from `Prime-field-sequential.pdf` Section 11) **and** $E[3]$ irrational over $\mathbb{F}_p$ (e.g., $p=19, r=13$; $p=31, r=37$; $p=37, r=31$), exercising the **finite étale algebra** path of Section 10.3;
    - At least one curve with $r \mid (p-1)$ (testing Section 6.2's no-$r$th-root claim) and one with $r \nmid (p-1)$.
  - At least **10 fresh random scalars $t$** per curve (total $\ge 60$ trials), executed in an isolated child process receiving only `(p, A_E, B_E, P, Q, r)`.
- **Observable intermediate invariants checked on every trial:**
  1. Periodic frames satisfy `c^\otimes` coherence and $F(x+y)\otimes F(x-y) = K(F(x), F(y))$ over $R$ (value + all 4 first derivatives).
  2. Matrix $T_o$ computed from $b_0$ alone has exact **$\operatorname{rank}(T_o) = 16$** (Section 8.2).
  3. Recovered tensor $K$ satisfies $K(b_i, b_j) = b_{i+j} \otimes b_{i-j}$ over $R$ on sampled index pairs.
  4. Stage-2 output $D_L(k)$ has exactly **32 simple zeros** ($D_L(k)=0, \nabla D_L(k) \ne 0$) over the geometric factors, and ratios $a_i = r z_i^2 / (z \cdot z) \in \mathbb{F}_p$ are constant across all geometric factors of the étale algebra (Section 10.3).
  5. Candidate recovery produces an integral vector $B_j$ with $B_j \cdot B_j = r$ and exact scalar $\hat{t}$ satisfying $[\hat{t}]P = Q$.
- **Pass threshold:** 60/60 trials recover exact $\hat{t}$ with $[\hat{t}]P = Q$ and satisfy all 5 intermediate invariants; **negative check:** feeding a non-isotropic plane or corrupted $\mu$ must fail recovery cleanly.
- **Cost receipt:** For every passing trial, record group/bit operations, polynomial terms, memory, table size, interpolation cost, and peak RSS. Apply the shared cost model to the old and candidate paths on the same instances; a later 100x claim must cite those exact numbers, not only the leading term.

### Gate S1.3 — Multi-Step Box Recursion, Tighter Residue Cutoff & Formal Bound Audit
- **Executable checks (`BoxResidue`):**
  1. Verify Section 3.2 univariate-DP residue solver finds valid weights $c_0, \ldots, c_{H_b} \in \mathbb{F}_p$ with $\sum c_j a_j(z) \equiv 1 \pmod p$ for **both** standard $H_b = \lfloor d(4b^2)^2/24\rfloor$ and optional tighter $H_b' = \lfloor d b^3/4\rfloor$ across $d \in \{2, 4\}$, $b \in \{2, 3, 4, 5\}$, and $\ge 5$ primes $p \nmid 2b$.
  2. Verify $l \ge 2$ multi-step box sign-shrinking (`expand_box`) with the single diagonal form $w_i = (M_0'/M_i)^2$ and cutoff $H = 4 m d (M_0')^2$ (Section 4.2) equals brute-force box summation on $\ge 20$ random 2D and 4D boxes (including boundary endpoints $A_i = 0$, $B_i = B$, and width-1 boxes).
  3. Check the nonintegral-mask support bound $|2 z_i| \le \sqrt{5 m d}\, M_i$ directly against enumerated half-lattice points $\mathcal{C}_\delta$.
- **SMT & Symbolic Proof Audit:**
  1. **Z3 scripts:** Encode and check every integer inequality in Section 4 (`H_b <= d b^4`, `||w|| <= 3 sqrt(d) W^{2/3}`, `||y'||^2 <= 25 d W^{4/3}`, `W' <= 6 W^{2/3}`, and `V` volume bound eq. `\eqref{Fvol}`), plus verify whether any edge case violates `p > 2 + ceil(max(2B, 216)^{1/3})`.
  2. **Explicit constant audit:** Produce a symbolic expression for the concrete exponent hidden in $O_a(1)$ of eq. `\eqref{Fcost}` at $a=81$ (tracking $b_D = \binom{D+80}{80}$, dense linear solve vs. greedy Laurent division, and $V$) so the swarm has an honest quantitative baseline for Phase 2 optimization.
  3. **Modular-form proof audit:** Independently verify every hypothesis of Section 3 (specifically the $\Gamma_1(N_0)$ determinant power $u = 12 N_0 |\mathcal{D}|$, index bound $I_0 \le N_0^2$, level-one basis $\Delta^j E_4^{3(s_0-j)}$, and Deligne–Rapoport application at $p \nmid 2b$).
- **Pass threshold:** All executable box/residue tests pass 100%, all Z3 queries return expected UNSAT (no counterexample) or pinpoint exact violating inputs, and the referee files a written audit verdict on Section 3 and eq. `\eqref{Fcost}`.
- **Boundary:** If S1 fails or the asymptotic proof is conditional, stop calling it a speedup. The swarm's next move is the decision tree below and a bounded `Refuted` or `Blocked` result, not a forced 100x claim.

---

## Decision Tree After Slice 1

- **If S1.1, S1.2, and S1.3 all pass (`Verified`):**
  - Proceed to **Slice 2 (Two Parallel Tracks):**
    - *Algorithmic Compression (Track C):* Attack the $b_D = \binom{D+80}{80}$ bottleneck via Kronecker-factorized $K_E^{\otimes 4}$ / rank-16 $K$ evaluation, greedy Laurent division, and level-2 ($a=16$) theta compression tests; benchmark against `Prime-field-sequential.pdf` and `Prime-field-quartic.pdf`.
    - *Lean 4 Formalization (Track D):* Formalize Sections 1–2 (marked doubling + dual-number square root) and Section 4 (box recursion) in Lean 4 + Mathlib4 with `Audit.lean` + `Expected.lean`/`Links.lean` + `nanoda` kernel replay, quarantining Deligne–Rapoport / theta-descent into explicit hypothesis structures.
- **If any Gate fails (`Refuted`):**
  - Run `$diagnose` to separate implementation bug from mathematical error.
  - If mathematical error is confirmed on clean independent replay: freeze minimal counterexample artifact, check whether the flaw is localized (e.g., fixable constant in Section 4 or missing condition on $p, r$) or fatal to the main $L_p[1/2, O(1)]$ claim, and publish a bounded negative result card.
- **If host dependencies remain uninstalled (`Blocked`):**
  - Report exact missing packages (`python-flint`, `pytest`, `hypothesis`, `z3-solver`, `sagemath`) and run only a zero-dependency pure-Python prototype of S1.1/S1.2 if explicitly authorized.
