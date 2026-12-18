# External Investigation Blueprint: Tooling, Methods, and Workflow for Auditing and Improving Burkett's Formal Theta-Doubling ECDLP Research

- **Date:** 2026-12-17
- **Workspace:** `/home/majorplayer/Projects/owf-curve-research`
- **Pinned target snapshot:** `DavidBurkett/clanker-vs-the-curve` commit `0b7fffa1c49b961a9c1b328b8a5c92d3425865b440ce9e628eafc12ed1e8726b` (cloned read-only at `/home/majorplayer/Projects/owf-curve-research/artifacts/clanker-vs-the-curve-upstream`)
- **Primary focus:** `Prime-field-formal.pdf` and `prime-field-formal-source/` (`formal.tex`, `check_formal.py`, `FORMAL.md`, `formal-results.txt`), contextualized against the 11 companion PDFs in the repository and `kzoacn/math` (`2497f9b3a12b89fcedf0568245486fd770fc0ed3`)
- **Overall readiness disposition:** **Launch-ready, verification-first.** The core exact stack is installed in `/home/majorplayer/Projects/owf-curve-setup` (`python-flint`, `numpy`, `pytest`, `hypothesis`, `z3-solver`, `sympy`, `mpmath`, `hyperfine`, `cvc5`, and Lean 4.37.0). Mathlib4 and the second-kernel tools remain deferred until the self-contained algebraic slice survives. Execution is ready to begin; the swarm must still validate the full 81-coordinate pipeline and audit whether `formal.tex`'s asymptotic and modular-form proofs survive.
- **Swarm objective:** Verify or refute Burkett's pinned claim, reproduce the six upstream baseline lines, and demonstrate a mathematically sound **100x reduction in total concrete work on an identical, specified instance** where possible. The long-range "zero bit" target means **zero unaccounted bits**, not zero operations, and a practical 256-bit break remains a separate claim.

---

## Decision Brief

### Recommendation
Equip the upcoming OpenWelfare curve-research swarm with a **layered, exact-arithmetic + modular-formalization toolchain** organized around five orthogonal tracks:
1. **Exact Finite-Field & Polynomial Engine:** Replace `check_formal.py`'s overflow-prone `numpy.int64` arithmetic with **FLINT** (`flintlib/flint` via `python-flint` for rapid experimentation, and C/C++ + **FFLAS-FFPACK** where dense $\mathbb{F}_p$ linear algebra dominates) so every experiment is exact over arbitrary primes $p$ and natively supports multivariate polynomial/Laurent arithmetic (`nmod_mpoly`/`fmpz_mod_mpoly`) and square-zero dual-number rings $R = \mathbb{F}_p \oplus \bigoplus_{i=1}^4 \mathbb{F}_p \varepsilon_i$.
2. **Arithmetic-Geometry Oracle:** Use **SageMath** (with **fplll** for lattice checks and **msolve**/**Singular** for Gröbner/étale-algebra checks) as an independent mathematical oracle for $E/\mathbb{F}_p$, division polynomials, $E[3]$ torsion/étale algebras, modular-form cusp valuations ($\Gamma_1(4b^2)$ and $\Gamma_0(4b^2)\cap\Gamma_1(b)$), and level-2 vs. level-3 dimension-4 theta comparisons inspired by **Pierrick-Dartois/Theta_dim4**.
3. **Formal Verification & Automated Refutation:** Adopt **Lean 4 + Mathlib4** using the multi-kernel audit pattern observed in `kzoacn/math` (`Audit.lean` axiom collection + independent `Expected.lean`/`Links.lean` specification binding + `lean4export` + **Nanoda** / `lean4checker`), targeting the *self-contained algebraic core* first while explicitly quarantining deep arithmetic-geometry axioms (Deligne–Rapoport, cube theorem, projective normality). Pair this with **Z3** for Section 4 integer-inequality/exponent audits and **cvc5** (`theory/ff`) for bounded finite-field counterexample search.
4. **Reproducible Testing & Benchmarking:** Combine **pytest + Hypothesis** (property-based fuzzing over edge-case curves), **deliberate-mistake negative tests** (modeled on `kzoacn/math`'s `experiments/ec-dlog-sqrt12/`), and **hyperfine + deterministic resource wrappers** (`watch.py` pattern with SHA-256 manifests and single-thread pinning).
5. **Swarm Governance:** Enforce a falsification-first custom [`AGENTS.draft.md`](../AGENTS.draft.md) that strictly separates *established mathematics* from *unverified AI-draft claims*, requires an independent verifier for every claim, and tracks progress by verified falsifications, proofs, or constant-factor improvements rather than prose volume.

### Decisive Rationale
- `[observed]` `Prime-field-formal.pdf` (`formal.tex`, 1,659 lines) proposes an unconditional deterministic $L_p[1/2, O(1)]$ ECDLP algorithm entirely in characteristic $p$, eliminating complex lifts, auxiliary primes, and intermediate-variety equations. However, its bundled `check_formal.py` (337 lines) only checks a tiny $a=3$ single-curve proxy ($p \in \{19, 31, 37\}$, $D \le 4$, 1 derivative) and one-step 2D residue/sign-shrinking ($b \in \{3, 4, 5\}$).
- `[observed]` The repository's companion geometric checks described in `Prime-field-sequential.pdf` Section 11 ($p \in \{229..823\}$, 96 planes, 81 coordinates) are **not present as executable code** in the pinned commit. None of the 12 PDFs have been peer-reviewed or formally verified.
- `[observed]` Even before touching asymptotic constants, `check_formal.py` exhibits three concrete engineering/mathematical limits: (a) `numpy.int64` matrix products silently overflow for $p \gtrsim 2^{25}$, (b) triangular-grid interpolation for `lift(d)` fails when $2d \ge p$, and (c) dense degree-raising $\mathcal{K}_D$ at $a=81$ has $b_D = \binom{D+80}{80} = O(D^{80})$ coordinates—making naive dense execution completely impractical even at $D=2$ ($b_2=3{,}321$, $b_2^2 \approx 1.1\times 10^7$) or $D=4$ ($b_4 \approx 1.93\times 10^6$).
- `[observed]` The local host (`Arch Linux`, 8 cores, 7.7 GiB RAM, Python 3.14.10, GCC 16.2.1, `gmp`, `mpfr`) has the core exact stack in `/home/majorplayer/Projects/owf-curve-setup` (`python-flint`, `numpy`, `pytest`, `hypothesis`, `z3-solver`, `sympy`, `mpmath`, `hyperfine`, `cvc5`, and Lean 4.37.0). SageMath, Mathlib4, and second-kernel tools are deferred and remain explicit task blockers where needed.

### First Useful Slice
Every track uses the same frozen baseline, report fields, and `Verified` /
`Supported, not verified` / `Refuted` / `Blocked` statuses defined in
[`AGENTS.draft.md`](../AGENTS.draft.md). Do not call an asymptotic constant
improvement a practical 256-bit improvement, and do not report a 100x result
without the old vs. new concrete operation counts, memory, parameters, and
instance size.
Build and independently verify **Slice 1: Exact End-to-End Micro-Pipeline & Proof-Audit Gate** (see [`first-slice-plan.md`](first-slice-plan.md)):
1. Port `check_formal.py` to exact arbitrary-precision arithmetic (`python-flint` or pure-Python exact baseline if offline), add mutation/negative tests, and reproduce all 6 assertions in `formal-results.txt`.
2. Implement the *missing* end-to-end 3-stage geometric pipeline ($E^4 \to A_{\langle v\rangle} \to D_L(Z) \to B_j \to t$) with $a=81, c=4$ derivatives and deterministic $E[3]$ étale-algebra arithmetic (Sections 6–10) via direct summation on small primes ($p \in \{19, 31, 37, 229\}$) to independently verify the geometric reduction and recover $t$ without leaking $t$ to the solver.
3. Implement multi-step ($l \ge 2$) box sign-shrinking + diagonal weighting (Section 4) and run a Z3 + symbolic audit of every exponent and inequality in Sections 2–4 (`Fcost`, `Fvol`, `H_b`).

### Blockers and Gaps
- **Missing local `/tmp/clanker-curve.1Sv3Q4/repo`:** `[observed]` That path did not exist; research anchored on the user-confirmed clone at `/home/majorplayer/Projects/owf-curve-research/artifacts/clanker-vs-the-curve-upstream` (`0b7fffa1`).
- **Math/verification stack status:** `[observed]` `/home/majorplayer/Projects/owf-curve-setup` now provides `python-flint`, `numpy`, `pytest`, `hypothesis`, `z3-solver`, `sympy`, `mpmath`, `hyperfine`, `cvc5`, and Lean 4.37.0. SageMath, Mathlib4, `lean4export`/`nanoda_lib`, and finite-field `cvc5` support remain deferred; record them as explicit blockers when a task needs them rather than retrying installation silently.
- **Missing `github-code-search` skill and `gh` CLI:** `[observed]` Neither is installed locally. Fallback used direct GitHub REST API (`api.github.com`), `git ls-remote`, and `raw.githubusercontent.com`; unauthenticated API rate limits briefly throttled two directory listings, resolved via `git ls-remote` and direct raw-file fetches.
- **No local browser for HTML rendering check:** `[observed]` Visual rendering of `external-investigation-outline.html` could not be verified in a headless/GUI browser; static HTML/CSS structure was verified directly.

### Companion Deliverables
- **Standalone HTML Decision Outline:** [`external-investigation-outline.html`](external-investigation-outline.html)
- **Recommended Tool, Library & Skill Matrix:** [`tool-skill-matrix.md`](tool-skill-matrix.md)
- **First-Slice Plan with Measurable Checks:** [`first-slice-plan.md`](first-slice-plan.md)
- **Draft Custom Swarm `AGENTS.md`:** [`../AGENTS.draft.md`](../AGENTS.draft.md)

---

## 1. Objective and Scope

### Desired Behavior
Enable a multi-agent OpenWelfare cryptography research swarm to **rigorously audit, verify or refute, and—if mathematically sound—algorithmically improve** David Burkett's proposed ECDLP research in `clanker-vs-the-curve`, centered on `Prime-field-formal.pdf`.

Concretely, the swarm must be able to:
1. **Verify or refute** every mathematical lemma and asymptotic bound in `Prime-field-formal.pdf` (Sections 1–10) and its dependencies in `Prime-field-sequential.pdf`.
2. **Execute exact end-to-end tests** across all stages (periodic frames, dual-number derivatives, multi-step box sign-shrinking, simultaneous residue weights, $E^4 \to A_{\langle v\rangle} \to D_L$ trace, rank-16 Riemann addition tensor, $E[3]$ finite étale algebra, and lattice vector recovery) without silent overflow or oracle leakage of $t$.
3. **Compress practical and asymptotic costs**—specifically investigating the $b_D = \binom{D+80}{80}$ monomial explosion, greedy top-$Y$ Laurent division vs. dense linear algebra, level-2 (16-coord) vs. level-3 (81-coord) theta representations, tighter residue cutoffs ($H_b = \lfloor d b^3/4\rfloor$), and cross-pollination with the companion approaches (`Prime-field-quartic.pdf`, `Prime-field-moments.pdf`, `Prime-field-poles.pdf`, `Prime-field-kernels.pdf`).
4. **Produce machine-checkable proof artifacts** (Lean 4 with independent kernel replay, plus SMT receipts) and reproducible benchmark/test manifests.
5. **Report the real target:** a verified total-cost reduction (initially 100x against the pinned baseline) and an explicit cost curve/crossover versus Pollard's rho, while keeping the asymptotic constant, concrete cost, structured-curve applicability, and practical 256-bit status separate.

### Local Baseline & Evidence Inventory (`clanker-vs-the-curve`, commit `0b7fffa1`)
`[observed]` The pinned repository contains **12 PDFs** (all dated 16–17 Dec 2026) and **1 source directory** (`prime-field-formal-source/`):

| Artifact | Pages / Lines | Core Proposed Mechanism | Claimed Bound | Verification Status in Repo |
| --- | ---: | --- | --- | --- |
| `Prime-field-formal.pdf` + `prime-field-formal-source/` | 20 pp / 1,659 TeX + 337 Py | Exact char-$p$ formal theta doubling over dual-number ring $R$, marked Laurent variable $Y$, finite-field simultaneous residue weights, 3 one-index 81-coord sums | Deterministic $L_p[1/2, O(1)]$ (no GRH; unspecified constant) | **Unverified draft.** `check_formal.py` checks $a=3$ proxy ($p\in\{19,31,37\}$, $D\le 4$) & 1-step 2D residues only. |
| `Prime-field-sequential.pdf` | 39 pp | Same geometric 2-stage $E^4 \to A_{\langle v\rangle} \to D_L$ reduction, evaluated via Zhang's Gaussian interval algorithm | Deterministic $L_p[1/2, 2]$ (no GRH) | **Unverified draft.** Section 11 describes checks on $p\in\{229..823\}$ (96 planes); **no scripts included**. |
| `Elliptic-curve-discrete-logarithms.pdf` | 137 pp | Real lift + shared square roots + Frobenius blocks | Candidate $L_q[1/2, 9]$ (general) / $\sqrt{12}$ match | **Unverified draft.** No scripts included. |
| `Prime-field-quartic.pdf` | 20 pp | 4 elliptic nets, degree-4 Taylor part recovers orthogonal basis $B$ | Expected $L_p[1/2, \sqrt{8}]$ | **Unverified draft.** |
| `Prime-field-moments.pdf` | 14 pp | Open reduction: histogram/moments of 1 quadratic in a box $\Rightarrow$ ECDLP | Conditional $2^{O(\sqrt{\log p})}$ | **Open problem / conditional reduction.** |
| `Prime-field-products.pdf`, `Prime-field-trace.pdf`, `Prime-field-kernels.pdf`, `Prime-field-poles.pdf`, `Prime-field-cusps.pdf`, `Prime-field-characters.pdf`, `Powers-of-two-descent.pdf` | 8–18 pp each | Auxiliary reductions, degree lower bounds, singular curves, diagonal-pole sums, sparse binary $L[1/3]$ | Various conditional / partial / negative bounds | **Unverified drafts.** Useful for ruling out dead ends (e.g., `Prime-field-characters.pdf` degree lower bound $r/2 + O(\sqrt{r})$) and exploring hybrid optimizations. |

### Established Mathematics vs. Speculative / Unverified Claims
To prevent the swarm from treating draft assertions as settled facts, every ingredient in `Prime-field-formal.pdf` is classified explicitly:

- **Established techniques (`[source]` peer-reviewed literature & standard theory):**
  - Theorem of the cube, rigidified symmetric line bundles, Mumford theta groups, and symmetric splittings for odd-order isotropic subgroups (van der Geer & Moonen, *Abelian Varieties* Ch. II, VIII, IX).
  - Projective normality of $\mathcal{L}^3$ on abelian varieties (Caucci 2020, *Algebra & Number Theory* 14, Cor. 1.2) and algebraic Riemann theta relations / affine lifts (Lubicz & Robert, ePrint 2014/493).
  - Deterministic point counting on $E/\mathbb{F}_p$ (Schoof 1995) and deterministic square roots for fixed radicands (Schoof 1985).
  - Minkowski's theorem / orthogonal unimodular lattice basis in $\mathbb{Z}^4$ for norm-$r$ Lipschitz quaternion right ideals ($B^\top B = r I_4$).
  - Deligne–Rapoport minimum-valuation invariance for modular forms at primes $p \nmid N_0$ (as cited via Zywina Prop. 4.4).
  - Finite-field exact linear algebra, multivariate polynomial arithmetic, Gröbner bases, and Lean 4 multi-kernel proof checking.
- **Speculative / unverified claims (`[source]` Dec 2026 AI-generated preprints awaiting independent review):**
  - **All general classical $L_p[1/2, c]$ ECDLP claims**—both Zhang's `kzoacn/math` (`ec-dlog-sqrt12-v1`, `ec-dlog-lean-v1`) and Burkett's `clanker-vs-the-curve` (`Prime-field-formal.pdf`, `Prime-field-sequential.pdf`, `Prime-field-quartic.pdf`). Even `kzoacn/math`'s Lean-checked theorem (`ECSolve.single_tape`) explicitly warns that *no part of the work has been both checked and understood by a human*, leaving specification faithfulness and any subtle encoding mismatch open to audit.
  - Burkett's specific **characteristic-$p$ simultaneous residue identity** (`formal.tex` Section 3, eq. `\eqref{Fweights}` and tighter $\lfloor d b^3/4\rfloor$ variant) and its **single-diagonal-weight short-box volume bound** (Section 4, eqs. `\eqref{Fnorm}`, `\eqref{Fvol}`)—proved only in the unreviewed draft and tested only for $d=2, b\in\{3,4,5\}, l=1$.
  - Burkett's **two-stage intermediate fourfold trace & gradient extraction** (Sections 6–10) combined with **marked formal doubling** (Section 2) at $a=81, c=4$—untested end-to-end in code and unformalized.
  - Whether any variant of formal doubling can achieve a *practical* or competitive constant $c$ (e.g., $\le 2$) rather than $c \gg 100$ caused by $b_D = \binom{D+80}{80}$.

### Hard Constraints & Non-Goals
- **Hard constraints:** Research-only right now; do not modify the upstream clone or start the swarm; keep all work local and within the host's 8-CPU / 7.7 GiB RAM envelope; never leak the secret scalar $t$ into solver routines during tests; never publish secrets or unverified claims as breaks of production cryptography (e.g., secp256k1).
- **Non-goals:** Do not build a production secp256k1 solver before the mathematical proof and small-prime end-to-end correctness are verified; do not fork or vendor entire CAS frameworks.

---

## 2. Decisions and Alternatives

### Decision 1: Exact Arithmetic & Polynomial/Linear-Algebra Engine
- **Recommended:** **FLINT** (`flintlib/flint`) via **`python-flint`** for swarm experimentation + C/C++ with **FFLAS-FFPACK** for hot-path dense $\mathbb{F}_p$ linear algebra (`inner_inverse`, Section 3 residue bases).
- **Alternatives considered:**
  1. *Keep NumPy (`int64`) from `check_formal.py` (Baseline):* **Rejected.** `[observed]` `check_formal.py` uses `np.int64` for `A @ G % p` and `termwise(U,V) @ tensor.T % p`. Any prime $p \gtrsim 2^{25}$ with vector length $\ge 64$ risks silent 64-bit integer overflow before `% p`. Also lacks sparse/dense multivariate polynomial exact division.
  2. *Pure Python `int` + SymPy:* **Retained only as zero-dependency fallback / differential oracle.** Correct for arbitrary $p$, but $100\times\text{–}1000\times$ slower for multivariate polynomial multiplication and matrix elimination.
  3. *Oscar.jl / Nemo.jl (Julia):* **Viable secondary option.** Wraps FLINT + Singular cleanly with low overhead, but adds a second runtime alongside Python/Sage and has higher memory footprint during JIT precompilation on a 7.7 GiB host.
- **Reversal trigger:** If `python-flint` wheels fail to build on Python 3.14.10 (note Arch's bleeding-edge Python 3.14!), use a pinned Python 3.12 virtualenv (`uv`/`pyenv`) or direct C++ bindings against system `libflint`.

### Decision 2: Arithmetic-Geometry & Modular-Forms Oracle
- **Recommended:** **SageMath** (`sagemath/sage`) as the authoritative CAS oracle for elliptic curves, division polynomials, modular forms on $\Gamma_1(4b^2)$ and $\Gamma_0(4b^2)\cap\Gamma_1(b)$, quaternion algebras, and dimension-4 theta comparisons (`Theta_dim4`), complemented by **fplll** (lattice checks) and **msolve** (Gröbner/étale-algebra verification).
- **Alternatives considered:**
  1. *Magma:* Strongest built-in abelian-variety/modular-forms routines, but proprietary and unavailable locally. **Rejected.**
  2. *PARI/GP alone:* Fast for elliptic curves and modular forms, but weak for multivariate ideals, finite étale algebras, and dimension-4 theta structures. **Rejected as sole oracle.**
- **Reversal trigger:** If installing full SageMath exceeds disk/time budget on the 7.7 GiB VM, run a minimal container or use **PARI/GP + FLINT + msolve** for lightweight checks while reserving SageMath for a dedicated worker node.

### Decision 3: Formal Verification Strategy
- **Recommended:** **Modular Lean 4 + Mathlib4** using `kzoacn/math`'s **independent specification + multi-kernel export pipeline** (`Audit.lean` + `Expected.lean`/`Links.lean` + `lean4export` + `nanoda_lib` / `lean4checker`), paired with **Z3** (integer bounds) and **cvc5** (`theory/ff` finite-field counterexample search).
- **Alternatives considered:**
  1. *Full end-to-end Lean 4 formalization including Deligne–Rapoport & Mumford theta descent from scratch:* **Rejected for Phase 1.** `[observed]` Mathlib4 (`d5740e5b`) has `Weierstrass.lean`, `DivisionPolynomial`, `DualNumber.lean`, `Quaternion.lean`, and basic `ModularForms`, but lacks Deligne–Rapoport VII Cor. 3.12 and abelian-variety theta-group descent. Attempting those first would stall the swarm for months without testing whether Burkett's core recurrence or bounds even hold.
  2. *Informal paper review only (no machine checking):* **Rejected.** `[source]` Both Burkett's and Zhang's drafts are AI-generated; subtle quantifier, exponent, or boundary-case errors are notoriously easy to miss in human-only skim review.
- **Reversal trigger:** If an early mathematical refutation invalidates Section 3 or Section 4, pivot Lean effort to formalizing the **counterexample / obstruction theorem** instead.

### Decision 4: Attacking the $a=81$ Monomial Explosion in $\mathcal{K}_D$
- **Recommended:** Treat dense $\mathcal{K}_D$ (`formal.tex` Section 2.1) as a **proof-of-concept upper bound only**, and open a dedicated algorithmic track testing three structured replacements:
  1. **Factorized operator evaluation (established algebra, unverified fit):** On $X_0 = E^4$, $K = K_E^{\otimes 4}$ factors across 4 elliptic curves; on $A$, $K(c,d)_{k+l,k-l} = (T_c G T_d^\top)_{k,l}$ has rank 16. Evaluate $\mathcal{K}_D$ via Kronecker/low-rank tensor contractions and greedy top-$Y$ Laurent division (generalizing `check_formal.py` lines 224–228) rather than dense $b_D^2 \times b_{2D}^2$ matrices or $V^\omega$ linear solves.
  2. **Coordinate-dimension reduction (speculative lead):** Investigate whether Stage 1 / Stage 2 can operate in **level-2 theta coordinates** ($2^4 = 16$ coordinates, as in `Pierrick-Dartois/Theta_dim4`, plus Hadamard transforms) or a Kummer-like quotient with $a=16$ instead of $a=81$, which would reduce the degree-$D$ polynomial exponent by $\sim 5\times$.
  3. **Hybrid summation comparison:** Benchmark formal doubling directly against `Prime-field-sequential.pdf` (Gaussian/real lift, claimed $c=2$) and `Prime-field-quartic.pdf` (claimed $c=\sqrt{8}$) on identical small-prime instances to determine whether characteristic-$p$ formal doubling can ever beat real-lift summation in constant factor.

---

## 3. Proposed Design (Swarm Research & Verification Architecture)

Using the `codebase-design` vocabulary (**Module**, **Interface**, **Implementation**, **Seam**, **Adapter**), the swarm's research codebase should be organized into **six deep Modules** behind small, exact Interfaces so workers on different tracks can evolve Implementations without breaking verification or leaking secret scalars.

```text
+-----------------------------------------------------------------------------+
|  Swarm Verification & Benchmark Harness (Module 6: ExperimentRunner)        |
|  Interface: run_suite(config, manifest) -> VerificationReceipt (SHA-256)    |
+-------------------+-------------------------+-------------------------------+
                    |                         |
        +-----------v-----------+   +---------v------------------+
        | Module 1: ExactRing   |   | Module 5: ProofAudit       |
        | Interface:            |   | Interface:                 |
        |  Fp, DualRing(p, c),  |   |  check_lean_axioms(),      |
        |  MPoly/Laurent,       |   |  export_and_replay_nanoda()|
        |  inner_inverse(A)     |   |  check_smt_bounds()        |
        | Seam -> Adapters:     |   +----------------------------+
        |  FLINT | Sage | PyInt |
        +-----------+-----------+
                    |
    +---------------+-------------------+---------------------+
    |                                   |                     |
+---v------------------------+  +-------v------------------+  +---v-----------------------+
| Module 2: FormalDoubler    |  | Module 3: BoxResidue     |  | Module 4: CurveGeometry   |
| Interface:                 |  | Interface:               |  | Interface:                |
|  build_table(K_op, masks,  |  |  solve_residue_weights(  |  |  coherent_frames(E,P,Q),  |
|    weights, forms, H)      |  |    d, b, p, cutoff),     |  |  stage1_line_sum(E4),     |
|  -> MarkedLaurentTable     |  |  expand_box(intervals,   |  |  recover_tensor_K(b0),    |
| Seam -> Adapters:          |  |    p, steps) -> BoxTerms |  |  stage2_plane_sum(A, K),  |
|  DenseK | FactorizedK      |  +--------------------------+  |  extract_t(DL, dDL, P, Q) |
+----------------------------+                                |  (t NEVER passed in!)     |
                                                              +---------------------------+
```

### Module Responsibilities, Interfaces, and Invariants
1. **`ExactRing` (Proposed; replaces `check_formal.py` NumPy helpers):**
   - **Interface:** Exact arithmetic over $\mathbb{F}_p$, square-zero dual rings $R = \mathbb{F}_p \oplus \bigoplus_{i=1}^c \mathbb{F}_p \varepsilon_i$ ($I^2 = 0$), shifted multivariate Laurent polynomials over $R$, and exact `inner_inverse(A) -> (G, rank)` verifying $A G A = A \pmod p$.
   - **Seam:** Swappable **Adapters** (`FlintAdapter`, `SageAdapter`, `PurePyReferenceAdapter`). Two genuine runtime variants justify this Seam: fast FLINT/C execution vs. independent differential verification.
   - **Invariant:** Zero silent integer overflow for arbitrary bit-length $p$; every division checks unit status in the residue field $\mathbb{F}_p$.
2. **`FormalDoubler` (Proposed; generalizes `check_formal.py:check`):**
   - **Interface:** `build_table(K_op, init_minima, weights, quad_forms, lin_forms, H) -> MarkedLaurentTable`.
   - **Seam:** `K_op` accepts either `DensePolynomialLift` (Section 2.1 exact polynomial expansion, valid even for $p \le D$, fixing `check_formal.py`'s singular grid interpolation) or `FactorizedTensorLift` (Track C optimization).
   - **Invariants:** Preserves $Y$-marking until *after* dual-number square-root extraction; validates `(A ⊗ out + out ⊗ A) == V` at every order $j$; supports arbitrary quadratic phases (Section 2.3 optional rule) with explicit parity corrections.
3. **`BoxResidue` (Proposed; generalizes `check_formal.py:check_residues`):**
   - **Interface:** `solve_residue_weights(d, b, p, cutoff_mode) -> coeffs` (supports both standard $H_b = \lfloor d(4b^2)^2/24\rfloor$ and optional $\lfloor d b^3/4\rfloor$ via univariate polynomial DP + basis reduction, Section 3.2) and `expand_box(intervals, p) -> list[WeightedQuadraticTerm]` (full $l$-step recursion + single diagonal weight $w_i = (M_0'/M_i)^2$, Section 4).
   - **Invariant:** Deterministic execution in $(b+d+\log p)^{O(1)}$; verifies $\sum c_j a_j(z) \equiv 1 \pmod p$ across all $b^d$ classes for small $b,d$ and verifies exact box-indicator equality against brute force on test boxes.
4. **`CurveGeometry` (Proposed; missing from `clanker-vs-the-curve` code):**
   - **Interface:** Takes `(p, A_E, B_E, P, Q, r)` (**never `t`**) and executes: Lipschitz quaternion plane setup ($r \equiv 1,3 \pmod 4$), deterministic periodic frames `c^\otimes(vP), c^\otimes(wP), c^\otimes((v+w)P)` over $R$ (Sections 6.2 & 9.1), Stage 1 sums $b_0(Z), b_1(Z)$, rank-16 Riemann tensor recovery $K$ (Section 8.2) via finite étale algebra over $\mathbb{F}_p$ (Section 10.3), Stage 2 sum $D_L(Z)$, and simple-zero gradient extraction of $B_j$ and candidate $t$ verified solely by $[t]P = Q$.
   - **Seam:** Summation backend (`DirectEnumerationOracle` for fast small-$p$ geometric verification vs. `FormalDoubler` for end-to-end integration).
5. **`ProofAudit` (Proposed; adapted from `kzoacn/math`):**
   - **Interface:** Runs Lean 4 build + `Audit.lean` (`collectAxioms` allowlist `{propext, Classical.choice, Quot.sound}`), `Expected.lean`/`Links.lean` export + `nanoda` kernel replay, plus Z3/cvc5 bound/counterexample scripts.
6. **`ExperimentRunner` (Proposed):**
   - **Interface:** Deterministic subprocess runner (pinned env `OMP_NUM_THREADS=1`, memory/time caps, git SHA + SHA-256 input/output manifests, positive + negative mutation suites). Each result record must include proof status, operation model, curve/prime size, parameters, total bit operations, peak memory, table size, asymptotic vs. concrete vs. structured-curve scope, and the Pollard-rho crossover.

---

## 4. Comparable Implementations

Every external comparable below was directly inspected from pinned upstream commits on 2026-12-17.

| Target Behavior | Comparable Repo & Pinned Path | Observed Mechanism | Contract Differences & Adaptation Needed | License & Dependencies | Required Local Validation |
| --- | --- | --- | --- | --- | --- |
| **Formal ECDLP proof auditing & independent kernel replay** | [`kzoacn/math`](https://github.com/kzoacn/math/tree/2497f9b3a12b89fcedf0568245486fd770fc0ed3) (`2497f9b3`): `lean/ec-dlog-lean/certified/Audit.lean`, `checks/Expected.lean`, `checks/Links.lean`, `checks/check-kernels.sh`, `checks/watch.py` | `[observed]` Collects transitive axioms across all local modules via `Lean.collectAxioms`, binds independently written theorem types (`Expected.lean`) to proofs (`Links.lean`), exports NDJSON via [`leanprover/lean4export`](https://github.com/leanprover/lean4export) (`12581a6b`), and replays in [`ammkrn/nanoda_lib`](https://github.com/ammkrn/nanoda_lib/tree/7aa17cf6d5aca6a298db935f5a317076db2d1e25) (`7aa17cf6`) and `con-leche` with SHA-256 manifests and RSS/time caps. | `[observed]` `kzoacn/math` formalizes a *different* $L_q[1/2, c]$ Turing-machine algorithm (`ECSolve.single_tape`) with existential $c$, while its $\sqrt{12}$ Lean modules (`lean/ec-dlog-sqrt12/`) are conditional. **Adapt:** Reuse the `Audit.lean` + `Expected.lean`/`Links.lean` + `nanoda` + `watch.py` harness verbatim for our Lean modules. **Avoid:** Assuming Lean acceptance guarantees specification faithfulness without human review. | MIT (code) / CC-BY-4.0 (preprints); Apache-2.0 (`lean4export`, `nanoda_lib`, [`lean4checker`](https://github.com/leanprover/lean4checker/tree/91a7f0e8e9dffe927089f5a6edcfeeb8a0e07709)) | Run `Audit.lean` on a dummy theorem + intentionally inject a custom axiom/`sorry` to confirm the gate rejects it. |
| **Negative / mutation finite checks for ECDLP sub-claims** | [`kzoacn/math`](https://github.com/kzoacn/math/tree/2497f9b3a12b89fcedf0568245486fd770fc0ed3/experiments/ec-dlog-sqrt12) (`2497f9b3`): `experiments/ec-dlog-sqrt12/` (`check_lift.py`, `check_locality.py`, `check_gaussian.py`) | `[observed]` Isolates 7 mathematical stages into standalone scripts; `check_locality.py` spawns 144 isolated child processes receiving only node data; deliberately tests wrong operation order (e.g., 124/126 cases fail if inverse precedes truncation). | `[observed]` Tests Zhang's Tate-parameter/CRT lifting, not Burkett's char-$p$ formal doubling. **Adapt:** Apply the isolated-process and deliberate-mistake methodology to Burkett's $Y$-mark removal, frame-scale perturbation $\mu$, and $t$-isolation. | MIT; Python 3.10+ stdlib (`mpmath` for Gaussian tests) | Verify negative tests *fail* when the safeguard ($Y$-mark, $\mu$ scale correction, isotropic plane) is deliberately broken. |
| **Exact finite-field multivariate polynomials, matrices, dual rings & theta functions** | [`flintlib/flint`](https://github.com/flintlib/flint/tree/47cfcea9a83321df209941d24016b7aef43c7440) (`47cfcea9`): `src/nmod_mpoly.h`, `src/fmpz_mod_mpoly.h`, `src/nmod_mat.h`, `src/fmpz_mod_mat.h`, `src/gr.h`, `src/acb_theta.h`; [`flintlib/python-flint`](https://github.com/flintlib/python-flint/tree/d097b685be3896eee0b3d325ea789106462d3479) (`d097b685`): `src/flint/types/nmod_mpoly.pyx` | `[observed]` Provides arbitrary-precision `fmpz_mod_mpoly` (Johnson/dense multiplication, Monagan–Pearce exact `divides`/`divrem`), BLAS-backed `nmod_mat_mul_blas`, generic ring framework `gr` (`gr_ctx_init_gr_poly_quotient`), and `acb_theta` for high-precision complex theta checks. | `[observed]` FLINT polynomials have nonnegative exponents (not Laurent) and no built-in multi-variable square-zero ring $R$ in `python-flint`. **Adapt:** Wrap `fmpz_mod_mpoly` with an explicit exponent-shift vector for Laurent tables, and represent $R = \mathbb{F}_p \oplus \bigoplus_{i=1}^c \mathbb{F}_p \varepsilon_i$ as a $(c+1)$-tuple of polynomials with rule $(a_0, \vec{a})(b_0, \vec{b}) = (a_0 b_0, a_0\vec{b} + b_0\vec{a})$. | LGPL-3.0 (FLINT), MIT (`python-flint`); GMP, MPFR | Differential-test FLINT adapter against pure-Python exact arithmetic on $p \in \{19, 37, 2^{61}-1, 2^{127}-1\}$. |
| **High-speed exact dense $\mathbb{F}_p$ linear algebra** | [`linbox-team/fflas-ffpack`](https://github.com/linbox-team/fflas-ffpack/tree/06aec3f8d69e95effcaae8ceb75be41c50623804) (`06aec3f8`): `fflas-ffpack/ffpack/ffpack_echelonforms.inl`, `ffpack_pluq.inl`, `ffpack_rankprofiles.inl` | `[observed]` Cache-oblivious BLAS-backed exact column/row echelon forms and PLUQ factorizations with parallel `pColumnEchelonForm` over word-size prime fields. | `[observed]` Limited to word-size primes ($\lesssim 2^{26}$ for double-precision BLAS; multi-word via RNS/LinBox). **Adapt:** Use for Section 3 residue-weight solves and small/medium-$p$ experiments where $p$ fits BLAS bounds; fall back to FLINT `fmpz_mod_mat` for large primes. | LGPL-2.1; OpenBLAS/BLIS, Givaro | Cross-check `inner_inverse` rank and $A G A = A \pmod p$ against FLINT on random rank-deficient matrices (including rank-16 $T_o$). |
| **Dimension-4 theta arithmetic on abelian fourfolds** | [`Pierrick-Dartois/Theta_dim4`](https://github.com/Pierrick-Dartois/Theta_dim4/tree/4770b24a61e6aa15da4cac1b9d82fd7b9a05f459) (`4770b24a`): `Theta_dim4_sage/pkg/theta_structures/Theta_dim4.py`; [`ThetaIsogenies/two-isogenies`](https://github.com/ThetaIsogenies/two-isogenies/tree/0ea5020effabde4bdc5e6f425ba5b94209f0e58b) (`0ea5020e`) | `[observed]` Implements 16-coordinate level-2 theta structures in dimension 4 (`ThetaStructureDim4`), Hadamard dual transforms, 2-torsion actions `act_point(I,J)`, and fast `double` / `double_iter` in SageMath and C (plus Rust in `two-isogenies`). | `[observed]` Uses **level-2** theta coordinates ($2^4=16$, requires nonzero theta-null points) whereas Burkett uses **level-3** product coordinates ($3^4=81$, odd level $3$ avoids 2-torsion singularities and uses rank-16 $T_o G T_o = T_o$). **Adapt:** Use as a structural template to test whether Burkett's Stage 2 can be compressed from 81 to 16 coordinates (Track C), and reuse the Sage+C dual-implementation verification style. | Apache-2.0 (`Theta_dim4`), MIT (`two-isogenies`); SageMath / GCC / Rust | Test projective equivalence and scalar coherence on a single 4-fold $A_{\langle v\rangle}$ before trusting any level-2 compression. |
| **Gröbner bases & finite étale algebra computation** | [`algebraic-solving/msolve`](https://github.com/algebraic-solving/msolve/tree/3dd0868d41beb86658aed4801d62a210fd092b14) (`3dd0868d`): `src/msolve/msolve.h`, `src/neogb/`, `src/fglm/`; [`Singular/Singular`](https://github.com/Singular/Singular) | `[observed]` Multi-threaded C implementation of F4/FGLM Gröbner basis computation and zero-dimensional parameterization over $\mathbb{F}_p$ and $\mathbb{Q}$. | `[observed]` `msolve` expects polynomial system files / C struct inputs over primes $p < 2^{31}$ (`nmod_param`). **Adapt:** Use to verify ideal relations on $E[3]$ étale algebras (Section 10.3), explore low-degree syzygies on $A_{\langle v\rangle}$, and check whether $\mathcal{K}_D$ admits algebraic compression. | GPL-2.0 (`msolve`); FLINT, GMP | Confirm `msolve` output reproduces exact $E[3]$ splitting degrees and matches SageMath on $p \in \{19, 31, 37, 229\}$. |
| **Finite-field SMT & integer-bound verification** | [`cvc5/cvc5`](https://github.com/cvc5/cvc5/tree/bfb3997b019fa8c69423a18e9d87b0ad8a078c8e) (`bfb3997b`): `src/theory/ff/` (`sub_theory.cpp`, `gb.cpp`, `multi_roots.cpp`); [`Z3Prover/z3`](https://github.com/Z3Prover/z3) | `[observed]` `cvc5`'s `theory/ff` implements CAV 2023 finite-field satisfiability via CoCoA Gröbner bases + root finding; Z3 provides QF_NIA/QF_LIA arithmetic solvers. | `[observed]` `cvc5` `theory/ff` is for fixed small/medium prime fields and polynomial constraints, not asymptotic $p$. **Adapt:** Use `cvc5` to hunt for degenerate finite-field counterexamples (e.g., $\text{rank}(T_o) \ne 16$, singular dual-number pivot); use Z3 to check Section 4 box inequalities ($W' \le 6 W^{2/3}$, $H_b \le d b^4$, diagonal weight bounds). | BSD-3-Clause (`cvc5`), MIT (`z3`) | Run on both known-valid (expect UNSAT for counterexample) and deliberately weakened inequalities (expect SAT counterexample). |
| **Modular forms, elliptic curves & lattice reduction** | [`sagemath/sage`](https://github.com/sagemath/sage/tree/6a8ccf05caaac271b2da4cbd3f5403535e0292e6) (`6a8ccf05`): `ell_finite_field.py`, `modular/modform/constructor.py`; [`fplll/fplll`](https://github.com/fplll/fplll/tree/a48096bbd19792eed4267025f924b5095f079e29) (`a48096bb`) | `[observed]` Exact elliptic curve arithmetic, division polynomials, modular-form spaces, and LLL/BKZ/SVP lattice algorithms. | `[observed]` High install footprint for full SageMath. **Adapt:** Use SageMath for Section 3 modular-form sanity checks ($\Gamma_1(4b^2)$, $\Gamma_0(4b^2)\cap\Gamma_1(b)$) and Section 6–10 curve/trace checks; use `fplll` for quaternion ideal lattice $\Lambda$ verification. | GPL-2.0+ (Sage), LGPL-2.1 (`fplll`) | Verify $B^\top B = r I_4$ and modular-form basis dimensions on small $(b, d, p)$. |
| **Formal math library foundations** | [`leanprover-community/mathlib4`](https://github.com/leanprover-community/mathlib4/tree/d5740e5bf84437b7abb3b9fab7f06410a2076985) (`d5740e5b`): `DualNumber.lean`, `Weierstrass.lean`, `DivisionPolynomial/Basic.lean`, `ModularForms/Basic.lean`, `Quaternion.lean` | `[observed]` All five foundational files exist in current Mathlib4. | `[observed]` Missing Deligne–Rapoport integral models and Mumford theta-group descent. **Adapt:** Formalize Sections 1–2, 4, 6.1, 8.2, 10.2 directly on Mathlib4; isolate unformalized algebraic-geometry theorems as named structure fields (not global `axiom`s!) so `Audit.lean` stays clean. | Apache-2.0; Lean 4 / `elan` | Compile with `lake build` and verify zero forbidden axioms via `Audit.lean`. |

**Behavior without a direct off-the-shelf precedent (`[observed]`):** No existing open-source library implements Burkett's **marked formal theta doubling in characteristic $p$ with dual-number square-root extraction** (`formal.tex` Section 2) or **factorized degree-$D$ biquadratic lifting $\mathcal{K}_D$ on 81-coordinate level-3 frames**. That core must be built and verified cleanly inside `FormalDoubler` and `CurveGeometry`.

---

## 5. Change and Preservation

- **Greenfield local research workspace:** `/home/majorplayer/Projects/owf-curve-research/` currently contains only empty `artifacts/`, `notes/`, `reports/` directories (plus the read-only upstream clone under `artifacts/clanker-vs-the-curve-upstream`).
- **Preservation rules:**
  1. Never modify `artifacts/clanker-vs-the-curve-upstream/` (pinned at `0b7fffa1`). Treat it as an immutable primary source.
  2. Never modify unrelated sibling workspaces (`/home/majorplayer/Projects/owf-christ-college*`, `owf-swarm-*`, or host VPN/Herdr state).
  3. Keep `formal-results.txt` (all 6 lines) as an immutable regression baseline that every new `ExactRing` / `FormalDoubler` / `BoxResidue` adapter must match identically before extending to larger $p, a, l$.
  4. Never push private/local scratch or secrets to any public OpenWelfare swarm repository.

---

## 6. First Slice and Validation

The full executable specification lives in [`first-slice-plan.md`](first-slice-plan.md). In summary, **Slice 1** is the smallest end-to-end slice that retires the highest-consequence risks *before* the swarm invests compute in optimization or large-scale Lean proofs:

1. **Exact Baseline Port & Mutation Suite (Gate S1.1):** Re-implement `check_formal.py` over `ExactRing` (`FlintAdapter` + `PurePyReferenceAdapter`), reproduce all 6 lines of `formal-results.txt`, add polynomial-expansion `lift(d)` (fixing $2d \ge p$), test $p > 2^{64}$ (proving no `int64` overflow), and pass 3 negative mutation tests (removing $Y$-mark fails on $p=37$; wrong $\mu$ corrupts derivatives; non-unit pivot raises explicit error).
2. **End-to-End 81-Coordinate Geometric Pipeline on Small Primes (Gate S1.2):** Implement `CurveGeometry` (`E^4 -> b_0(Z), b_1(Z) -> rank-16 K -> D_L(Z) -> B_j -> t`) using `DirectEnumerationOracle` over exact $\mathbb{F}_p$ + $E[3]$ finite étale algebra (Section 10.3), tested on fresh random secret scalars $t \in [1, r-1]$ across $p \in \{19, 31, 37, 229\}$ (both $r \equiv 1$ and $3 \pmod 4$, and $r \mid p-1$ when available). Acceptance: recovers exact $t$ with $[t]P = Q$ on 100% of trials without $t$ entering the solver, and confirms $\operatorname{rank}(T_o) = 16$ and exact 32 simple zeros.
3. **Multi-Step Box Recursion & Symbolic/SMT Audit (Gate S1.3):** Implement $l \ge 2$ box sign-shrinking + diagonal weights (`BoxResidue`, Section 4), test exact box-sum equality against brute force for $d \in \{2, 4\}$ (both $H_b$ cutoffs), and run Z3 checks on Section 4 inequalities plus a manual/symbolic audit of the Deligne–Rapoport argument (Section 3) and exact asymptotic constant of eqs. `\eqref{Fcost}`–`\eqref{Fvol}`.

**Consequence of failure:** If Gate S1.2 fails (e.g., $\operatorname{rank}(T_o) \ne 16$, étale-algebra trace disagrees, or simple-zero ratios fail to recover $B_j$) or Gate S1.3 exposes a bug in Section 3/4, the swarm immediately pivots to **diagnosing whether the defect is a repairable slip or a fundamental mathematical refutation**, saving weeks of wasted optimization/formalization.

---

## 7. Readiness and Gaps

- **Overall Readiness:** **Conditional.** The architecture, tool stack, comparable patterns, and Slice 1 validation gates are ready for planning; actual execution is gated on:
  1. **Host dependency installation decision:** Approving installation of `python-flint` (or pinned Python 3.12 venv + FLINT), `pytest`, `hypothesis`, `z3-solver`, and optionally `sage`, `cvc5`, `elan`/Lean 4, `fplll`, `msolve`, `hyperfine` (or provisioning a compute node with $>16$ GiB RAM for full Lean/Mathlib builds).
  2. **Slice 1 Gate S1.2 & S1.3 verdicts:** Confirming that the unscripted 81-coordinate 3-stage pipeline and multi-step box recursion actually work on concrete primes before launching heavy optimization (Track C) or Lean formalization (Track D).
- **Channels searched & coverage limits:**
  - Inspected full pinned upstream repo [`DavidBurkett/clanker-vs-the-curve`](https://github.com/DavidBurkett/clanker-vs-the-curve/tree/0b7fffa1c49b961a9c1b328b8a5c92d3425865b440ce9e628eafc12ed1e8726b) (`0b7fffa1`, all 12 PDFs + complete `formal.tex` + `check_formal.py`).
  - Inspected [`kzoacn/math`](https://github.com/kzoacn/math/tree/2497f9b3a12b89fcedf0568245486fd770fc0ed3) (`2497f9b3`) Lean formalization, independent kernel kit, and finite-check scripts.
  - Inspected pinned source headers/files from `flintlib/flint`, `flintlib/python-flint`, `linbox-team/fflas-ffpack`, `Pierrick-Dartois/Theta_dim4`, `ThetaIsogenies/two-isogenies`, `algebraic-solving/msolve`, `cvc5/cvc5`, `leanprover-community/mathlib4`, `sagemath/sage`, `fplll/fplll`, `ammkrn/nanoda_lib`, and `leanprover/lean4checker`.
  - **Coverage limits:** Local `$github-code-search` skill and `gh` CLI were unavailable; searches relied on direct GitHub API and raw source inspection. No external benchmarks or prototypes were executed (research-only scope). Visual browser verification of `external-investigation-outline.html` could not be performed because no browser binary is installed on this VM.
