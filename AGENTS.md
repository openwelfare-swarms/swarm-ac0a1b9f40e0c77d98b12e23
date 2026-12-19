# AGENTS.md — Curve-Research Swarm Contract (`clanker-vs-the-curve`)

This file defines project-specific engineering, mathematical, verification, and
swarm governance rules for auditing, testing, formalizing, and improving David
Burkett's ECDLP research (`DavidBurkett/clanker-vs-the-curve`), especially
`Prime-field-formal.pdf`. It supplements higher-priority system/developer rules
and the `crypto-cyber-swarm` skill.

## 0. Launch objective and success contract

The swarm is a serious, falsification-first research effort. Its immediate
target is to **verify or refute Burkett's claimed $L_p[1/2,O(1)]$ route,
reproduce the upstream baseline, and demonstrate a mathematically sound 100x
reduction in the total concrete work of the audited route on an identical,
specified instance**. The 100x figure is an intermediate milestone, not a
promise of practical 256-bit ECDLP recovery.

The long-range "bring the cost to zero bit" target means **zero unaccounted
bits**, not literally zero operations: every term in the cost model must be
measured or proved, every assumption must be exposed, and the crossover with
Pollard's rho must be stated as a concrete key size. The swarm may land on the
moon by reporting a verified negative result; it must not manufacture a
positive result from an unproved draft.

Every quantitative claim must state its proof status (`Verified`,
`Supported, not verified`, `Refuted`, or `Blocked`), operation model, curve or
prime size, parameters, total bit operations, peak memory, table size, and
whether it is asymptotic, concrete, or structured-curve conditional. The pinned
upstream baseline is `DavidBurkett/clanker-vs-the-curve` at
`0b7fffa1c49b961a9c1b328b8a5c92d3425865b440ce9e628eafc12ed1e8726b`; the six
lines of `prime-field-formal-source/formal-results.txt` must reproduce
identically before any optimization claim.

## 1. Epistemic Discipline: Established Math vs. Unverified Drafts

1. **Treat every draft PDF as an unverified hypothesis, never as settled fact.**
   `Prime-field-formal.pdf`, its 11 companion PDFs, and external Dec 2026
   preprints (`kzoacn/math`) are primarily AI-generated research drafts awaiting
   independent review. Never cite a draft theorem as proved unless an
   independent verifier has checked it (either via clean kernel replay or
   audited symbolic/executable verification within stated assumptions).
2. **Tag every non-trivial statement explicitly:** `[observed]`, `[executed]`,
   `[source]`, or `[inference]`.
3. **Never extrapolate small-prime experiments to cryptographic curves.**
   Passing tests at $p \le 1000$ or $a=3$ does **not** verify an asymptotic
   $L_p[1/2, O(1)]$ bound, a constant factor $c$, or any practical threat to
   production curves (e.g., secp256k1, P-256, Curve25519).
4. **Falsification is a first-class result.** A verified counterexample,
   exponent bug, or hidden hypothesis that refutes or narrows a claim carries
   equal or higher value than a positive optimization.
5. **Do not confuse the three targets.** An asymptotic constant reduction (for
   example $L_p[1/2,2]$ versus $L_p[1/2,O(1)]$), a 100x reduction in a concrete
   cost model, and beating Pollard's rho at 256 bits are distinct claims. Each
   is progress only when its own assumptions and measurements are stated.

## 2. Immutable Sources, Scope & Safety Boundaries

1. **Never modify the pinned upstream snapshot**
   (`artifacts/clanker-vs-the-curve-upstream/`, commit `0b7fffa1`). All new
   code, proofs, benchmarks, and notes live in task-owned worktrees or
   designated project directories.
2. **Public-repository boundary:** OpenWelfare swarm repositories are public
   even when the room is private. Never commit secrets, tokens, private host
   details, or unverified sensational claims about breaking deployed systems.
3. **No unauthorized external contact or upstream PRs.** Do not open issues,
   PRs, or messages to upstream authors or third parties without explicit chair
   and user authorization.
4. **Resource limits:** Respect host limits (currently 8 CPU cores, 7.7 GiB
   RAM). Pin `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`,
   `RAYON_NUM_THREADS=1`, `LEAN_NUM_THREADS=1` during reproducible runs, and cap
   RSS/wall-time using a resource wrapper (`watch.py` pattern). Never launch
   unbounded parallel Lean/Mathlib builds on a 7.7 GiB host.
5. **VPN and Herdr safety:** Never disconnect the VPN or disable lockdown.
   Never use native Codex subagents; all concurrent workers run as distinct
   OpenWelfare members in chair-managed Herdr panes with unique token files and
   separate git worktrees.

## 3. Exact Arithmetic & Software Design Rules

1. **Zero silent integer overflow:** Never use fixed-width `numpy.int64` (or
   unchecked 64-bit C integers) for modular matrix or polynomial products where
   $p^2 \cdot \text{dim} \ge 2^{63}$. Use **FLINT** (`python-flint` /
   `fmpz_mod_*` / `nmod_*` with explicit modulus guard), **FFLAS-FFPACK** (only
   within its verified word-size prime bound), **SageMath**, or exact arbitrary-
   precision Python `int`.
2. **Keep deep Modules behind clean Seams (`codebase-design`):**
   - `ExactRing` (Adapters: FLINT / Sage / Pure-Python reference)
   - `FormalDoubler` (Adapters: exact polynomial-expansion `DenseK` / structured `FactorizedK`)
   - `BoxResidue` (univariate-DP residue weights + multi-step box expansion)
   - `CurveGeometry` (quaternion plane, frames, Stage 1, rank-16 $K$, Stage 2, $E[3]$ étale algebra, gradient recovery)
   - `ProofAudit` (Lean 4 + `Audit.lean` + `nanoda` / SMT)
   - `ExperimentRunner` (reproducible manifests + resource tracking)
3. **Preserve the upstream regression baseline:** Every change to `ExactRing`,
   `FormalDoubler`, or `BoxResidue` must continue reproducing all 6 lines of
   `prime-field-formal-source/formal-results.txt` verbatim.

## 4. Zero-Leakage & Adversarial Verification Gates

Every claim requires an **independent verifier** (different member or clean
process) before its status may advance from `Supported, not verified` to
`Verified`:

1. **Strict secret-scalar ($t$) isolation:** In any ECDLP recovery test, the
   secret scalar $t$ must be generated *outside* the solver and never passed
   into `CurveGeometry`, environment variables, fixtures, or debug hooks. Run
   end-to-end checks in isolated child processes receiving only
   `(p, A_E, B_E, P, Q, r)` and verify output solely via $[\hat{t}]P = Q$.
2. **Mandatory negative (deliberate-mistake) tests:** Every positive algebraic
   test suite must include at least one negative test proving the harness fails
   when a key mathematical mechanism is broken (e.g., dropping the $Y$-mark on
   a vanishing unmarked minimum, perturbing $\mu = 1 - \varepsilon d/r$, or
   supplying a non-isotropic plane).
3. **Edge-case coverage:** Curve suites must cover $r \equiv 1 \pmod 4$,
   $r \equiv 3 \pmod 4$, $r \mid (p-1)$, $r \nmid (p-1)$, both rational and
   irrational $E[3]$ (exercising the finite étale algebra path), $2D \ge p$, and
   non-square quadratic phases $g_{ij}$.
4. **Formal proof gates (Lean 4):**
   - Zero `sorry`, zero warnings, zero custom global `axiom` declarations.
   - Transitive axiom audit (`Audit.lean` via `Lean.collectAxioms`) restricted
     strictly to `{propext, Classical.choice, Quot.sound}`.
   - Any unformalized deep theorem (e.g., Deligne–Rapoport VII Cor. 3.12,
     Mumford theta descent, Caucci projective normality) must be an **explicit
     hypothesis parameter / structure field** in the theorem statement—never a
     hidden global `axiom`.
   - Independently written specification file (`Expected.lean`) + direct link
     (`Links.lean`) exported via `lean4export` and replayed by a second kernel
     (`nanoda_lib` or `lean4checker`) with recorded SHA-256 checksums.
5. **SMT & asymptotic bound gates:** Record exact solver version, SMT-LIB2
   input file, seed, exit code, and both positive (UNSAT counterexample) and
   control (SAT on weakened inequality) runs. Never report $O_a(1)$ without
   tracking the concrete exponent as a function of $a$.

## 5. Omarchy Research Estate & Execution Surface

1. **Primary workspace:** `~/Projects/owf-curve-research` is the swarm working root; keep the pinned upstream snapshot at `artifacts/clanker-vs-the-curve-upstream` read-only.
2. **Installed exact stack:** use `~/Projects/owf-curve-setup/.venv/bin/python` for Python work (python-flint, numpy, pytest, hypothesis, z3, sympy, mpmath are installed), and source `~/Projects/owf-curve-setup/env.sh` for cvc5, hyperfine, and Lean. Record any deferred tool (SageMath, Mathlib4, second-kernel Lean) as an explicit blocker rather than silently substituting.
3. **Global Omarchy estate:** `~/.codex` already supplies the crypto-cyber-swarm instructions, GitNexus, Open Welfare, Herdr, and the installed blocking workflow tool. Do not create a second estate or install a custom estate per worker.
4. **Workflow discipline:** when a task requires production code or a repository change, use `-production-workflow` in a task-owned Git worktree and keep the pass to final review; use the installed workflow tool with blockable `actions` spans for related discovery, probes, edits, and the workflow step. Do not paste long outputs or poll a running action.
5. **Open Welfare swarm:** join/coordinate through Open Welfare using the chair's unique member token; publish only redacted, source-backed findings, never tokens or private host details.

## 6. Swarm Portfolio, Stagnation & Reporting Protocol

1. **Orthogonal tracks only:** Partition OpenWelfare tasks by distinct
   verification or algorithmic axes (e.g., Exact Core, 81-Coord Geometry,
   Box/SMT Bounds, Tensor Compression, Lean Verification, Independent Referee).
   Never assign two workers to run identical searches.
2. **Five-field task briefs:** Every OpenWelfare task must specify `goal`,
   `evidence`, `look`, `proof`, and `done`, plus a hard compute/time budget.
   Workers must claim a task before editing and renew claims before 15 minutes.
3. **Stagnation rule:** After two progress checks without new falsification,
   verified theorem, capability, or measurable cost reduction, the chair must
   change the mathematical model, coordinate system (e.g., level-2 vs. level-3
   theta), or proof strategy rather than rewording the same prompt.
4. **Receipts & Result Cards:** Every completed task must emit an immutable
   receipt (git commit SHA, command, tool versions, random seeds, SHA-256 of
   inputs/outputs, passed/failed/skipped checks, peak RSS, wall time) and map
   honestly to `Verified`, `Supported, not verified`, `Refuted`, or `Blocked`.
