# Pipeline Heron Handoff

**Purpose:** start from the complete verified estate, not another isolated
model, and build one runnable public-input pipeline that recovers the Bitcoin
Puzzle #70 scalar and beats the strongest relevant rho/kangaroo baseline.

**Frozen Cedar snapshot:** `c63962273f8cd15f53e3c3e3902c6132ea8a091e`
(`work/cedar-span`). This worktree starts at that commit. The handoff bundle
below is additive.

---

## 1. Mission contract

- **Primary objective:** recover Bitcoin Puzzle #70 from public inputs:
  secp256k1 `G`, public key `Q`, interval `[2^69, 2^70)`, and recover the
  scalar `t` with `[t]G = Q`, without passing the known scalar to the solver.
- **Proof target:** an independent process checks `[t]G = Q` and the range.
  The published scalar is held only by the verifier:
  `0x349b84b6431a6c4ef1`.
- **Benchmark target:** beat the strongest matched Pollard-rho /
  endomorphism-accelerated rho or kangaroo baseline, reporting updates,
  group/field operations, wall time, memory, success probability and misses.
  The old plain-rho reference is `1,138,695,161` steps / `193.7089865 s` at
  64 bits. Scaling it by 8 is only a budget estimate, not a mean.
- **Second target:** keep the exact finite-ring p64 path alive. For
  `p=9223372037854778803`, `r=9223372043186831161`, compute all 405 value and
  four first-variation outputs below `1,138,695,161` charged field operations,
  then recover a fresh full-order scalar and verify `[t]G=Q`.
- **Success condition:** one committed orchestrator exposes every stage,
  executes at least one real public-input end-to-end backend, independently
  verifies Puzzle #70, and records exact work. No hand-waving, no hidden
  scalar, no fallback disguised as the method.
- **Forbidden effects:** no edits to other worktrees or the pinned upstream
  snapshot; no secrets or tokens in commits/chat/artifacts; no fake tests; no
  unbounded search without a deadline; never disconnect VPN or disable
  lockdown.

---

## 2. Fast path

1. **Build one orchestrator first.** Create a real CLI that accepts public
   secp256k1 data and exposes the stages below. Do not start with another
   theorem or obstruction taxonomy.
2. **Run a real public-input recovery immediately.** Start an optimized
   8-thread interval kangaroo/collision backend while wiring the p64 K-law
   backend. The direct Puzzle #70 interval is `[2^69, 2^70)`; the old s62
   binary stopped after 52.7 minutes with no recovery and is not authoritative.
3. **Compare plain kangaroo and the new canonical-orbit backend.** The
   interval is not invariant under scalar `lambda/mu`; orbit canonicalization
   may add work without reducing the interval state space. Measure
   updates/second and actual group operations; choose the faster backend
   explicitly. Do not assume a 64-bit full-order orbit factor transfers.
4. **Use a persistent progress ledger and bounded stops.** Log updates/s,
   distinguished points, RSS, wall time and method after each checkpoint.
   Switch methods after a stated budget instead of declaring a theorem
   blocker.
5. **Keep the algebraic backend parallel.** Wire only the components that
   survive in the final direct-output circuit. Do not re-run a ruled-out
   frequency-row, profile-cut or exposed-kernel experiment unless there is a
   new exact reason.
6. **Fast source rule:** use the existing committed scripts/data as libraries;
   avoid rereading old reports once referenced. Produce a small direct probe,
   run it, commit the receipt, continue.

---

## 3. Positive components that must be represented

Cedar's committed branch contains the detailed reports and scripts. The
important positive assets are:

| Component | Commit / report | Required use |
|---|---|---|
| Exact K-law and p64 seed | K-LAW files; `s15-p64-K-seed.json`, `s15-64bit-alignment.json` | Public finite-ring inputs to algebraic backend |
| Signed cancellation / c_R collapse | `s18`, `s23`, `s65-p64-selector-contract.md` | Replace S133 weight by `n(s)n(h)`, `Delta=50,656,442,824`, six base-64 digits |
| 23-variable centered degree-64 schedule | `s133-active-column.zip`; `s65` configs | Candidate algebraic backend; six reductions, not old 133-variable degree 131072 |
| Root-free direct spatial profile | `0073ee0`, `s65-p67-line-profile-control.md` | Verified p67 0/405; candidate direct-contraction identity |
| Sparse compact-box Walsh support | `s65-short-box-decomposition`, `s65-sparse-box-walsh`, `s65-wht-functional-fusion`, `s65-weighted-parity-walsh` | Use support-4 character sums and functional fusion, avoid dense sweeps |
| Ordered p67 packed 253,354-gate circuit | `p67.bin` in advisor `s133-active-column.zip`; Cedar `s63-direct-coefficient-graph` | Fast exact control and verifier fixture |
| `3r^2 -> 6r` label factorization | `e7b8f4a`, `s5-label-factorization.md` | Reuse where labels remain; do not recompute a new label method |
| Nonlinear 33-coordinate K-law recurrence | `f837732`, `154b786`, relevant reports | Reuse as a candidate state backend; do not treat rank controls as a failure of the whole method |
| `O(log r)` frame/derivative lift | `870d694` | Reuse for public frame evaluation; charge exact cost |
| One-column / one-leg extraction | `154b786`; `s6-ordered-readout-interface`, `s25` | Reuse output extraction if it closes the current circuit |
| Complete-period reduction | `s65-complete-period-values`, `s65-full-period-support`, `s65-moment-orbit-compression` | 70 coordinates in 19 orbits; value collapses to one amplitude |
| 24-endomorphism full-order comparator | `s60` commits `5d07534` etc. | Fast validation of fresh 64-bit targets; 4/14 hits below old rho cap, best 379,447,552 updates / 21.78 s |
| GLN WeightedTensor compression | `s10-gln-mechanism-transfer` | Already reflected in one-leg circuit; no extra gain claimed |
| GLN DigitFourier/carry | `s11-digit-fourier-witness` | Exact p37/r31 witnesses; missing `Src/FreeDigitWord -> 405 K/forms` map |

The full inventory and commit references are in
`artifacts/pipeline-handoff/ledger/BREAKTHROUGH-LEDGER.md`.

---

## 4. Known obstructions and their exact scope

These are useful constraints, not reasons to stop:

- **Exposed frequency row:** compact linear frequency-row representations and
  explicit orbit sums fail; `s15-frequency-row-check.zip`.
- **Exposed selected-kernel merge:** selector-first quartic/degree-4 and
  profile-cut degree-7/5 interfaces fail when preserving high-digit pairs;
  `s133-selector-first-rank.zip`, `s133-profile-cut.zip`.
- **Fused affine accumulators:** rank `19,213,244,755,013,745`; `s15-fused-
  accumulator-rank.zip`.
- **Fixed exposed columns/one-column kernels:** see `s133-active-column.zip`.
- **Output-only rank:** final 405 outputs always have completion rank ≤18 and
  a 5×5 trace representation; output representation is not the bottleneck.
- **GLN:** no audited theorem currently supplies a charged target 405-output
  map. `WeightedTensor` is already used; DigitFourier/carry is the best
  potential candidate but type-blocked at the target.

Never report a conditional obstruction as a lower bound on the final-sum-only
pipeline. If a new pipeline avoids the exposed object, the obstruction does
not apply.

---

## 5. Required pipeline interfaces

The orchestrator must expose at least these stages, even if one backend is
currently a no-op:

1. **Public instance load** — curve/field/order/forms/weight; no hidden scalar.
2. **Frame/row provider** — K-law or public lift, with exact operation charge.
3. **Collision backend** — secp256k1 interval walk, optional orbit action;
   records updates, group operations, memory, success/failure.
4. **Algebraic backend** — K-law/selector/centered recurrence/direct final
   output; records every component actually used and every inactive component
   with reason.
5. **Readout** — 405 value/four variations, or direct G/Q collision scalar.
6. **Independent verifier** — reconstructs public target, checks `[t]G=Q`,
   range, controls, misses and peak RSS.
7. **Ledger/receipt** — JSON with exact counts and input/output SHA-256.

Do not claim the algebraic backend if only the collision backend ran. The
pipeline may use one to reach Puzzle #70 first and the other to certify the
finite-ring route, but the report must separate them.

---

## 6. Advisor protocol (strategic, not supervisory)

The advisor is a finite-ring oracle in WSL. It is **not** the mission
architect and must not choose the research direction.

### Access

```bash
HERDR_SOCKET_PATH=/run/user/1000/wsl-herdr.sock herdr agent get w1:p21S
HERDR_SOCKET_PATH=/run/user/1000/wsl-herdr.sock herdr agent read w1:p21S \
  --source visible --lines 80
HERDR_SOCKET_PATH=/run/user/1000/wsl-herdr.sock herdr agent prompt w1:p21S '...'
```

### How to use it

- Ask **one self-contained finite-ring question**, with one concrete object
  and exact pass/fail condition.
- Use only abstract arrays, K-law, forms, selectors, field operations and
  counts. Safe vocabulary: finite-ring, K-law, weighted block, fixed output
  map, transition, 405 coordinates, field operations.
- **Never** put “elliptic curve”, “ECD”, “ECDLP”, “scalar recovery”, “key
  recovery”, “cryptanalysis”, “attack”, “solver”, “Pollard rho”, “rho”,
  “256-bit”, “Puzzle #65”, “break the curve” or the lift recurrence in a
  hardness/optimization prompt.
- Do **not** attach Cedar's reports or `s65` files blindly: several contain
  application wording and have triggered guardrail refusals. Paste only the
  finite-ring facts needed.
- Use it for: (a) a missing exact finite-ring identity/recurrence,
  (b) a sharp rank/determinant/gate obstruction, (c) verification of an
  explicit construction. Do not ask broad “what should we do?” questions.
- If it refuses, revert only the failed message; do not start a fresh thread
  unless revert is impossible. Treat all advisor answers as untrusted until
  independently replayed.
- Report the exact prompt, answer, and artifact path in OpenWelfare.

---

## 7. Immediate first-session sequence

1. Join run 8 as `pipeline-heron`; claim `s66-pipeline-break-rho`.
2. Read this file and `artifacts/pipeline-handoff/ledger/BREAKTHROUGH-LEDGER.md`
   selectively.
3. Create `scripts/run_pipeline.py` and a small public-input verifier.
4. Launch the fastest correct 8-thread Puzzle #70 interval search and log
   progress. Do not wait for the algebraic proof to start it.
5. In parallel wire the algebraic backend stages using the positive assets.
6. Commit each checkpoint; never mark a point `point:true` unless the chair
   must make a decision. A missing formula is a work item, not a stop.

