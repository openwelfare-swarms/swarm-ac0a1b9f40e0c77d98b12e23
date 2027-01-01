# s2-upstream-parity: same-task comparison against pinned David check_formal.py

- **Task:** `s2-upstream-parity` (generation 2, holder `kappa-quill`)
- **Pinned upstream:** `DavidBurkett/clanker-vs-the-curve` commit `0b7fffa1c49b961a9c1b328b8a5c92d3425865b440ce9e628eafc12ed1e8726b`
- **Pinned upstream file:** `artifacts/prime-field-formal-source/check_formal.py`, SHA-256 `39043baa746db8a3e0921603735b1e6fe252eb78a9cf14ccff4b992d1ebf1cd7`
- **Same-task candidate:** exact pure-Python `FormalDoubler` + `ExactRing` from commit `8ead4ec` (`src/exact_core/formal.py` SHA-256 `707c1ab1…`, `ring.py` `0b27edde…`)
- **Script:** `scripts/s2_upstream_parity.py`; **receipt:** `reports/s2_upstream_parity.json`
- **Command:** `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s2_upstream_parity.py`

## Same-task definition (Task A)

Run the *identical* six upstream `check_formal.py` tasks on the *identical* three curves and three residue instances:

1. `p=19, A=0, B=2, P=(4,3), r=13`, `W=(1,1,2)`, `n=(2,3,5)`, `shifts=(4,1,-2)`, `cutoff=20`, `phase=2`
2. `p=31, A=3, B=11, P=(2,5), r=37`, `W=(1,2)`, `n=(5,3)`, `shifts=(3,-1)`, `cutoff=28`, `phase=7`
3. `p=37, A=5, B=11, P=(0,14), r=31`, `W=(2,1,3)`, `n=(1,7,2)`, `shifts=(4,0,2)`, `cutoff=18`, `phase=3`
4. Residue checks `(b=3,p=19,rad=14)`, `(b=4,p=31,rad=26)`, `(b=5,p=37,rad=38)`.

Both routes evaluate the same formal-doubling recursion through `D=4`, including tensor lifting, mask recursion, direct enumeration, and the three two-dimensional residue checks.

## Exact output parity

Both implementations emit the six `formal-results.txt` lines verbatim:

```
p=19 r=13 dimension=3 levels through D=4 coefficient vectors=324 vanishing unmarked minima=0
p=31 r=37 dimension=2 levels through D=4 coefficient vectors=97 vanishing unmarked minima=0
p=37 r=31 dimension=3 levels through D=4 coefficient vectors=219 vanishing unmarked minima=1
p=19 modulus=3 residue classes=9 rank=3 sign pairs=841
p=31 modulus=4 residue classes=16 rank=6 sign pairs=2809
p=37 modulus=5 residue classes=25 rank=6 sign pairs=5929
```

- `same_task = true`
- `same_output_lines = true`
- output-lines SHA-256 `32706ed27f62185503ba26bf62b2a8ddeca845763aa30e664b0bca373afc4f2a`
- Upstream source loop counts for all three formal checks are recorded in the JSON (`direct_candidates`, `raw_eval`, `sqrt_X_pairs`, `build_termwise`, `D{1,2,4}_seen`, etc.).

## Measured runtime / memory (same task A)

| Route | Wall (s) | Peak RSS (KiB) | Six-line match |
|---|---:|---:|---|
| Pinned upstream `check_formal.py` | 0.558 | 51,412 | yes |
| Candidate `FormalDoubler` at `8ead4ec` | 6.444 | 51,412 | yes |

- `wall_ratio_upstream_over_candidate = 0.0755` (upstream is ~13.2x faster in wall time on this Python/NumPy vs pure-Python comparison).
- `wall_ratio_candidate_over_upstream = 13.24`.
- **Conclusion for Task A:** the candidate has exact same-task output parity, but on this run it is *not* faster than upstream; candidate is ~13x slower in wall time. No improvement over David is claimed for Task A.

## Operation-model bridge and unmeasured terms

- Upstream is NumPy `int64` vectorized (`np.outer`, `@`, `inner_inverse` array loops); candidate is exact pure-Python arbitrary-precision arithmetic.
- Candidate per-scalar-wrapper counts were separately measured (from an FpVal-instrumented run) at:
  - p=19: `mul=16,627,990`, `add=15,241,011`, `sub=113,546`, `mod=2,213,860`, `inv=62`
  - p=31: `mul=9,380,886`, `add=9,193,219`, `sub=26,588`, `mod=956,281`, `inv=122`
  - p=37: `mul=37,749,728`, `add=36,884,137`, `sub=61,754`, `mod=1,962,446`, `inv=116`
- These are **not** asserted as a homogeneous primitive ratio against upstream's vectorized NumPy loop counters; the bridge is `same output task + wall/RSS runtime comparison`, with bit/dispatch costs explicitly unmeasured.
- Unmeasured: machine-bit cost per primitive, exact per-table bytes (RSS observed only), NumPy vs Python dispatch, and full operation-normalized upstream-vs-candidate primitive ratio.

## Why the 2.7x–3.5x candidate compression is not an upstream improvement

The candidate `9a6d318`/`93d31dd` 2.696x F2-multiplication ratio is a **candidate-internal D_L compression** (312,981 → 116,071 F2 muls on p=19/r=13). It is not a comparison to pinned David upstream:

- Upstream `check_formal.py` **does not take `Q` and does not recover `t`**; it validates formal tables and reports the six baseline lines. Its docstring states: "This test ... no large input routine or unknown discrete logarithm is used."
- Candidate `geom_e2e_full.py` receives `(p,A_E,B_E,P,Q,r)`, builds E[3]/quaternion/frame data, computes the 81-coordinate geometric sum, and recovers `[t_hat]P=Q`. This is a different task.

Therefore the candidate's 2.7x–3.5x numbers are `candidate vs candidate` (or `candidate block vs candidate baseline`), **not an improvement over David's pinned upstream**. Any claim of improving David requires either:
1. an explicit bridge mapping Task A (formal-table verification) to Task B (ECDLP recovery) with the 2.7x block counted inside both, or
2. an upstream-equivalent ECDLP solver implementation (not present at `0b7fffa1`) to compare against.

**Status:** Task A same-task parity = **Verified** for exact six-line output equality and runtime/memory comparison; primitive-normalized ratio = **Supported, not verified**. Task B upstream parity = **Blocked/absent** because pinned upstream has no ECDLP recovery path.
