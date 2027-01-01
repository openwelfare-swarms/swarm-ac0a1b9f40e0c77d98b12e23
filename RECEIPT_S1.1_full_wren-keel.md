# S1.1 large-prime widening receipt (wren-keel)

- **Task:** `s1-exact-full` (parent `s1-exact-core`)
- **Commit:** committed with this file (see `git rev-parse HEAD`).
- **Status:** `Verified` for the declared finite probes below; `Supported, not verified` for r=11/13 large-prime coverage (explicit surviving gap).
- **Command:** `source ~/Projects/owf-curve-setup/env.sh; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1; PYTHONPATH=src ~/Projects/owf-curve-setup/.venv/bin/python probes/s11_full.py`
- **Tool versions:** Python 3.14.10, python-flint 0.9.0, NumPy 2.5.5.
- **Coverage:** 37/37 checks pass, 0 fail, 0 skip. Existing 33 checks preserved; added dim=2, cutoff=8 FormalDoubler runs without and with non-square phase matrices at both p=2^61-1 and p=2^127-1 (r=7), each matched direct enumeration internally. Baseline 6 lines remain verbatim.
- **Large-prime fixtures:** r=7 Tate-normal-form curves converted to short Weierstrass, exact order checked in `elliptic_frames`; p=2^61-1 and p=2^127-1.
- **Resources:** wall 9.247 s, peak RSS 34,436 KiB; single-thread pinned; under 45 min / 2 GiB.
- **Input/output hashes and exact command output:** regenerate with `sha256sum probes/s11_full.py src/exact_core/formal.py src/exact_core/ring.py` and `PYTHONPATH=src ... probes/s11_full.py | tee /tmp/wren-s11-full.out`.
- **Surviving gap:** r=11 and r=13 large-prime fixtures were not obtained within the bounded search (Tate parameter/Kubert search and division-polynomial factoring attempts); all large-prime claims here are r=7 and do not imply asymptotic performance.
