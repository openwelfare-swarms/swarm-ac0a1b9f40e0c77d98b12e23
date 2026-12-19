# S1.1 exact-core receipt (wren-keel)

- **Commit:** `3a659f2d28fdeea8c4f249028bfc43b9ada2339c`
- **Status:** `Verified` for the stated concrete S1.1 probe (small-prime baseline, exact adapters, polynomial lift at p=7 D=4, 20 phase matrices, negative mutations). Large-prime probes use r=7 at p=2^61-1 and p=2^127-1; broader r=11/13 large-prime coverage remains a follow-up.
- **Command:** `source ~/Projects/owf-curve-setup/env.sh; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1; PYTHONPATH=src ~/Projects/owf-curve-setup/.venv/bin/python probes/s11_full.py`
- **Tool versions:** Python 3.14.10, python-flint 0.9.0, NumPy 2.5.5; exact arithmetic uses Python int and FLINT fmpz_mod; no int64 arrays.
- **Seed:** phase matrices use `random.Random(20261218)`.
- **Checks:** 33/33 pass, 0 fail, 0 skip. The 6 baseline lines match `artifacts/prime-field-formal-source/formal-results.txt` verbatim; residue checks 841/2809/5929 match the baseline exactly. Exact command output in `/tmp/wren-s11-full.out`.
- **Input hashes:** `probes/s11_full.py` SHA-256 `3bc2c4415931f2cd82b3eb25da26cc45db6d21cff281a82b33b37206438d3a78`; `formal-results.txt` SHA-256 `0eb51e23e50c25f1a9d8641404046b1a5d8fea81b66a65f31c64e49bb3d6eecc`.
- **Output hash:** `/tmp/wren-s11-full.out` SHA-256 `ff9716562d8c7fb76da7b3954932e26ab650f469e562ebe37a78ae3a402044b9`.
- **Resources:** wall 9.684 s, peak RSS 34,364 KiB (under the 45 min / 2 GiB cap), single-thread pinned.
- **Key probes:** six formal-results lines verbatim; FLINT vs pure-Python adapter matrix/inverse parity at p=2^61-1 and p=2^127-1; p=7, D=4 against direct enumeration; 20 non-square phase matrices p=19 dim=2; Y-mark disabled fails on p=37,r=31; corrupted mu dual derivative fails; r=7 large-prime FormalDoubler probes at p=2^61-1 and p=2^127-1.
- **Scope/proof fields:** concrete finite-field exact arithmetic; no asymptotic claim; memory/table sizes reported by probe output.
