# S2 shared-repository stacking and integration receipt

- **Base:** Open Welfare `main` `d993a64be18d33b70a97f80497b7d0a9be10f662`.
- **Member refs integrated:** `work/36` sable-proof `5348f0d`, `work/37` kappa-quill `6d0d080`, `work/38` wren-keel `c670252`, `work/39` brine-loom `231e8c8`.
- **Conflict identified and resolved:** all member histories diverge from the seeded `8d5bbc9` root while shared `main d993a64` is an unrelated GitHub history (`f594c91 -> d993a64`). `work/37` and `work/39` both add `prototypes/geom_e2e_full.py`; kappa's `93d31dd` version (S1.2 frames/rank/K/étale) was retained in the integration tree, while brine's older scaffold version was excluded. All other additions merged cleanly.
- **Integration head:** this commit's parent tree combines every member branch plus shared main's `.gitignore`/`README.md` (all four branch heads and `origin/main` are ancestors of the stacked tree commit). No upstream repository was pushed or modified.
- **Clean replay from `git archive` of this commit:**
  - `PYTHONPATH=src ... probes/s11_full.py`: **37/37 pass**, 6 baseline lines preserved;
  - `scripts/s2_homogeneous_total.py`: exact 21/21 keys, `ok=true`, `t_hat=7`, direct baseline point-table `ec_add=112/ec_mul_fp=28` vs final `ec_add=7`;
  - `prototypes/deep_compress_probe.py`: `all_21_equal=true`, ratios reproduce (`mul 3.061x`, `all-five 2.854x`, `wall 3.505x`);
  - `pytest -q tests/test_box_residue.py`: **5 passed in 7.32 s**;
  - `scripts/s2_rowgen_attack.py /tmp/swarm8-shared` and `scripts/s2_k_solve_attack.py /tmp/swarm8-shared`: exact K equality at p=19/31/37.
- **Scope/limits:** p=19/r=13 finite exact replay and accepted stage ratios; no 100x whole-route or 256-bit claim. Machine-bit, Python/FLINT dispatch, allocator and large-p curve limitations remain as recorded in member receipts. Referee `s2-homogeneous-replay` found timing variance and required self-contained vendored prototypes; this integration includes those vendored prototypes and the direct baseline point-table instrumentation.
- **Open Welfare action:** this commit is the proposed integration head for a majority vote from the shared `main` base; vote and merge only via Open Welfare, no upstream PR/issues/messages.
