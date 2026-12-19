# s3-64bit-receipt-fix

- **Target:** fix independent replay discrepancies in `d80a332` without changing exact 64-bit recovery behavior.
- **Fixes:**
  1. `rho_throughput_steps_per_second = rho_steps / rho_wall_seconds` = `1,138,695,161 / 190.619 = 5,973,669 steps/s` (previously report stated an incorrect `2.6e8/s`).
  2. `rho_child_rss_kib = 78,428` from `resource.getrusage(RUSAGE_CHILDREN).ru_maxrss`, plus `rho_child_rss_source` recorded in JSON.
  3. `rho64_route.py` compiles `prototypes/rho64_solver.c` into repo-local `reports/.build/rho64_solver`; no `/tmp` hardcode.
- **Exact behavior unchanged:** deterministic rerun with seed `22` recovered the same `s=4611686021592798297`, `t_hat=1234567`, `1,138,695,161` rho steps, `eq_ok=true`, `orth_ok=true`, `q_in_plane=true`, `t_from_B_ok=true`, same `B_q`/`B_cols`, `lll_steps=127`, `norm_candidates=4`.
- **Receipt:** `reports/s3-64bit-attack.json` SHA-256 `5a4874326d5f260254ecc0475e4935ebc18dd0cf6a2d6aaf681991cbed976c53`; commit `44d13e7`.
