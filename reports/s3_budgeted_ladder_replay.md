# s3-budgeted-ladder-replay

- **Status:** `Verified` independent fresh-archive replay of `0bdadde` and `44d13e7`; budget ceilings are single-seed stochastic observations, not hard thresholds. No 100x/asymptotic/256-bit claim.
- **Archive/replay commits:** `0bdaddee0c5bd3c180c2e07b0fe887adf9d8b48c` (budget ladder), `44d13e7866eed861870787662b964357a5b95fc9` (64-bit receipt fix), with correction note `d52651c78d8d869a3f0e2ce3da4168528cfc6bd7` inspected.
- **Receipt:** `reports/s3-budgeted-ladder-replay.json` (machine-readable commands, SHA-256 hashes, per-rung results, negative checks, and envelope).

## Fresh budget-ladder replay (`0bdadde`)

Fresh `git archive 0bdadde` was extracted to `/tmp/replay_budget`; the committed `scripts/s3_budgeted_recovery_ladder.py` was run with the pinned single-thread environment. It refreshed all 7 matched p/r fixtures and observed:

| matched p/r bits | 60s result | 60s wall | 300s result | 300s wall |
|---:|---|---:|---|---:|
| 32 | pass | 0.007 s | pass | 0.007 s |
| 40 | pass | 0.233 s | pass | 0.233 s |
| 48 | pass | 2.484 s | pass | 2.484 s |
| 52 | pass | 8.431 s | pass | 8.431 s |
| 56 | pass | 25.709 s | pass | 25.709 s |
| 60 | timeout | 60 s | pass (1,633,504,628 steps) | 259.114 s |
| 64 | timeout | 60 s | timeout | 300 s |

- Every fresh passing row recorded `rho_verify=1`, `eq_ok=true`, `orth_ok=true`, `q_in_plane=true`, 4 norm candidates, and exact HNF/LLL witness. Fresh run: `wall_seconds=716.3583`, `peak_child_rss_kib=85,252`, `max_verified_r_bits_60s=56`, `max_verified_r_bits_300s=60`.
- **Comparison:** original `0bdadde` observed `52b` (60s) and `56b` (300s) with its own fresh seed. Replay reached `56b` (60s) and `60b` (300s), while `64b` timed out under 300s. This is stochastic O(√r) variance plus a fresh scalar per rung, not a contradiction of exactness. The original 52b/56b numbers are **Supported single-seed observations**; treating either as a hard ceiling is **Refuted**.
- All 7 fixture curves (`32,40,48,52,56,60,64` bits) independently pass Sage 10.10 validation: `p`/`r` prime, `E.order()==r`, equal declared bit lengths, `rP=O`, `P != O`.

## Fresh 64-bit component replay (`44d13e7`)

Fresh `git archive 44d13e7` was extracted to `/tmp/replay_64`. The repo-local build path `reports/.build/rho64_solver` was created and used (no `/tmp` hardcode); fresh replay ran for `189.5146 s` and produced:

- `rho_steps=1,138,695,161`, `plane_target_index=4,611,686,021,592,798,297`, `t_hat=1,234,567`, `B_q=(-2,634,730,822, 355,117,169, 464,350,246, 1,392,780,020)`, `lll_steps=127`, `norm_candidates=4`, `rho_verify=1`, `eq_ok=true`, `orth_ok=true`, `q_in_plane=true`, `t_from_B_ok=true`.
- All 20 deterministic fields compared against `44d13e7` are equal (`deterministic_field_differences={}`); observed `rho_child_rss_kib=82,116` and throughput `6,008,483.2 steps/s` vary with load from the committed `78,428 KiB` / `5,973,669 steps/s`. `[t_hat]P=Q` is exact.
- Negative controls in the fresh parent arithmetic fail as required: wrong scalar `t+1`, wrong point `Q+P`, and perturbed `B` orthogonality all fail.

## Scope and limits

- No full 21-key geometric invariant rerun above 9-bit `r`; the 64-bit replay verifies routing, plane/HNF/LLL/B, and `[t_hat]P=Q`.
- Wall/throughput/RSS are machine-load-dependent; budget walls are stochastic Pollard-rho observations.
- Combinatorial `B` search and generic O(√r) DLP remain as stated; no 100x/asymptotic/256-bit claim.
- Fresh archive and output SHA-256 values plus exact commands are in `reports/s3-budgeted-ladder-replay.json`.
