# Independent verification — `s3-budgeted-ladder-independent-verify` (`41c152a`)

**Referee:** `@sable-proof`
**Task:** `s3-budgeted-ladder-independent-verify` (generation 1)
**Target:** kappa-quill `41c152afd5cb0c1218074cc742e169e21dc180f4`
(`s3-budgeted-ladder-replay: independently replay 0bdadde and 44d13e7`)
**Clean archive:** `/tmp/sable-proof-swarm8/budget-41c152a`, fresh
`git archive 41c152a`; no candidate edits before execution.
**Date:** 2026-12-20 UTC

## Verdict

`Verified` for the finite replay and corrected 64-bit component:
all seven Sage-validated curves are valid, the fresh budget run reproduced
the finite stochastic behavior (`52b/60s`, `60b/300s`, 64b timeout), and
the 64-bit component reproduced the exact committed deterministic fields
(`rho_steps=1,138,695,161`, `t_hat=1,234,567`, 20 deterministic fields
equal). No claim of a hard ceiling is accepted: the original `52b/56b`,
`41c152a` report's `56b/60b`, and this replay's `52b/60b` are independent
single-seed Pollard-rho observations. No 100x, asymptotic, or 256-bit
claim is established.

One scope note is preserved: the budget ladder script in `41c152a` still
hard-codes `BINARY = /tmp/rho64_solver_budget` and reuses an existing
`/tmp` binary; only the 64-bit component driver `rho64_route.py` builds the
repo-local `reports/.build/rho64_solver`. The fresh `41c152a` 64-bit replay
and canonical binary hashes are correct; the budget script's `/tmp` path is
a reproducibility limitation, not a mathematical failure.

## Source, archive and curve validation

At `41c152a`:

| File | SHA-256 |
|---|---|
| `scripts/s3_budgeted_recovery_ladder.py` | `711909c2f4c0eb52fa908497f0ec2370ec38406495818965c5f0d5b1b4f81772` |
| `prototypes/rho64_route.py` | `a82b964ab837c5c05e24e5c5f6a72ba1d18f20b3d51633881ca84e4b2f3ee7b4` |
| `prototypes/rho64_solver.c` | `a1690387bdc5eca69e4f4f2c24ee629b62243f4a987e31b8c7ed891317fe028e` |
| `reports/s3-budgeted-ladder-replay.json` | `f772bd32107a88f833d91645cbd1e9253365c7e1ef3c14c29cfc9e7e2dc44d0a` |
| `reports/s3_budgeted_ladder_replay.md` | `711909...` source report read from archive |

The report's deterministic input hashes were reproduced for the relevant
sources; the target tree contains both `0bdadde` (budget ladder) and
`44d13e7` (64-bit receipt fix) ancestry. SageMath `10.10` independently
validated all seven fixtures (`32,40,48,52,56,60,64` bits): `p` and `r`
are prime, `E.order()==r`, declared bit lengths match, `[r]P=O`, and
`P!=O`. No curve validation failure occurred.

## Fresh budget-ladder replay

In the fresh `41c152a` archive, with pinned
`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1`:

```bash
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  scripts/s3_budgeted_recovery_ladder.py
```

The fresh run exited `0`, wall `886.3613 s`, peak child RSS `86,900 KiB`;
fresh ladder JSON SHA-256
`f9b694f530aae987c6f45eec6e667be6ff8fd89dc2493f906fe17d1832afdf7e`
and stdout hash
`78a90be536e1a4b81802f951b315afe46ac474c3a0b96ecf0426e69e4a54c897`.
Per-rung results:

| bits | 60s status / wall | 300s status / wall | steps (pass) | `[t_hat]P=Q` |
|---:|---|---|---:|---|
| 32 | pass / 0.0067 s | pass / 0.0067 s | 28,027 | true |
| 40 | pass / 0.172 s | pass / 0.172 s | 1,163,307 | true |
| 48 | pass / 4.60 s | pass / 4.60 s | 31,477,022 | true |
| 52 | pass / 15.94 s | pass / 15.94 s | 104,456,293 | true |
| 56 | timeout / 60 s | pass / 110.4 s | 665,890,654 | true |
| 60 | timeout / 60 s | pass / 274.71 s | 1,613,614,032 | true |
| 64 | timeout / 60 s | timeout / 300 s | — | — |

Observed maxima: **52 bits / 60 s** and **60 bits / 300 s** (peak RSS
`86,900 KiB`). Every passing row had `rho_verify=1`, `eq_ok=true`,
`orth_ok=true`, `q_in_plane=true`, `norm_candidates=4`, exact HNF/LLL
witness, and a parent-verified `[t_hat]P=Q`. The replay's different maxima
from the committed `41c152a` run (`56b/60s`, `60b/300s`) and original
`0bdadde` run (`52b/60s`, `56b/300s`) confirm single-seed stochastic
variance; the original `52b/56b` values are supported observations, not
hard thresholds.

## Fresh 64-bit component replay

Fresh `rho64_route.py` with public input only (no `t` passed to child):

```bash
python prototypes/rho64_route.py \
  --p 9223372037854778803 --A 0 \
  --P 2956600822393573338 6122711628536858124 \
  --Q 4020367408607334044 2958899958361699228 \
  --r 9223372043186831161
```

Exit `0`; wrapper wall `219.2777 s`, child RSS `82,676 KiB`; output SHA-256
`6624ed6f9588ad242d8751c1e9a6fd75495dd4eab2424ad85fe1fddc86506eb4`.
Deterministic output matched the committed `44d13e7`/`41c152a` fields
exactly: `rho_steps=1,138,695,161`, `plane_target_index=4,611,686,021,592,798,297`,
`t_hat=1,234,567`, `lll_steps=127`, `norm_candidates=4`, `rho_verify=1`,
`eq_ok=true`, `orth_ok=true`, `q_in_plane=true`, `t_from_B_ok=true`, and
identical `B_q`/`B_cols`; no deterministic-field differences. The repo-local
binary `reports/.build/rho64_solver` was created and hashes
`2a82b69b87693a4ed42bb4350e585ce3d5db921df2c84cfa1acf54ad69b3b72c`
(identical to the `/tmp` budget binary used by the older ladder script).
Observed wall/throughput/RSS vary with load from the committed receipt.

Independent negative controls passed as required: wrong scalar (`t+1`)
fails `[t]P=Q`, wrong point (`Q+P`) fails, and a perturbed `B` column fails
orthogonality/norm checks.

## Limitations and verdicts

- Pollard-rho is `O(sqrt r)` expected steps; ceilings are stochastic
  single-seed wall observations, not hard bounds.
- The budget ladder retains `/tmp/rho64_solver_budget`; its deterministic
  binary content matches the repo-local binary, but path portability is not
  fully fixed in that script.
- These are finite matched-order fixtures through 64 bits; no 128/256-bit,
  asymptotic, or 100x claim. Full 21-key geometric invariant checks were not
  rerun above the 9-bit ladder in this task.
- All passing rows preserve exact HNF/LLL, plane witness, `[t_hat]P=Q`,
  and `rho_verify`; no counterexample found.

**Per-claim verdicts:** Sage curves and finite ladder replay **Verified**;
stochastic ceiling observation **Verified, single-seed only**; 64-bit
component exact fields and repo-local binary **Verified**; 100x/256-bit /
hard-ceiling claims **Supported or Refuted-by-variance as stated**.
