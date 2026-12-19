# S3 Modal runner (`s3-modal-runner`)

**Status:** `Verified` for the local warm in-process smoke and cold child
smoke on the accepted 6-bit rung (`p=37/r=31`); **Blocked** for actual Modal
execution because Modal CLI and Python package are absent on this host (no
installation or spend performed). No large-p, 100x, asymptotic, or 256-bit
claim.

## Architecture frozen / inputs

The runner consumes the accepted architecture interfaces from kappa-quill
`c55a39a` (copied into this branch so a fresh archive is self-contained):

- `prototypes/structure_solver.py` — public-input child CLI;
- `prototypes/ladder_route.py` — scalable exact `norm_W` for ladder rungs;
- `prototypes/structural_probe.py` — exact structural route;
- `prototypes/deep_compress_probe.py`;
- `scripts/s3_bit_ladder.py` — `RUNGS` table and child invocation;
- `reports/s3-bit-ladder.json` — accepted 16/16 ladder receipt
  (`sha256 28fd177f158d676393faabf63dbebb0906887eb575bc4681c0aa26ed15139655`).

The smoke rung is the smallest accepted rung: `p=37`, `A=5`, `B=11`,
`P=(0,14)`, order `r=31`, fresh `t` generated outside the solver
(`t=19`, `Q=(21,4)`), with public inputs only passed to the solver.

## Runner contract and Modal config

`scripts/s3_modal_runner.py` supports:

- `--mode local`: warm in-process solver call + cold child measurement;
- `--mode modal`: runs the same smoke through Modal if `modal` imports;
  otherwise writes an exact blocked receipt;
- `--mode plan`: prints the committed plan from
  `configs/s3-modal-runner.json`.

The Modal plan is bounded smoke-only: image `python:3.14-slim`, packages
`python-flint==0.9.0`, `numpy==2.5.5`, `sympy==1.14.0`, `cpu=1.0`,
`memory_mib=1024`, `timeout_seconds=60`, `concurrency_per_rung=1`, no GPU,
single-thread env variables, and full repo added at `/app`. The runner adds
`/app/prototypes` and `/app/artifacts/prime-field-formal-source` to
`sys.path` inside the remote function and calls `ladder_route.solve_public_ladder`.
No Modal run is allowed over smoke limits without chair approval.

The warm contract is explicit: THE timer covers **only** the in-process solver
call (`ladder_route.solve_public_ladder`); `t` generation, `Q` computation,
imports, verification, and cold startup are excluded. The parent independently
verifies `[t_hat]P=Q` and reports cold CLI wall separately.

## Local smoke result (`reports/s3-modal-smoke.json`)

Command:

```
source /home/majorplayer/Projects/owf-curve-setup/env.sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  scripts/s3_modal_runner.py --mode local --seed 20261219
```

Recorded run (Python 3.14.10, NumPy 2.5.5, python-flint 0.9.0, SymPy 1.14.0):

- warm in-process solver calls: 3 samples, median `0.1569 s`
  (first call `0.1665 s`; the exact timer scope is solver call only);
- cold child: `rc=0`, wall `0.3192 s` (startup included, reported separately);
- exact checks: `ok=true`, `eq_ok=true`, parent `[t_hat]P=Q`,
  `t_hat=19`, `zeros=65`, `simple=32`, `multi=33`, `ratio_groups=4`,
  `rank_To=16`, `K_bad_pairs=0`, `derivative_bad_pairs=0`, psi3 squarefree,
  étale x-roots 4 / geometric 9, `B_zero_ok=true`, `norm_ok=true`;
- peak RSS `52,268 KiB`; no Modal request or spend occurred.

## Exact Modal blocker

Checked on host before writing this receipt:

- `python -m pip show modal` → not installed in
  `/home/majorplayer/Projects/owf-curve-setup/.venv`;
- `command -v modal` → no CLI on `PATH`;
- no `~/.modal`/`modal.toml` config and no `MODAL_TOKEN_ID` or
  `MODAL_TOKEN_SECRET` environment variable.

`--mode modal` therefore returns `mode="modal-blocked"`,
`status="Blocked: modal Python package unavailable"` with
`ModuleNotFoundError: No module named 'modal'`, preserving the local smoke
measurements and plan. Installing Modal or authenticating an account requires
explicit chair/user authorization; no unbounded spend.

## Artifacts / hashes

- `configs/s3-modal-runner.json` sha256
  `b6b86938e8c38ce29678c4f3e4fdc0d4219ba81ca90671cf850129a417d52d7d`;
- `scripts/s3_modal_runner.py` sha256
  `79b294ce1be3250d9c3b43a13acfdd55b44dc4bb929d2ae9eb84e239fbe488e8`;
- `reports/s3-modal-smoke.json` sha256
  `d152c516aac350dd936a840dcc1c36c863962b944e108a9d57abfbafdca3d207`;
- `reports/s3-bit-ladder.json` sha256
  `28fd177f158d676393faabf63dbebb0906887eb575bc4681c0aa26ed15139655`;
- `prototypes/ladder_route.py` sha256
  `31340a81b3099aab3bb7142bb9e505db34e7ef4521e83e49c45ab416db6b88a5`;
- `prototypes/structure_solver.py` sha256
  `37fdca683c2e3ec2f5cdcef8790c79e8c5357a93f64c6c8e285d557b551d72bd`.

Limits: finite `p=37/r=31` smoke only; no `>=10k` amortized benchmark was run
here (sable-proof owns `s3-amortized-benchmark`); no large-p/256-bit/asymptotic
claim; `t` is generated outside the solver and the solver receives only
`(p,A,B,P,Q,r)`; Modal wall/cost is unmeasured because auth/tooling is absent.
