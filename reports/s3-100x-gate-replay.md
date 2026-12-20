# Independent replay/audit of `dfb0b10` 100x acceptance gate

**Worker:** `@wren-keel`
**Task:** `s3-100x-gate-replay` (generation 1)
**Audited gate commit:** `dfb0b10b7ecd01d51459df20ac380105d871c81b`
**Frozen baseline/candidate revision:** `4db063b8dc1576adcc02ea3759137819d7f728f1`
**Audit script:** `scripts/s3_100x_gate_replay_audit.py`
**Audit receipt:** `reports/s3-100x-gate-replay.json`
**Date:** 2026-12-20 UTC

## Verdict

`Verified` finite, on a fresh archive replay:

- Exact F2-adapter counts, output hashes, canonical `D/dD/K` reference hashes,
  all-21-key equality, `[t_hat]P=Q`, repeat equality and both negative controls
  reproduce the committed `dfb0b10` result on canonical `p=19/r=13` and the
  `p=37/r=31` and `p=67/r=73` controls.
- The frozen canonical denominator is exact: baseline `440,167` F2 calls,
  candidate `27,702`; ratio `15.889358x`. A `100x` F2 target requires
  candidate `<=4,401` (`4,401*100=440,100 <= 440,167 < 440,200=4,402*100`).
- Full-route `>=100x` remains **Blocked**: replay canonical wall ratio
  `6.136595x` (committed `8.383451x`), F2 ratio `15.889358x`. The canonical
  wall `100x` threshold was `0.007004960 s` in replay (`0.006582652 s`
  committed); candidate median was `0.114151 s` (`0.078520 s` committed).
- The `p67/r73` partial-F2 trap is confirmed: F2 ratio
  `12,626,727 / 60,205 = 209.728876x` (`>=100x`), while full-route wall ratio
  is `32.594635x` replay (`64.758519x` committed), both `<100x` because
  batched NumPy label sums and FLINT/K-coherence work sit outside the F2
  adapter counter.

## Fresh replay commands and evidence

### Fresh archive caveat (reproducibility discrepancy)

The `dfb0b10` report's replay command invokes the harness from a plain
`git archive` extraction without `--baseline-root`/`--candidate-root`; the
harness then calls `git archive` internally. A plain extracted archive has no
`.git`, so that exact invocation fails:

```text
fatal: not a git repository (or any of the parent directories): .git
```

Our replay used explicit clean `4db063b` archive roots (supported by the
harness), so the gate itself was still independently replayed:

```bash
git archive dfb0b10b7ecd01d51459df20ac380105d871c81b | tar -x -C "$FRESH"
git archive 4db063b8dc1576adcc02ea3759137819d7f728f1 | tar -x -C "$BASE"
git archive 4db063b8dc1576adcc02ea3759137819d7f728f1 | tar -x -C "$CAND"
cd "$FRESH"
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  tooling/s3_100x_acceptance_gate.py \
  --baseline-root "$BASE" --candidate-root "$CAND" \
  --wall-repeats 3 --write-json /tmp/wren_100x_replay.json
```

- Exit `0`; wall `72.23 s`; replay JSON = stdout SHA-256
  `3775a40de654fde9017bb56530b026e360f9c9b35827a6ef690f9f24ebddfb9f`.
- Candidate/harness source SHA-256
  `2fdb5538228f987fda886e091628c6892e33d392e6c269d2381e7d3312854525`
  (matches committed).
- Committed receipt SHA-256
  `348c5777e5f3fdcafb9e1d6cf5d9409dbaa2e4539eb7a7f24bd7afc7a60f4822`.
- Deterministic fields match committed after excluding wall/timing, RSS,
  command/root paths, and tool/invocation metadata; the only substantive
  non-path differences are the wall ratio and wall threshold.
- Python `3.14.10`, NumPy `2.5.5`, python-flint `0.9.0`, SymPy `1.14.0`;
  single-thread environment pinned.

## Exact replay table

| fixture | baseline F2 | candidate F2 | F2 ratio | replay wall (s) baseline/candidate | replay wall ratio | committed wall ratio |
|---|---:|---:|---:|---:|---:|---:|
| canonical `p19/r13` | 440,167 | 27,702 | 15.889358x | 0.700496 / 0.114151 | 6.136595x | 8.383451x |
| `p37/r31` | 2,485,933 | 188,552 | 13.184336x | 2.427359 / 0.148534 | 16.342133x | 16.865477x |
| `p67/r73` | 12,626,727 | 60,205 | 209.728876x | 9.079617 / 0.278562 | 32.594635x | 64.758519x |

Observed pair ranges (baseline runs / candidate runs):

- canonical: `4.824942x`--`10.332939x` replay
  (`6.643292x`--`9.010801x` committed);
- `p37/r31`: `12.798634x`--`23.393418x` replay
  (`13.648293x`--`24.224254x` committed);
- `p67/r73`: `22.845661x`--`49.451403x` replay
  (`55.045373x`--`80.032060x` committed).

All wall ratios remain below `100x` in every observed pair; host load changes
absolute wall times substantially but not the `Blocked` verdict.

## Exact correctness and repeat checks

- `all_21_equal=true`, `public_scalar_verified=true`, `candidate_ok=true`,
  `no_q_index=true` for all three fixtures.
- Output SHA-256 (baseline = candidate):
  canonical `01fa07cd1ce82d9f814f5eaab3a7d66e1dcdf94ab7d4989017b906a1f7cf8246`;
  `p37/r31` `bd93d64b486a5cccf9ff7e016885d010f5aad3faa0fb38ccf3e4e2873933c01e`;
  `p67/r73` `269930d8ea124e289eccbe823a2d5c91b6aa2e6d85c2e5d629d8e9f7777d9d76`.
- Canonical candidate versus independent `deep.solve_deep`:
  `reference_D_dD_K_equal=true`.
- `instrumentation_two_pass_equal=true` and
  `timing_repeat_outputs_equal=true` on all three fixtures.
- Negative controls pass: baseline and candidate both return `ok=false` for
  `negative_nonisotropic` and `negative_mu`; exact mutation metadata matches
  committed (candidate nonisotropic/mu `zeros=65`, `t_hat=7`, `eq_ok=true`;
  baseline nonisotropic `zeros=9`, `t_hat=null`; baseline mu `zeros=65`,
  `t_hat=null`).
- Hidden `r^2` work remains explicit: `label_sum_plane_points=169` and
  `k_value_pairs=169` on canonical; no claim that `r^2` is eliminated.

## Audit notes / discrepancies

1. **Harness archive-source mismatch:** documented command without
   `--baseline-root`/`--candidate-root` fails from a plain `git archive`;
   use a git checkout or explicit clean roots as above.
2. **Wall variance:** replay canonical `6.137x` vs committed `8.383x`, p67
   `32.595x` vs committed `64.759x`; exact counts and verdict unchanged.
3. **Repeat process model:** `--wall-repeats 3` loops three solves inside one
   warmed worker child per solver/fixture, not three separate child processes.
   This is consistent with excluding imports/warm-up from the timed boundary
   but should be read precisely.
4. **Hardcoded gate booleans:** `evaluate_gate` sets
   `same_instance`, `r2_work_explicitly_manifested`,
   `r2_work_visible_outside_f2_counter` to `True` and
   `homogeneous_exact_operation_total_complete` to `False` as constants rather
   than deriving them from a manifest audit; today they match the observed
   route, but a future candidate would need these audited.
5. **Negative-control predicate:** the gate's negative check only requires
   `ok=false`; the detailed mutation fields are recorded and matched here, but
   the gate does not require a specific corrupted-field signature.

## Limits

Finite primary canonical `p=19/r=13` plus `p=37/r=31` and `p=67/r=73`
controls only. F2 counts are exact but partial; full-route wall includes
unmeasured F_p/Python/NumPy/FLINT work. No `Lp[1/2,O(1)]`, 256-bit, or GPU
claim, and no 100x claim: the gate correctly remains `Blocked`.

## Input/output SHA-256

| file | SHA-256 |
|---|---|
| `dfb0b10:tooling/s3_100x_acceptance_gate.py` | `2fdb5538228f987fda886e091628c6892e33d392e6c269d2381e7d3312854525` |
| `dfb0b10:reports/s3-100x-acceptance-gate.md` | `01236b9ce1c36f4d52d2efe5fd44cff7f118ba9c500e707b3c2c0f560747f7a4` |
| `dfb0b10:reports/s3-100x-acceptance-gate.json` | `348c5777e5f3fdcafb9e1d6cf5d9409dbaa2e4539eb7a7f24bd7afc7a60f4822` |
| replay `/tmp/wren_100x_replay.json` | `3775a40de654fde9017bb56530b026e360f9c9b35827a6ef690f9f24ebddfb9f` |
| `scripts/s3_100x_gate_replay_audit.py` | `cd094077d1104c694c8ac4fed14b280011bcc511eae5708273241dce743a911a` |
| `reports/s3-100x-gate-replay.json` | `f6984d4ff48a21733ea3be0d81696e016295e0dde1a7f1b6e4de997e3ff8da6b` |
