# S3 100x acceptance gate (`s3-100x-acceptance-gate`)

**Referee:** `@sable-proof`
**Task:** `s3-100x-acceptance-gate` (generation 1)
**Date:** 2026-12-20 UTC
**Harness:** `tooling/s3_100x_acceptance_gate.py`
**Receipt:** `reports/s3-100x-acceptance-gate.json`
**Frozen baseline/candidate revision:** `4db063b8dc1576adcc02ea3759137819d7f728f1`

## Verdict

- **Finite correctness and baseline/candidate equality: `Verified`** on the
  declared canonical `p=19/r=13` instance and on the `p=37/r=31` and
  `p=67/r=73` scaling controls. All 21 observable keys match, canonical
  `D/dD/K` hashes match the independent `deep.solve_deep` reference, both
  delivered negative controls fail as required, `no_q_index=true`, and
  repeated/counted passes reproduce identical outputs.
- **Current full-route `>=100x` claim: `Blocked` (not established).** On the
  primary canonical instance the exact F2-adapter ratio is
  `440,167 / 27,702 = 15.889358x`; the same-runner full-route wall ratio is
  `8.383451x` (median-of-3; observed pair range `6.643292x`--`9.010801x`).
  The full-route wall ratio, not the partial F2 count, is the acceptance
  metric when non-F2 work is present.
- **Why an F2-only 100x claim is insufficient:** on the `p=67/r=73` control the
  F2-adapter ratio crosses the target at `12,626,727 / 60,205 = 209.728876x`,
  while the measured full-route wall ratio is only
  `64.758519x` (observed pair range `55.045373x`--`80.032060x`). The batched
  label sums and K-coherence work execute in NumPy/FLINT outside the F2
  adapter counter.
- **Hidden `r^2` status:** the current route still performs `r^2` label-sum
  plane points and `r^2` K-value coherence pairs (`169` each on canonical).
  Both are explicitly in the stage manifest and in wall time, but they are
  not eliminated; an asymptotic/no-hidden-`r^2` claim remains `Blocked`.
- No 256-bit, asymptotic, upstream-parity, or GPU claim is made.

## Frozen full-route denominator and gate rule

The baseline entry is
`4db063b:prototypes/geom_e2e_full.py:solve_public`; the candidate entry is
`4db063b:scripts/s3_b_full_route.py:_scalable_route`. Both receive only
`(p,A,B,P,Q,r)`; `Q` is public input and `t` is never passed to a worker.

### Primary instance

`p=19`, `A=0`, `B=2`, `P=(4,3)`, `Q=(8,1)`, `r=13` (secret fixture scalar
`t=7` is used only by the parent to check the recovered scalar).

### Full-route boundary

The timed solve covers all stages from the public-input call through:
E3 construction/étale checks, norm/frame shifts, frames `C,dC`, K row
generation/RREF, K value+derivative coherence, public point table/plane/B
extraction, label sums and analytic `D,dD`, gradient/ratio groups,
origin/`To`/rank, recovery, `[t_hat]P=Q`, and all fixed observable/check
fields. Module imports, F2 warm-up, fixture construction, negative-control
runs, archive extraction, and JSON serialization are outside the timed solve.

### Exact adapter denominator (supporting, not complete)

One F2 adapter call is one unit (`base.F2.mul/add/sub/inv/scale`). On canonical:

| unit | baseline | candidate (4db063b route) | ratio |
|---|---:|---:|---:|
| `mul` | 312,981 | 19,444 | 16.096534x |
| `add` | 82,126 | 2,128 | 38.593045x |
| `sub` | 12,392 | 5,377 | 2.304631x |
| `inv` | 1,565 | 166 | 9.427711x |
| `scale` | 31,103 | 587 | 52.986371x |
| **total** | **440,167** | **27,702** | **15.889358x** |

An exact F2-only `100x` target would require an integer candidate total at
most `4,401` (`440,167 / 100 = 4,401.67`). This counter is exact but partial:
direct F_p arithmetic, EC/Python work, NumPy, FLINT, and machine bit costs are
outside the F2 adapter boundary. It cannot alone certify a full-route 100x
claim.

### Same-runner full-route wall denominator

The wall denominator is the median of three uninstrumented warm child passes
on the same host and pinned single-thread environment. Every solver stage and
all Python/F_p/EC/NumPy/FLINT overhead is included. This is the primary
measured full-route scalar when no complete homogeneous exact ledger exists.

For the recorded run:

- canonical baseline: `0.658265 s` median; runs `[0.658265, 0.616367, 0.678352] s`
- canonical candidate: `0.078520 s` median; runs `[0.075282, 0.078520, 0.092780] s`
- `100x` wall threshold: `0.658265 / 100 = 0.006582652 s`
- peak RSS: baseline `47,744 KiB`; candidate `97,252 KiB`
- full-route wall ratio: `8.383451x` (observed pair range `6.643292x`--`9.010801x`)

Wall time is host/run dependent; exact F2 counts and output hashes are
deterministic. An independent replay with `--wall-repeats 1` reproduced every
exact count, output hash, check, and verdict; its wall ratios were `6.737909x`
(canonical), `11.162029x` (`p37/r31`), and `61.531382x` (`p67/r73`), confirming
that timing varies while the current non-100x verdict is stable.

### Gate rule

A full-route `>=100x` claim passes only if:

1. baseline and candidate run the same public instance with identical inputs;
2. all required exact/observable checks pass, including `[t_hat]P=Q` and the
   negative controls;
3. every full-route stage is present in the scorecard (no dropped or moved
   cost), and any hidden `r^2` work is explicitly counted;
4. the same-runner full-route wall ratio is at least `100x`, **or** a future
   complete homogeneous exact cost ledger covering every stage has ratio at
   least `100x`.

The F2 adapter ratio is a supporting exact check, not a substitute for an
unmeasured full-route stage.

## Recorded run table

All ratios are baseline divided by candidate. RSS is child peak RSS from the
measured process; wall is the median of three clean uninstrumented passes.

| fixture | baseline F2 | candidate F2 | F2 ratio | baseline wall (s) | candidate wall (s) | wall ratio (min--max observed pair) | RSS baseline/candidate (KiB) |
|---|---:|---:|---:|---:|---:|---:|---:|
| canonical `p19/r13` | 440,167 | 27,702 | 15.889358x | 0.658265 | 0.078520 | 8.383451x (6.643292--9.010801x) | 47,744 / 97,252 |
| `p37/r31` | 2,485,933 | 188,552 | 13.184336x | 2.331188 | 0.138222 | 16.865477x (13.648293--24.224254x) | 44,996 / 97,172 |
| `p67/r73` | 12,626,727 | 60,205 | 209.728876x | 9.047452 | 0.139711 | 64.758519x (55.045373--80.032060x) | 45,928 / 98,904 |

## Stage scorecard (canonical instance)

The JSON receipt also contains exact per-unit F2 and EC-boundary counts by
stage. Timings below are from the instrumented counting pass and are not used
for the wall ratio.

| stage | baseline evidence | candidate evidence | exact common unit? |
|---|---|---|---|
| E3 construction/étale | `p^2=361` square-table entries and 361 x candidates scanned; 20,288 F2 calls; `0.007216 s` | degree-4 `psi3` factorization; 0 F2 calls; `0.000225 s` | no |
| K solve / row generation | 184 EC-boundary calls; 0 F2 calls; `0.434650 s` | 328 rows, rank 323; 82 EC-boundary calls; 0 F2 calls; `0.044760 s` | no |
| K coherence (value+derivative) | `r^2=169` value pairs, 49 derivative pairs; 0 F2 calls; `0.439104 s` | `r^2=169` value pairs, 49 derivative pairs; 0 F2 calls; `0.002153 s` | no |
| point table/plane/B extraction | inline `r-1` scalar multiplications + 8 linear combinations; `solve_body` EC boundary 347; F2 not separately isolated | 12 table EC additions, 57 total EC additions in `B_extract`, 17 LLL steps, 73 EC-boundary calls; 0 F2 calls; `0.007658 s` | no |
| frames and eval tables | 0 F2 calls; `0.000140 s` | 0 F2 calls; `0.000188 s` | no |
| label sums / analytic D,dD | `r^2=169` points, 81 labels x 4 derivative directions per point; inline in `solve_body` (419,879 F2 calls include origin/To/rank/gradients/recovery) | `r^2=169` points, 3 batched sums, 0 batch F2 calls, 337 analytic-D/dD F2 calls; `0.000846 s` | no |
| origin, To, rank, gradients, recovery | 13 line points; 81^2=6,561 To entries and rank-matrix entries; combined inline `solve_body` 419,879 F2 and 347 EC boundary calls | 13 line points; 6,561 To/rank entries; 780 frame-eval F2 calls, 26,585 route-body F2 calls, 14 recovery EC-boundary calls; 0 recovery F2 calls | no |

`homogeneous_exact_operation_total_complete=false`. Every stage is represented
in the manifest and every stage's runtime is included in the full-route wall,
but the existing counters use heterogeneous units (F2 calls, EC-boundary
calls, structural pair counts, NumPy/FLINT wall).

### Hidden `r^2` work

- Both entries evaluate `r^2` label-sum plane points (`169` at canonical) and
  `r^2` K-value coherence pairs (`169` at canonical).
- The candidate's batched label sum has **zero F2-adapter calls** despite doing
  the `r^2` loop in NumPy; the baseline's inline fan-out has a large F2 count.
  This is why an F2-only ratio can be misleading at larger `r`.
- Prior independently replayed `18550eb` stage profile (see
  `reports/s3-15bit-stage-profile-verify.md`) measured `p=16477/r=16693` route
  wall `166.84 s` with `label_sums` `146.9537 s` committed / `154.3305 s` fresh
  (`~96.5%` of measured profile stages, `~92%` of route wall; empirical label
  growth exponent `2.13`--`2.17`). Its profile omits `To`/rank/recovery, so the
  full-route residual is also recorded there.
- `c2ca4d2` contracts the declared `H=40` ball (`37` points to `21` Fseries
  keys), not the full `[0,r)^2` plane box; it is not part of `4db063b`'s full
  route denominator and carries no 100x claim. It must be integrated and
  re-measured through this gate before counting toward a full-route ratio.
- `5b27fdb` upstream parity compares the six-line formal verification task, not
  ECDLP recovery; it is not mixed into the 100x denominator.

## Exact checks, hashes, and negative controls

- All 21 observable keys equal on all three fixtures. Candidate output SHA-256
  (baseline identical): canonical
  `01fa07cd1ce82d9f814f5eaab3a7d66e1dcdf94ab7d4989017b906a1f7cf8246`;
  `p37/r31`
  `bd93d64b486a5cccf9ff7e016885d010f5aad3faa0fb38ccf3e4e2873933c01e`;
  `p67/r73`
  `269930d8ea124e289eccbe823a2d5c91b6aa2e6d85c2e5d629d8e9f7777d9d76`.
- Canonical candidate versus independent `deep.solve_deep` reference:
  - `D`: `4ab82bff45e134b2c794922f6c4f3db4c220b240df63995405613d1c6b511045`
  - `dD`: `dafce5e159bbfbd7dfd142f302923c5802d217d70c9a89acb4da5809afab0ea6`
  - `K`: `7fc2d26972a0894984ffcc970779d9bb903fbafca59ebbc7a040f3009a04e5f3`
- All fixtures have `t_hat` equal to the fixture scalar, `eq_ok=true`,
  `ok=true`, `point_table_q_index=null`, `K_bad_pairs=0`,
  `derivative_bad_pairs=0`, and `no_q_index=true` for the route.
- Negative controls: both baseline and candidate return `ok=false` for
  `negative_nonisotropic` and `negative_mu`. Candidate non-isotropic keeps
  `t_hat=7`/`eq_ok=true` while `ok=false` and `zeros=65`; baseline
  non-isotropic has `t_hat=null`, `eq_ok=false`, `zeros=9`. Both `negative_mu`
  runs have `zeros=65` and `ok=false` (baseline `t_hat=null`; candidate
  `t_hat=7`, `eq_ok=true` because the mutation is in the check flag).
- Instrumented vs uninstrumented runs and three timed repeats reproduce
  identical outputs on every fixture (`instrumentation_two_pass_equal=true`,
  `timing_repeat_outputs_equal=true`).

## Receipt and replay

- Harness SHA-256:
  `2fdb5538228f987fda886e091628c6892e33d392e6c269d2381e7d3312854525`
- Frozen fixture-set SHA-256:
  `a0b5cc98c3789cfdb63cda5e76ec867f1c48e0a94995814208993083cab498d5`
- JSON receipt SHA-256:
  `348c5777e5f3fdcafb9e1d6cf5d9409dbaa2e4539eb7a7f24bd7afc7a60f4822`
- Tool versions: Python `3.14.10`, NumPy `2.5.5`, python-flint `0.9.0`,
  SymPy `1.14.0`; single-thread environment pinned as in the receipt.
- Source files hashed in the receipt: `geom_e2e_prototype.py`,
  `geom_e2e_full.py`, `deep_compress_probe.py`, `s3_b_full_route.py`,
  `s3_scalable_b.py` (all `4db063b`).

Replay from clean git archives (the harness materializes them itself):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  tooling/s3_100x_acceptance_gate.py \
  --baseline-rev 4db063b8dc1576adcc02ea3759137819d7f728f1 \
  --candidate-rev 4db063b8dc1576adcc02ea3759137819d7f728f1 \
  --wall-repeats 3 \
  --write-json /tmp/s3-100x-acceptance-gate.json
```

For a future candidate, keep the baseline revision fixed and point
`--candidate-rev` at the new commit (or pass separate `--baseline-root` and
`--candidate-root` archives). The gate exits `0` for a structurally valid
`Blocked` result; inspect `checks.full_route_100x_pass` and `verdict`.

## Evidence needed to flip the 100x verdict

1. A fresh candidate at the same public instance with all 21 keys, canonical
   `D/dD/K`, `[t_hat]P=Q`, both negative controls, and `no_q_index` passing.
2. A complete stage manifest with no dropped/moved stage; previously
   unwrapped F_p/EC/NumPy/FLINT work explicitly counted or included in wall.
3. Same-runner full-route wall ratio `>=100x`, or a complete homogeneous exact
   operation ledger with ratio `>=100x`. For the canonical F2 supporting unit,
   candidate total must be `<=4,401`.
4. Clean replay on canonical plus scaling controls. Any asymptotic or
   no-hidden-`r^2` claim additionally requires elimination or proof of the
   `r^2` label-sum and K-coherence stages; the current finite instances alone
   do not prove that.
