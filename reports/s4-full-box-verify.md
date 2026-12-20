# Independent audit — `s4-full-box-verify` (`70f9cfa`)

**Referee:** `@sable-proof`
**Task:** `s4-full-box-verify` (generation 1)
**Target:** `70f9cfa` (`bd1af32` full-box script + receipt; route comparator `4db063b`)
**Date:** 2026-12-20 UTC
**Probe:** `tooling/s4_full_box_referee_probe.py`
**Receipt:** `reports/s4-full-box-verify.json`

## Verdict

`Verified` for the declared finite full `[0,r)^2` 81-coordinate Fseries table
on `p=19/r=13`, `p=37/r=31`, `p=67/r=73`, and `p=313/r=349`: exact point/key
counts, exact `D/dD` and analytic `c/alpha/beta` parity against `4db063b`,
exact K4_E checks (exhaustive for `r<=31`, candidate + fresh-seed samples for
`r>31`), 96 factor actions per curve, all negative controls, and
`r2_traversed=true` / `sub_r2_work=false`.

The independent probe reproduced every non-timing candidate JSON field with
**zero discrepancies**. The candidate's `70f9cfa` script replayed to exit `0`;
the committed and replay JSON differ only in wall/RSS fields.

Limits are preserved: this is a finite four-curve check, not a sub-`r^2`
algorithm, dense 81-coordinate `K4` matrix, terminal-to-`U_{1,0}` Fseries
square-root recursion, `Lp[1/2,O(1)]`, `100x`, or 256-bit claim.

## Fresh archive and candidate replay

Clean extraction:

```bash
ARCH=$(mktemp -d /tmp/sable-s4-fullbox-70f9cfa.XXXXXX)
git archive 70f9cfa | tar -x -C "$ARCH"
```

Command in the archive:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  prototypes/formal_fseries_full_box.py
```

- Exit `0`; parent wall `15.826270 s`; script-reported wall `15.382007 s`;
  peak RSS `916,904 KiB` (parent child RSS and JSON agree).
- Replay JSON SHA-256:
  `f356143754b21199b3a165006498ddeb242e5a3a711dcab3d5953ad90eece253`
- Committed JSON SHA-256:
  `9bafff94e8a57233d128b650b82bdf80e2033c072db944c0331e1afe618e08b1`
- Recursive non-timing comparison (ignoring `wall_seconds`,
  `peak_rss_kib`, `route_wall_seconds`): **equal**.

## Independent probe

The probe does not import `formal_fseries_full_box.py` for its arithmetic. It
uses the pinned `check_formal` frames/lifting and `4db063b` route primitives,
then recomputes the full box with an independent balanced tensor contraction,
checks support keys with exact Python sets, and checks `K4` and the frame
bridge directly.

Command:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  tooling/s4_full_box_referee_probe.py \
  --root "$FRESH_ARCHIVE" \
  --candidate-json /tmp/s4-fullbox-candidate-committed.json \
  --fresh-seed 20261220 --fresh-pairs 512 --chunk 4096 \
  --write-json reports/s4-full-box-verify.json
```

Result: exit `0`; probe wall `8.528135 s`; peak RSS `175,340 KiB`; status
`Verified`; all checks true; `discrepancies=[]`.

## Exact counts and parity

`r2_traversed` is verified by the independent probe processing exactly `r^2`
plane points in every row. `support_keys` are the number of distinct
`(T,Y) = (4(h^2+j^2), 2(h+j))` keys; the roughly-half ratio is a grouping
effect, not a sub-`r^2` evaluation.

| curve | p/r | points `r^2` | support keys | unique T/Y | keys/points | value+dD terms `405r^2` | tensor F2 muls `5*117r^2` | D/dD/analytic | route F2 | t_hat / route ok / no_q |
|---|---:|---:|---:|---:|---:|---:|---:|---|---:|---|
| canonical | 19/13 | 169 | 91 | 83/25 | 0.538462 | 68,445 | 98,865 | exact | 27,702 | 7 / true / true |
| larger | 37/31 | 961 | 496 | 408/61 | 0.516129 | 389,205 | 562,185 | exact | 188,552 | 12 / true / true |
| larger | 67/73 | 5,329 | 2,701 | 2,023/145 | 0.506849 | 2,158,245 | 3,117,465 | exact | 60,205 | 3 / true / true |
| larger | 313/349 | 121,801 | 61,075 | 39,540/697 | 0.501433 | 49,329,405 | 71,253,585 | exact | 283,078 | 17 / true / true |

For each curve the independent full box produced exact `D` and four `dD`
arrays equal to `route._scalable_route` output; `D`, `dD`, `c`, `alpha`, and
`beta` also exactly match the independent `deep.analytic_dl` reconstruction.
`K_rank=323`, `K_rows=328`, `B_orthogonal=true`, plane membership witness
present, and both route negative mutations return `ok=false` on every curve.
The F2 route totals equal the candidate JSON values exactly.

The candidate's `f2_tensor_muls_formula` `117` matches its sequential
left-fold tensor routine (`9 + 27 + 81`); it is an implementation formula,
not a minimal lower bound (balanced pairing uses `9 + 9 + 81 = 99` per
channel). The route F2 counts are separate and unchanged by this distinction.

## K4_E and 81-coordinate factor checks

For every curve, `K4_E` has shape `[225, 2025]` and `455,625` entries.

| curve | exhaustive? | candidate pairs | fresh-seed pairs | all exact? | plane pairs | factor actions | shift negative |
|---|---|---:|---:|---|---:|---:|---|
| canonical | yes | 169 | 0 (r^2 exhaustive) | yes | 24 | 96/96 | detected |
| larger 37/31 | yes | 961 | 0 (r^2 exhaustive) | yes | 24 | 96/96 | detected |
| larger 67/73 | no | 62 | 512 | yes | 24 | 96/96 | detected |
| larger 313/349 | no | 62 | 512 | yes | 24 | 96/96 | detected |

The candidate's deterministic 62-pair sample was independently reconstructed
and checked exactly. The additional 512-pair fresh-seed samples (seed
`20261220`) also passed. The negative sum-index shift differed in all 8 tested
pairs on every curve. For `r>31`, K4_E remains sampled, not exhaustive.

## Frame bridge, negative controls, and traversal accounting

- Independent frame bridge checked `r^2` points per curve and found every
  `fac * tensor(C_route[us])` equal to `tensor(C_cf[us])`:
  `169/169`, `961/961`, `5329/5329`, `121801/121801`.
- Dropping the common `fac` changed `130`, `827`, `4816`, and `116813`
  point frames respectively, so the negative control is non-vacuous.
- Omitting the last point changed the full-box sum on all curves; the
  independent probe also tested a midpoint omission and detected it on all
  curves (the candidate's control only tests the last point).
- Every plane point satisfied `sum(us^2) % r == 0` and every `fac` was
  nonzero (zero isotropic failures).
- The independent traversal visited exactly `r^2` points and directly
  accumulated `5 * 81 * r^2` point-label terms (`68,445`; `389,205`;
  `2,158,245`; `49,329,405`). The candidate's `r2_traversed=true` and
  `sub_r2_work=false` fields are correct. `support_keys < r^2` is a key
  aggregation, not a work reduction.

## Discrepancies and limits

- **No candidate JSON/report discrepancy** in the audited fields. Replay
  wall/RSS variation is expected and is not a semantic discrepancy.
- The candidate script does not explicitly assert `sum(us^2) % r == 0` in
  `full_box_table`; independent checks found zero failures on all four
  curves, so no observed defect.
- The candidate's omission control covers only the last point; the
  independent midpoint control also passes, but the control remains a
  non-vacuity check rather than a theorem.
- `K4_E` is built from the pinned `check_formal` tensor lifting; the audit
  verifies its action and factor decomposition, not an independent
  re-derivation of the pinned upstream lifting routine.
- No dense 81-coordinate `K4` matrix is materialized; only the factorwise
  product action is checked. No terminal-to-`U_{1,0}` Fseries square-root
  recursion is executed by `70f9cfa`.
- No `Lp[1/2,O(1)]`, asymptotic, `100x`, or 256-bit claim is made.

## Hashes

- `prototypes/formal_fseries_full_box.py`:
  `25fa0aae863b201735f913344a791ba239d0cd68b0d9049b5c8e257926f14187`
- `prototypes/formal_theta_interval_engine.py`:
  `2626ddbd5e4b9745abbdf025bed54ce2d47ea4e9c05ef63e78465eadac9b1c77`
- `artifacts/prime-field-formal-source/check_formal.py`:
  `39043baa746db8a3e0921603735b1e6fe252eb78a9cf14ccff4b992d1ebf1cd7`
- `scripts/s3_b_full_route.py`:
  `61c7ce2f7aafa330f025b32588dbf0a8f77a5b6c303d579fa38175ee22914ee9`
- `artifacts/prime-field-formal-source/formal.tex`:
  `ef3a31eb9df20a422c3653692ce64539f1518e712873fd3b0e975bb050ab3728`
- Candidate JSON committed:
  `9bafff94e8a57233d128b650b82bdf80e2033c072db944c0331e1afe618e08b1`
- Probe receipt JSON:
  `7d18c5a72b47791c1ee6dc9cab687f352fa7b50b37549fc36081b9d3b654a1c0`
- Probe source:
  `cc71c1ec3b8060882ce2927e4c901014d31e4ff90885ea3d628b06f645b85983`

Tool versions: Python `3.14.10`, NumPy `2.5.5`, python-flint `0.9.0`,
SymPy `1.14.0`; single-thread environment was pinned for both candidate and
probe runs.
