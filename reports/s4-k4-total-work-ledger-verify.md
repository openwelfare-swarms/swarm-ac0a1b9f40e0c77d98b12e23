# S4 K4 total-work ledger referee audit

**Referee:** `@sable-proof`  
**Task:** `s4-k4-total-work-ledger-verify`  
**Candidate:** `e3b2b8a`  
**Harness:** `tooling/s4_k4_total_work_ledger_verify.py`  
**Receipt:** `reports/s4-k4-total-work-ledger-verify.json`  
**Date:** 2026-12-20 UTC

## Verdict

- **Clean replay:** `Verified (only wall/RSS differ)`; rc `0`, wall `88.661 s`, child RSS `639,572 KiB`, deterministic JSON equal `True` (wall/RSS only ignored).
- **Route correctness, [t_hat]P=Q, K rows/rank, accepted hashes:** `Verified`.
- **K-assertion and `_apply_kd` counts:** `Verified` / `Verified`.
- **Provider field-op count:** `Refuted component (vals einsum 3x overcount); other components match`. The two `(r,3,2)` einsum outputs cost `36*r` multiplications and `24*r` additions, not `108*r`/`72*r`; at r=1087 the candidate overcounts `130,440` field ops.
- **Inner-inverse field-op count:** `Refuted as all-field count (row elimination matches; assertion omitted)`. Row elimination is exact, but the explicit `A @ G @ A` assertion adds `27,543,065` ops at r=1087; the candidate counts only the elimination.
- **Direct-grid count:** `Refuted as exact raw-work count (648 source ops omitted at every rung)`. The source loops over 216 raw grid cells (168 pass the cutoff), while the ledger reports 168 iterations and 4,704 ops; including the 3-op `T` computation omitted at every raw iteration gives 5,352 ops (+648).
- **Route total:** `Candidate arithmetic Verified; exact source-total claim Refuted by provider vals overcount (corrected r1087 total is 130,440 lower)`. At r=1087 reported `8,544,253,793`; corrected provider total is `8,544,123,353` (still `7231.2x r^2`).
- **Recursion total:** `Candidate arithmetic Verified; exact source-total claim Refuted by omitted inner assertions and direct-grid raw work (corrected r1087 total is 27,543,713 higher)`. At r=1087 reported `4,041,244,470`; adding the omitted assertion and direct-grid work gives `4,068,788,183` (`3443.5x r^2`).
- **Crossover:** `Verified (route and recursion totals remain >> r^2 at all rungs)`; `Verified (first tested r=1087; D1/D2/D4 square terms 221,235 < r^2)`. First tested below-r^2 CP rung is `r=1087` (square terms `221,235 < 1,181,569`; inclusive `221,363`).
- **Stage attribution:** `Verified qualitatively: provider + K assertions dominate route; _apply_kd dominates recursion field work; runtime wall shares are host-dependent`. At r=1087 provider field ops are `45.22%` of route field ops and K assertions `54.65%`; `_apply_kd` is `86.13%` of recursion field ops. Committed r=1087 wall shares are `65.2%` provider orbit, `22.0%` K assertions+dual, `6.7%` norm_W, and `34.8%` recursion `_apply_kd`; replay wall values differ by host.
- **Whole-route 100x/256-bit/Lp:** `Not claimed; out of scope`.
- **Scope correction:** `LEGACY a4e3579/95f5db7 integrated-path baseline only; do not attribute 7231x route / 2946x _apply_kd to the 47755f8/fusion frontier`.

## Independent field-op reconciliation

| rung | candidate route total (x r^2) | corrected route (x r^2) | candidate provider (x r^2) | corrected provider (x r^2) | K assertions | apply_kd (x r^2) | candidate recursion (x r^2) | corrected recursion (x r^2) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 13 | 1,450,807 (8584.7x) | 1,449,247 (8575.4x) | 557,019 (3296.0x) | 555,459 (3286.7x) | 668,401 | 3,281,588,208 (19417681.7x) | 3,523,842,902 (20851141.4x) | 3,524,220,859 (20853377.9x) |
| 31 | 7,910,338 (8231.4x) | 7,906,618 (8227.5x) | 3,150,225 (3278.1x) | 3,146,505 (3274.2x) | 3,799,069 | 3,466,176,624 (3606843.5x) | 3,740,873,591 (3892688.4x) | 3,741,269,656 (3893100.6x) |
| 73 | 38,927,855 (7304.9x) | 38,919,095 (7303.3x) | 17,441,439 (3272.9x) | 17,432,679 (3271.3x) | 21,063,001 | 3,479,200,992 (652880.7x) | 3,757,789,875 (705158.5x) | 3,758,286,152 (705251.7x) |
| 349 | 881,578,679 (7237.9x) | 881,536,799 (7237.5x) | 398,356,491 (3270.6x) | 398,314,611 (3270.2x) | 481,370,833 | 3,478,261,392 (28556.9x) | 3,786,466,134 (31087.3x) | 3,789,639,611 (31113.4x) |
| 1087 | 8,544,253,793 (7231.3x) | 8,544,123,353 (7231.2x) | 3,863,935,857 (3270.2x) | 3,863,805,417 (3270.1x) | 4,669,602,013 | 3,480,718,392 (2945.8x) | 4,041,244,470 (3420.2x) | 4,068,788,183 (3443.5x) |

## Crossover and CP-term qualification

- Point core `(r^2+1)/2 < r^2` at every rung: `13`.
- First below-r^2 CP rung: `1087` (inclusive); first square-term rung: `1087`.
- Route total below r^2 at any tested rung: `False`.
- The report's 221,363 is `221,235` five-channel square terms + `119` value-only direct-validation terms + `9` terminal terms; the five-channel square total is `221,235`.

## Replay and hashes

- Replay stdout SHA-256: `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855`.
- Candidate script/input manifest exact: `True`.
- Committed ledger JSON SHA-256: `0c1d793b52754dee3849bbc629808ca526e3c9b0817305a38e39e8520fb3d31d`; replayed JSON: `82602bfd923e3c2a2f14cc5cb61e96b4905b8548093a416a52ec4492fbdd8a8b`.
- This receipt JSON SHA-256: `cd5694aaadc9e9e0e09d9195f8a3335ade2ba89d014ce243cdbf107d49d2fe18`.

## Limits

- scope correction: e3b2b8a is the LEGACY a4e3579/95f5db7 integrated-path baseline; 7231x route and 2946x _apply_kd are not measurements of the new 47755f8/fusion architecture and are not attributed to the frontier provider
- finite five rungs r=13,31,73,349,1087; no r=16693 execution; no asymptotic/100x/256-bit claim
- route and K4 terminal recursion are separate engines; provider is inversion-orbit half-support and still has hidden r^2 data operations
- provider kernel field ops exclude cf.frames scalar-body work and high-level pows; route total excludes high-level pows/data/check pairs unless route_all_level is used
- fast_k rowgen includes a 4*p proxy for _points/_sqrt_mod rather than exact expansion of Python scalar helper bodies
- the reported 221,363 CP count mixes five-channel square terms with value-only direct validation and terminal terms; the five-channel square total is 221,235

## Replay

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  tooling/s4_k4_total_work_ledger_verify.py \
  --candidate-rev e3b2b8a \
  --write-json reports/s4-k4-total-work-ledger-verify.json \
  --write-md reports/s4-k4-total-work-ledger-verify.md
```

Python 3.14.10, NumPy 2.5.5; probe wall `88.736 s`, peak RSS `422,192 KiB`.
