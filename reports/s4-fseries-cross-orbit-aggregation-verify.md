# Independent verification of 2205048 cross-orbit aggregation

- **Task:** `s4-fseries-cross-orbit-aggregation-verify`
- **Candidate:** `2205048bef4fc42349bfd5345ab0ac908a63d188`
- **Status:** Verified primary claims with scalar-counter discrepancy: replay/plans/Fp2 counts, p19 Fp2-only 167<169, p37..p15 >r2, p19..p1087 exact route, p15 peer c/g/g1/D/dD + B/K/t_hat, negative controls, H/r2 obstruction, formal 6/6. Refuted: total_fp_scalar_muls is not the executed+setup scalar count. Narrowed: p19 sub-r2 is atomic-Fp2 only; p15 full To/etale route not rerun.
- **Verified:** 2205048 replay deterministic; exact contraction plans and atomic Fp2 counts; p19 167<169 Fp2-only; p37..p15 above r2; exact route through p1087; p15 peer parity/B/K/t_hat; H/r2 obstruction.
- **Refuted/narrowed:** total_fp_scalar_muls is plan-level only, not executed code+table setup; p19 sub-r2 excludes total work; p15 full To/etale not rerun.

## 1. Per-rung metric reconciliation

| curve | r² | reps | Fp2 muls | /r² | Fp2<r² | candidate scalar | executed+setup scalar | H/r² |
|---|---:|---:|---:|---:|---|---:|---:|---:|
| canonical_p19_r13 | 169 | 5 | 167 | 0.988166 | True | 168 | 384 | 8531.314 |
| larger_p37_r31 | 961 | 50 | 3284 | 3.417274 | False | 680 | 865 | 1773.086 |
| larger_p67_r73 | 5329 | 222 | 6669 | 1.251454 | False | 3552 | 3845 | 1475.759 |
| larger_p313_r349 | 121801 | 5075 | 162409 | 1.333396 | False | 81200 | 83992 | 1033.071 |
| larger_p1033_r1087 | 1181569 | 49232 | 1476969 | 1.250007 | False | 787712 | 792061 | 1931.078 |
| p16477_r16693 | 278656249 | 11610677 | 348320319 | 1.250000 | False | 185770832 | 185837605 | 2096.187 |

The `Fp2` column is the declared atomic contraction metric plus the
origin; it excludes orbit-rep loop/setup and is not total field work.

## 2. Exact checks

- Candidate replay and independent counters: `replay_equal=True`; `plans_exact=True`; `fp2_counts_exact=True`.
- No-r² scan / no per-orbit transforms: `True` (free curves build one generic tensor and evaluate one rep per orbit).
- p19 atomic Fp2 below r²: `True` (167<169); p37..p15 remain above r² in this metric.
- Route parity p19..p1087 (B/K/plane/t_hat/[t_hat]P=Q/etale): `True`.
- p15 c/gcomp/g1/alpha/beta/D/dD exact vs `support_route_labels_fast`: `True`; p15 B/K/t_hat checks: `True`.
- Negative controls (origin/table-perturb plus p19 route mutations): `True`.
- Literal Section 4.2 H/r² obstruction recomputed all six rungs: `True`.
- Formal-results exact 6/6: `True`.

## 3. Scalar-counter reconciliation

The candidate's `total_fp_scalar_muls` is the sum of its plan-level
`scalar_muls` fields, but it is not the exact scalar-operation count of
the executed evaluator/table setup.  Exact per-rung values:

| curve | candidate JSON | executed per-rep | contract-table setup | executed+setup |
|---|---:|---:|---:|---:|
| canonical_p19_r13 | 168 | 72 | 312 | 384 |
| larger_p37_r31 | 680 | 740 | 125 | 865 |
| larger_p67_r73 | 3552 | 3552 | 293 | 3845 |
| larger_p313_r349 | 81200 | 81200 | 2792 | 83992 |
| larger_p1033_r1087 | 787712 | 787712 | 4349 | 792061 |
| p16477_r16693 | 185770832 | 185770832 | 66773 | 185837605 |

p19 group plans count 8 per nonunit group while `_eval_contract` uses
2; p37 counts scale -1 groups as zero while the code multiplies them;
all rows exclude parity/W-state precompute table scaling and `_setup`.
This scalar-counter discrepancy does not change any Fp2 count/ratio.

## 4. Limits and receipt

- p19 `<r²` is Verified for atomic Fp2 multiplications only (167<169);
  no total-work/sub-r², Lp[1/2,O(1)], 100x, or 256-bit claim.
- p15 full To-rank/etale route was not re-executed (candidate skipped it);
  its c/g/g1/D/dD parity, D zeros/simple/multi/ratio 65/32/33/4,
  B plane, K 323/328 and [t_hat]P=Q are verified.
- p15 K uses the 328-row certificate + 6 boundary value pairs; no full
  derivative-pair sweep at r>2500.
- Advisor evidence: `reports/s4-fseries-cross-orbit-aggregation-advisor.txt` SHA-256 `b2e2a94e4904469d8976194445823fc0ceb828a6d07ada02eb282f9b5f53a8f6` (transport_ok_advisor_blocked_no_advice).
- Command: `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 python scripts/s4_fseries_cross_orbit_verify.py --candidate-root <2205048-archive> --write-json reports/s4-fseries-cross-orbit-aggregation-verify.json --write-md reports/s4-fseries-cross-orbit-aggregation-verify.md`
- Seed: `None` (deterministic); Python `3.14.10`; NumPy `2.5.5`.
- Wall: `139.428 s`; peak RSS: `390536 KiB`.
- Candidate JSON SHA-256: `27bc46ccb7602d505cc690819122975399a2b040b37db335456958e472e8c0df`; candidate script SHA-256: `1663ef09cf089450ae4dc65d608d94537d37b8fb811c25cbb9b1d6525c1174f1`.

