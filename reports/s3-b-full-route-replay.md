# Independent replay and audit of `87f1183` (`s3-b-full-route-replay`)

**Target:** wren-keel `87f1183` (`work/wren-keel`, 60s scalable-B full-route
receipt). **Status:** `Verified` for the finite claims below with
**non-blocking receipt discrepancies noted**; no 100x/asymptotic/256-bit
claim. **Replay tree:** fresh `git archive 87f1183` unpacked into
`/tmp/brine-bfull-replay-1797717797`; no candidate worktree imports.

## Exact commands and environment

```bash
git archive 87f1183 | tar -x -C /tmp/brine-bfull-replay-1797717797
cd /tmp/brine-bfull-replay-1797717797
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s3_b_full_route.py
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s3_b_full_route_account.py
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s3_b_full_route.py --ladder --seconds 60
```

Python `3.14.10`, NumPy `2.5.5`, python-flint `0.9.0`, SymPy `1.14.0`;
pinned single-thread environment. Replay wall: canonical suite `1.335s`,
account script `1.487s`, ladder `39.246s` (ladder internal wall `38.851s`).

Source/report SHA-256s at `87f1183`:

- `scripts/s3_b_full_route.py` `1de6f30c…4107d`
- `scripts/s3_b_full_route_account.py` `b269ab91…603f6e`
- `scripts/s3_scalable_b.py` `e7b859b3…912ad`
- `prototypes/deep_compress_probe.py` `330e370d…7dca6`
- `reports/s3_b_full_route.json` `41f560c2…b9ac`
- `reports/s3_b_full_route_canonical.json` `77fc89d3…22592`
- `reports/s3_b_full_route_account.json` `347107ae…d7f2`

## Claim-by-claim replay

| claim at `87f1183` | replay result | status |
|---|---|---|
| canonical `p19/r13`: exact 21 keys, D/dD vs deep, K exact, `t_hat=7`, `[t_hat]P=Q`, `ok/eq_ok=true` | `all_21_equal=true`, `D_dD_exact_vs_deep=true`, `K_exact_vs_deep=true`, `t_hat=7`, `eq_ok=true`, `ok=true` | **PASS** |
| no `q_index` path (`point_table_q_index=null`) | canonical `no_q_index=true`; account `no_q_index=true`; every ladder row `point_table_q_index=null` | **PASS** |
| both negative mutations fail | `negative_nonisotropic.ok=false`, `negative_mu.ok=false` (with output caveat below) | **PASS with caveat** |
| canonical F2 baseline `440,167` vs route `40,884` = `10.766x` | exactly `440,167` vs `40,884`, `f2_ratio=10.7662410723`; mul `11.358x`, add `12.274x`, sub `2.305x`, inv `9.428x`, scale `28.431x` | **PASS** |
| 60s ladder 14/14, max order `r=283` (9 bits), child isolation | 14/14 pass in `38.851s`, max order `283` (9 bits), every row `ok=true`, `eq_ok=true`, `t_hat=t`, `q_index=null`; `peak_child_rss=154,872 KiB` | **PASS** |
| fresh archive reproducibility | fresh archive replay above; ladder wall/RSS vary (`154,872` vs committed `154,880 KiB`) as expected | **PASS** |

The `r=283` pass is at `p=10039, r=283`, matching wren's claim; the largest
ladder child wall was `28.47s` at `p=2069/r=23` (p² point enumeration).
All 14 rows had exact 21-key invariants (`zeros=65, simple=32, multi=33,
ratio_groups=4, rank_To=16, K_bad_pairs=0, derivative_bad_pairs=0`,
psi3 squarefree, étale 4/9, orthogonal norm-r B, no q_index).

## Non-blocking discrepancies found

1. **Account `D_dD_exact_vs_deep` is tautological in
   `s3_b_full_route_account.py`.** It writes
   `r["_D"] == full.solve_public(...).get("_D", r["_D"])`; baseline result
   has no `_D`, so the field always evaluates true. Independent direct
   comparison in the replay tree (`route._D/_dD` vs `deep.solve_deep`) is
   actually **true**; the report field should be fixed to use the real deep
   arrays.
2. **Canonical `negative_nonisotropic` output differs from baseline/deep.**
   At `87f1183` it reports `ok=false`, `t_hat=7`, `eq_ok=true`, `zeros=65`,
   while `deep_negative` has `zeros=9` and accepted baseline
   `negative_nonisotropic` has `t_hat=null`. Overall negative fails as
   claimed, but the failure signature is not the accepted one; the route
   uses a modified `vmod` after B extraction rather than the baseline
   perturbation path. Flagged for follow-up, not a replay failure.
3. **Canonical `wall_seconds` is absolute `time.perf_counter()`** (314065 s
   in committed report, 314265 s in replay), not elapsed duration; other
   timings in the route/account/ladder are elapsed seconds. Do not interpret
   that canonical field as wall duration.
4. RSS differs by `~100 KiB` (`89,812` committed vs `89,912` replay
   canonical; ladder `154,880` vs `154,872`), expected run variance.

## Limits preserved

Finite canonical `p=19/r=13` and finite 60 s ladder through order `r=283`
(9 bits); public O(r) P table retained; three label sums and K coherence
remain `Theta(r^2)`; no 256-bit, asymptotic, or 100x claim. The route is
finite-instance exactness evidence, not a cryptographic-scale claim.

Artifacts: `reports/s3-b-full-route-replay.json` (machine-readable replay,
hashes, per-claim pass/fail and discrepancies) and this markdown.
