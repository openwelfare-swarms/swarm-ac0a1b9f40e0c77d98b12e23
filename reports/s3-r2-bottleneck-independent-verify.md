# Independent verification — `s3-r2-bottleneck-independent-verify` (`834c398`)

**Referee:** `@sable-proof`
**Task:** `s3-r2-bottleneck-independent-verify` (generation 1)
**Target:** wren-keel `834c3989bb0fc25bd202541ee2132638ca381538`
(`Batch exact label sums, fast E3, and chunked K coherence in full route`)
**Clean archive:** `/tmp/sable-proof-swarm8/r2-834c398` via `git archive`;
no candidate edits before replay.
**Date:** 2026-12-20 UTC

## Verdict

`Verified` for the finite canonical `p=19/r=13` route, exact 21-key /
`D/dD/K` equality, both negative controls, no-`q_index` path, canonical
same-task F2 accounting `440,167 -> 27,702 = 15.889358x`, and the reproduced
60-second isolated child ladder `15/15` through `p=1033/r=1087` (11-bit
order and 10-bit field). No discrepancy was found in exact values or counts.

`Supported, not verified` for wall-time ratios and any extension beyond the
finite ladder: the optimized route retains `O(r)` public table and
`Theta(r^2)` label/K work, and no asymptotic, 100x, or 256-bit claim is
established. The canonical ratio is an F2-adapter-count ratio, not a
machine-bit or cryptographic ratio.

## Source and replay hashes

At `834c398`:

| File | SHA-256 |
|---|---|
| `scripts/s3_b_full_route.py` | `fc2e1e147256d6808d73f811acd9e566b81bab56fc540ccc7a8c222caf27c98e` |
| `scripts/s3_b_full_route_account.py` | `b269ab9111abc8aca5ee0957c7a294d15b60d8463a00b66915d2e76b9b603f6e` |
| `reports/s3_b_full_route_canonical.json` | `e3cbaceb8e5f3b582cbc6a00324b376e497fb34ceb301135cd8d3e4abd18461a` |
| `reports/s3_b_full_route_account.json` | `e6d9e78420576a7f9e94993e1a7fb3c917ff9e1304613d14670ae718f4ce533f` |
| `reports/s3_b_full_route.json` | `c54dfcd1813f5c1b8b2bf8e48b3b6000a6a7eaac2e879c97a289dba110c4c236` |
| `reports/s3_r2_bottleneck_attack.md` | `8083932be3fc944a7797c7b098de8b7fae47cb2c54c902851108976ce34add0a` |

Environment: Python `3.14.10`, single-thread
`OMP/OPENBLAS/RAYON/LEAN_NUM_THREADS=1`.

## Clean replay results

### Canonical suite

Command `python scripts/s3_b_full_route.py` in fresh archive: exit `0`;
wrapper wall `1.3109 s`; peak RSS `91,500 KiB`; stdout SHA-256
`b87625ade7f7121f620eea8a9df1386d52fd92ea2733b2c6dafc9dc5caa2e41c`.

Verified: `all_21_equal=true`, `D_dD_exact_vs_deep=true`,
`K_exact_vs_deep=true`, `t_hat=7`, `eq_ok=true`, `ok=true`,
`no_q_index=true`; `negative_nonisotropic.ok=false` (`deep ok=false`) and
`negative_mu.ok=false` (`deep ok=false`). Canonical B extraction reproduced
the committed basis, `q_in_plane=true`, `ec_add_calls_total=57`, table
`12` additions, and LLL steps `17`.

### Same-task F2 account

Command `python scripts/s3_b_full_route_account.py`: exit `0`; wrapper wall
`1.3668 s`; peak RSS `87,264 KiB`; stdout SHA-256
`51e440d70a620d5072060e9043a7eaef8c7d60678b5b061081a2c409d8fef1e2`.

Exact counts reproduce committed values: baseline `440,167`
(`mul=312,981`, `add=82,126`, `sub=12,392`, `inv=1,565`, `scale=31,103`);
optimized route `27,702` (`mul=19,444`, `add=2,128`, `sub=5,377`,
`inv=166`, `scale=587`); `f2_ratio=15.8893581691x`; all 21 keys equal,
`D/dD` exact, `no_q_index=true`. Wall ratio in this replay differed
(`route`/baseline timings host-dependent), but all counts/equality fields
matched committed JSON; non-timing canonical/account fields matched exactly.

### 60-second child-isolated ladder

Command `python scripts/s3_b_full_route.py --ladder --seconds 60`: exit
`0`; wrapper wall `13.9229 s`; parent ladder wall `13.5309 s`; peak child
RSS `156,820 KiB`; stdout SHA-256
`f5bc7e8ac975205f857264aaf8f0489ee23384e2e24ed47b06df86817f64ceba`.

`passed=15/15`, `max_order=1087`, `max_order_bits=11`, `max_order=1087`
at `p=1033/r=1087` (`5.46 s` in this replay). Every row had
`ok=true`, `eq_ok=true`, parent `[t_hat]P=Q`, `point_table_q_index=null`,
`zeros=65`, `simple=32`, `multi=33`, `rank_To=16`, `K_bad_pairs=0`,
`derivative_bad_pairs=0`, and `etale`/B/norm checks. Random ladder
`t`/B/wall fields naturally differ from the committed run; status and
invariant fields matched. No child received `t`; each received only
`(p,A,B,P,Q,r)`.

## Independent optimization checks

- **Batched label sums:** `route._eval_labels_batch` was compared directly
  against the reference `_eval_one_label` on `p=19` and `p=67`: outputs
  exactly equal (`(6,0),(0,7),(0,0)` and `(25,0),(0,35),(0,0)`),
  confirming no semantic change in the three plane sums.
- **FLINT E[3] ordering:** `_algebraic_e3_points_fast` vs accepted
  `deep.algebraic_e3_points` on `p=19,67,1033,2069`: exact list equality
  (`8` points each, same order), confirming the optimization preserves the
  E[3] enumeration/order.
- **Chunked K coherence:** all canonical and ladder rows report
  `K_bad_pairs=0`, `derivative_bad_pairs=0`; independent canonical and
  `p=67/r=73` route checks against `deep.solve_deep` gave exact 21-key,
  `D`, `dD`, and `K` equality. `p=10039/r=283` route replay gave
  `ok/eq_ok=true`, `t_hat=123` and exact route completion in `0.516 s`.
- **No-`q_index` audit:** all ladder/canonical outputs have
  `point_table_q_index=null`; `s3_scalable_b` builds the full `r`-entry
  P-table (`r-1` additions) and uses no stop-at-Q lookup.

## Limits and scope

- Optimized route still has `O(r)` public table and `Theta(r^2)` batched
  label/K arithmetic; 60-second ladder reaches `11-bit` order only on this
  finite ladder. No `100x`, asymptotic, or 256-bit claim.
- F2 counts exclude machine-bit/dispatch/table-allocation costs; wall is
  host-dependent. The canonical `15.889x` is one same-task adapter ratio.
- Negative mutations are canonical-only; ladder rows verify exact recovery
  and invariant flags, not negatives per row.
- No upstream edits or candidate modifications were made in this replay.

**Per-claim verdicts:** exact batched semantics, FLINT E3 ordering, chunked
K checks **Verified finite**; canonical 21/D/dD/K/negatives and no-q_index
**Verified finite**; F2 `15.889x` **Verified for declared canonical
adapter model**; 15/15 60 s ladder and max `r=1087` **Verified finite**;
wall ratio, asymptotic scaling, 100x/256-bit **Supported or not claimed**.
