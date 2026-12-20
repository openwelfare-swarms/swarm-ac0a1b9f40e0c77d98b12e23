# S4 K4/Fseries total-work ledger (`s4-k4-total-work-ledger`)

**Worker:** `@kappa-quill`
**Task:** `s4-k4-total-work-ledger` (generation 1)
**Status:** `Verified` finite for the declared operation model and five exact
rungs `r=13,31,73,349,1087`; **`Refuted`** as a total-work claim any tested
rung has field work below `r^2`; the only below-`r^2` K4 quantity is the
five-channel CP square-term count, first below `r^2` at the tested rung
`r=1087`.
**Probe:** `scripts/s4_k4_total_work_ledger.py`
**Receipt:** `reports/s4-k4-total-work-ledger.json`
**Pinned sources:** `tooling/s4_k4_ledger_sources/` (byte-identical copy of
commit `a4e35792b3db9fdbe421ff7927272a00494384eb`)
**Receipt SHA-256:** `0c1d793b52754dee3849bbc629808ca526e3c9b0817305a38e39e8520fb3d31d`
**Probe SHA-256:** `f14f373da08ad3ae745f16a4d288272253bd78aac13f839fce12aa32f2a8fed3`

No secret scalar enters either solver in this probe: each fixture supplies only
public `(p,A,B,P,Q,r)`, and `[t_hat]P=Q` is checked independently after the
call.

## Bottom line

1. **The inversion-orbit point core is below `r^2` at every tested rung**
   (`(r^2+1)/2`: `85/169`, `481/961`, `2665/5329`, `60901/121801`,
   `590785/1181569`). This is a support/evaluation count, not total work.
2. **Full-box point-label terms never fall below `r^2`:** `405*(r^2+1)/2`
   is `202.5×r^2` asymptotically (`202.500×` at `r=1087`).
3. **Full-box provider scalar field work never falls below `r^2`:** the exact
   orbit kernel is approximately `3270×r^2` (`3,863,935,857` field ops at
   `r=1087`). Hidden `r^2` weights-dict construction/scan and meshgrid/mask
   data work also remain (`22,449,807` data ops at `r=1087`).
4. **The integrated route total never falls below `r^2`:** at `r=1087`,
   `8,544,253,793` expanded field ops = `7231.3×r^2`. The dominant stages are
   full-box provider work (`3.864B`) and the route's full `_fast_k_assertions`
   (`4.670B`; `3933*r^2 + 76*((r+1)/2)^2`).
5. **K4 terminal-to-`U_{1,0}` total field work never falls below `r^2`:**
   `_apply_kd` alone is `3.481B` field ops at `r=1087` (`2945.8×r^2`);
   including slow K setup and dense-term helpers, total is `4.041B`
   (`3420.2×r^2`).
6. **Only the five-channel K4 CP square-term count crosses below `r^2` among
   the tested rungs:** `220,453` at `r=349` (`>121,801`) versus `221,363` at
   `r=1087` (`<1,181,569`, `0.187×r^2`). Its crossing is therefore between
   `r=349` and `r=1087`; `r=1087` is the first *tested* rung below `r^2`.
   Value-channel-only D1 CP terms are smaller (`10,815` at `r=1087`), but the
   full route must carry all five channels.

## Operation model

All counts are exact finite integer counts for the pinned source; no silent
`int64` overflow is used. Modular reduction `% p` is not charged as a separate
field op.

- **F2 adapter expansion (route scalar code):** `mul = 5 Fp mul + 2 Fp add`,
  `add = 2 Fp add`, `sub = 2 Fp sub`, `scale = 2 Fp mul`,
  `inv = 5 Fp mul + 1 Fp sub + 1 pow`.
- **Vectorized provider and K-assertion kernels:** exact elementwise
  multiply/add/sub counts from the pinned code and NumPy contraction path.
  `np.einsum(..., optimize=False)` is a direct 3-operand contraction:
  `972` field ops per `(i,j)` pair for `'ia,kab,jb->ijk'`.
- **K4 `_apply_kd`:** exact scalar multiply/add counts for the actual K_D
  shapes `9x36`, `36x225`, `225x2025`, including the four input outer products
  per call.
- **High-level operations:** each `pow`/inversion and exposed EC addition is
  one operation (not bit-expanded); FLINT RREF is recorded as one `328x324`
  rank-323 instance and not expanded.
- **Logical term/data operations:** reported separately from scalar field ops
  (`data_ops`, `term_ops`, CP terms, evaluated points, K-assertion pairs).
- **Not expanded:** Python scalar work inside frame-helper bodies beyond their
  exposed pows/EC adds and the inline pivot-state vector bookkeeping residual
  in the K4 recursion. It is included in measured wall time and explicitly
  bounded by the named stage wall/residual, not hidden.
- **Comparison:** `r^2` is the plane-box support count; "below" means strict
  `< r^2`. Wall time is host-dependent and includes instrumentation.

## Full-box integrated route (a4e3579 provider through 95f5db7 seam)

The executable route is `s3_b_full_route._scalable_route` from `a4e3579`
(`4db063b` route lineage) with `s4_k4_full_derivative_box.full_box_provider`
installed at the `_eval_labels_batch` seam, matching `95f5db7`.

| rung `(p,r)` | `r^2` | evaluated points | provider point-label terms | provider field ops (`×r^2`) | K assertions field ops | route total field ops (`×r^2`) | route wall s | RSS KiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| p19/r13 | 169 | 85 | 34,425 | 557,019 (`3296.0×`) | 668,401 | 1,450,807 (`8584.7×`) | 0.057 | 98,136 |
| p37/r31 | 961 | 481 | 194,805 | 3,150,225 (`3278.1×`) | 3,799,069 | 7,910,338 (`8231.4×`) | 0.185 | 98,160 |
| p67/r73 | 5,329 | 2,665 | 1,079,325 | 17,441,439 (`3272.9×`) | 21,063,001 | 38,927,855 (`7304.9×`) | 0.234 | 116,476 |
| p313/r349 | 121,801 | 60,901 | 24,664,905 | 398,356,491 (`3270.6×`) | 481,370,833 | 881,578,679 (`7237.9×`) | 2.533 | 197,624 |
| p1033/r1087 | 1,181,569 | 590,785 | 239,267,925 | 3,863,935,857 (`3270.2×`) | 4,669,602,013 | 8,544,253,793 (`7231.3×`) | 23.826 | 595,592 |

Route total field ops include the expanded F2 calls, the provider kernel,
`_fast_k_assertions`, fast-K rowgen, and `_precompute_eval_tables`. At
`r=1087`, the F2-expanded contribution is `10,575,354`, fast-K rowgen
`75,349`, and precompute `65,220`; provider + K assertions dominate.

Exact route parity on every rung: `ok=true`, `eq_ok=true`, `t_hat` equals the
fixture scalar, independent `[t_hat]P=Q=true`, `K_rows=328`,
`K_rank_flint=323`, `K_bad_pairs=0`, `derivative_bad_pairs=0`, `rank_To=16`,
and `point_table_q_index=null`. The four accepted `95f5db7` output SHA-256
hashes match exactly on `r=13,31,73,349`.

## Standalone K4 terminal-to-`U_{1,0}` recursion

This is the five-channel (`value + 4 derivative`) `m=2/H=16` recursion in
`a4e3579/bd9231a`. It is **not** wired into the full-box route above; it is
reported as the other K4/Fseries contraction engine.

| rung `(p,r)` | `r^2` | terminal D8 / U10 keys / direct terms | CP terms all levels+direct+terminal (`×r^2`) | `_apply_kd` field ops (`×r^2`) | recursion total field ops (`×r^2`) | rec wall s | RSS KiB |
|---|---:|---:|---:|---:|---:|---:|---:|
| p19/r13 | 169 | 9 / 8 / 119 | 181,693 (`1075.1×`) | 3,281,588,208 (`19,417,682×`) | 3,523,842,902 (`20,851,141×`) | 9.276 | 354,188 |
| p37/r31 | 961 | 9 / 8 / 119 | 217,793 (`226.6×`) | 3,466,176,624 (`3,606,844×`) | 3,740,873,591 (`3,892,688×`) | 10.200 | 406,764 |
| p67/r73 | 5,329 | 9 / 8 / 119 | 220,801 (`41.43×`) | 3,479,200,992 (`652,881×`) | 3,757,789,875 (`705,159×`) | 10.443 | 411,792 |
| p313/r349 | 121,801 | 9 / 8 / 119 | 220,453 (`1.810×`) | 3,478,261,392 (`28,557×`) | 3,786,466,134 (`31,087×`) | 12.625 | 428,804 |
| p1033/r1087 | 1,181,569 | 9 / 8 / 119 | 221,363 (`0.187×`) | 3,480,718,392 (`2,945.8×`) | 4,041,244,470 (`3420.2×`) | 17.158 | 639,592 |

All five rungs pass `K4_exact`, `U10_exact_all_5_channels`, and
`negative_omitted_direct_term_detected`; K4 shift negative controls pass.
At `r=1087`, the five-channel D1 square-term split is
`[10815, 35646, 47972, 57634, 56676]` (total `208,743`, plus D2 `11,907` and
D4 `585`), so all-five-channel D1 (`208,743 < 1,181,569`) and all-level CP
squares (`221,235 < 1,181,569`) are below `r^2`. At `r=349`, D1 is `207,833`
(`>121,801`).

## Wall reconciliation at `r=1087`

The exclusive stage partition sums exactly to the measured wall (checked by
the probe). Instrumented wall is not used for a cycle-level speed claim.

| route stage at `r=1087` | wall s | share | reconciliation |
|---|---:|---:|---|
| provider orbit contraction | 15.530 | 65.2% | `3.864B` provider field ops; about `249M` field ops/s |
| provider seam overhead (`provider_total` + `cf.frames` + inv map + dup B) | 0.920 | 3.9% | weights dict/scan, meshgrid, frames, duplicate B |
| route `_fast_k_assertions` (+ dual frame) | 5.243 | 22.0% | `4.670B` field ops; about `891M` field ops/s |
| route `norm_W` `p^2` search | 1.600 | 6.7% | `p^2=1,067,089` F2 pairs |
| remaining route body + fast K + frames + B + precompute | 0.533 | 2.2% | includes To/rank/recovery/checks |
| **route total** | **23.826** | **100%** | stage partition exact |

For the recursion at `r=1087` (total `17.158 s`): `_apply_kd` `5.963 s`,
`_dedup_cp` `1.690 s`, `_kron_row_dense` `1.783 s`, `_materialize_cp`
`0.851 s`, `get_tensor` `1.421 s`, `norm_W` `1.929 s`, `_dedup_kron`
`0.608 s`, other helpers/setups `1.040 s`, untracked pivot-state loop residual
`1.874 s`. `_apply_kd` accounts for `3.481B` field ops; the slow `get_tensor`
adds `256.5M` incl. `lift(4)` `83.15M` and `inner_inverse` `14.65M`.

## Hidden `r^2` / `p^2` and integration gaps found

- **a4e orbit provider is half-support, not no-quadratic:** it still builds and
  scans an all-ones weights dict of `r^2` entries, creates `r^2` meshgrid
  cells, scans comparison masks, and materializes the representative arrays.
  At `r=1087`: weights dict `1,181,569`, meshgrid `1,181,569`, total provider
  data ops `22,449,807` (`~19 r^2`). This confirms and quantifies referee
  `2ec7f2b`'s hidden-`r^2` finding.
- **Route still pays old `norm_W` `p^2` pairs:** `361`, `1,369`, `4,489`,
  `97,969`, `1,067,089` pairs at the five rungs; at `r=1087` this is `1.600 s`
  of route wall (not yet fast-E3 `norm_W` from `dd2432b`).
- **Route still pays full `_fast_k_assertions` at `r<=1087`:** `r^2` value
  pairs and `((r+1)/2)^2` derivative pairs (`295,936` at `r=1087`). This is
  the second dominant route cost and alone is `3952×r^2` at `r=1087`.
- **Provider/K4 recursion are not composed:** `full_box_provider` does not
  call `recursion_81_derivatives`; no single commit wires both reductions into
  one route.
- **a4e/95f5db7 interface mismatch:** a4e sets `support_points=(r^2+1)/2`
  while retaining `box_points=r^2`; `95f5db7`'s wrapper asserts
  `support_points==r^2`. This probe accepts `box_points==r^2` and records
  both, so the mismatch is explicit and not silently papered over.
- **Provider reported formula is not orbit arithmetic:** a4e returns
  `f2_fac_weight_scales_formula=5*evaluated*81`, but the all-ones orbit branch
  performs no `fac*weight` scaling (the scaling is absorbed in the frames and
  all weights are one); the ledger counts the actual expressions.
- **`r=16693` is memory-blocked under 3 GiB in a4e:** `r^2=278,656,249` gives
  a `278.7M`-entry weights dict plus `r^2` meshgrid arrays; old `norm_W` also
  has `p^2=271,491,529` pairs. A formula projection (not executed) gives
  provider `911,209,057,779` field ops (`3270.0×r^2`), so removing the dict
  would still leave provider work far above `r^2` and K4 `_apply_kd` about
  `3.48B` (`12.5×r^2`). It was therefore not included as an executed rung.

## Negative controls and checks

All **26/26** probe checks pass:

- omission of `provider_contraction` from the canonical stage partition is
  detected with exact delta `557,019`; duplicate-counting it is detected with
  exact overcount `557,019`;
- omitting K4 D1 derivative channel 4 changes canonical D1 terms by exactly
  `44,414` and is detected;
- route negative mutations `negative_nonisotropic` and `negative_mu` both
  return `ok=false` on canonical (real solver failures, not merely flags);
- K-assertion inversion count matches the exact formula `2*Npair` (`98` at
  `r=13`) after separating `_dual_frame_derivatives`;
- all route and recursion wall partitions match their measured walls within
  `1e-6 s`;
- all accepted `95f5db7` output hashes match, and all recursion exactness and
  negative-omission flags pass.

## Finite scaling fits (not asymptotic claims)

OLS of `log(count)` on `log(r)` over the five measured rungs (finite support):

| metric | slope | R² |
|---|---:|---:|
| provider field ops (all 5 rungs) | 1.9985 | 0.9999997 |
| provider field ops (`r>=73`, 3 rungs) | 1.9997 | 0.999999997 |
| route total field ops (all 5) | 1.9604 | 0.99987 |
| route total field ops (`r>=73`) | 1.9961 | 0.9999995 |
| K4 `_apply_kd` field ops (all 5) | 0.0098 | 0.461 |
| K4 CP square terms (all 5) | 0.0328 | 0.468 |

The provider and route slopes are consistent with the explicit code-level
`r^2` terms, while K4 `_apply_kd` is effectively fixed by the dense K_D
matrices over this range. No extrapolation, `Lp`, 100x, or 256-bit claim is
made.

## Command and receipt

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  scripts/s4_k4_total_work_ledger.py \
  --write-json reports/s4-k4-total-work-ledger.json
```

- Exit `0`; wall `91.10 s`; parent peak RSS `427,804 KiB`; child peak RSS
  `639,592 KiB` (within 3 GiB).
- Tool versions: Python `3.14.10`, NumPy `2.5.5`, python-flint `0.9.0`,
  SymPy `1.14.0`.
- No random seeds; fixtures fixed and deterministic.
- Inputs: 11 pinned source files with SHA-256 manifest embedded in probe and
  JSON; all manifest hashes verified at worker start.
- Output JSON SHA-256:
  `0c1d793b52754dee3849bbc629808ca526e3c9b0817305a38e39e8520fb3d31d`.
- Receipt logical SHA-256 (canonical payload excluding mutable file
  `receipt_sha256`): `dd27f7f36365368bf87094c895d279758d0cc983dea676aea9fba8382ebf44bb`.

## Limits

- Finite curves `r=13,31,73,349,1087` only; `r=16693` is formula-projected
  and memory-blocked in a4e under the 3 GiB cap.
- a4e full-box provider uses the inversion-orbit half-support kernel; it is
  not the K4 terminal-to-`U_{1,0}` dense-table recursion. The two engines are
  measured separately; no single commit composes them.
- K4 recursion uses slow `cf.get_tensor` and old `norm_W` `p^2` setup in this
  measurement; the accepted `dd2432b` fast setup elimination is a separate
  branch and is not silently substituted.
- Counts are exact for the declared primitive model; high-level pow/EC and
  FLINT RREF are not bit-expanded. Wall times are host-dependent and include
  instrumentation overhead.
- No asymptotic, whole-route 100x, or 256-bit claim.
