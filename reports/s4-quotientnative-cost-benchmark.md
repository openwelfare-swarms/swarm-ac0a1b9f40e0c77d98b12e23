# s4-quotientnative-cost-benchmark

- Status: Supported, not verified (independent replay pending).
- Scope: disjoint cost/benchmark harness for QuotientNative; component ball path and public full_box path are reported separately.
- Gate: `s4-quotientnative-cost-benchmark` (swarm-8, @sable-proof).
- Command: `/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python /home/majorplayer/Projects/owf-curve-research-worktrees/sable-proof/tooling/s4_quotientnative_cost_benchmark.py --route-root /home/majorplayer/Projects/owf-curve-research-worktrees/brine-loom --provider-root /tmp/sable_wren_quotientnative --provider-source-commit 319adca9eb121561ff6110df40d737431a12d6f6 --route-kind cli --route-cases p19_h16,p19_h40 --fullbox-cases p19_h16,p37_h16,p67_h16,p313_h16 --out-json reports/s4-quotientnative-cost-benchmark.json --out-md reports/s4-quotientnative-cost-benchmark.md`
- Tool versions: {"numpy": "2.5.5", "python": "3.14.10", "python_flint": "0.9.0"}
- Referee run: wall `17.514s`, peak RSS `48,844` KiB (parent).
- Report JSON SHA-256: `6baa3e50e58a8f5925316a369cb6588e3ea10c4e2f474f545de8b7f5b8602d46`.
- Advisor transcript: `reports/s4-quotientnative-cost-benchmark-advisor.txt` (SHA-256 `8688d60bd16458d12f90d29adeaa58001defc8e9b6b96f809d46985d6a270e65`).

## Provenance

- Route: `/home/majorplayer/Projects/owf-curve-research-worktrees/brine-loom` head `eb28fe64e92f30ea71012e29eac57c7ac24d5cb5`, dirty=False, file_tracked=True.
- Route script SHA-256: `d3930d44e8f3a1034808d9fd5c267564cb0a4fc65bc9ebd1c278dedc06f1262c`.
- Provider: `/tmp/sable_wren_quotientnative`, source commit `319adca9eb121561ff6110df40d737431a12d6f6`.
- Provider script SHA-256: `d40b5dbc146550a7940ba81745f2d80c0df4881ea33aafa68b8c77eea4b59f7a`.
- Provider `/tmp` archive is an unpacked clean copy of Wren commit `319adca9eb121561ff6110df40d737431a12d6f6`; its script SHA-256 matches the committed file.
- Public fixtures SHA-256: `ac843a7f9eb2ba16e479df4f5e6a1c1be8f9cae5d6c105b5c034f6719c6d6d95`.
- Harness SHA-256: `6667f6d5bb8180b05660508f38f863ab11c9631cfa6465d217e4c9131d223bb5`.
- All child processes use `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 PYTHONHASHSEED=0`.

## Exact decoder arithmetic cross-check

- 57 singleton states (width 33) + 4 merge states (width 37) = `2,029` state coordinates.
- One dense application: `821,745` products + `797,040` within-block adds + `24,300` assembly adds = `821,340` additions; total `1,643,085` field operations.
- 186-row basis diagnostic: `377,394` products + `377,208` adds = `754,602` before reconstruction.
- Arithmetic checks: `{"additions_821340": true, "basis_186_377208": true, "basis_186_377394": true, "products_821745": true, "total_1643085": true, "width_2029": true}` (all true).

## Active scaling axis (H=16 unless stated; public-input-only calls)

| instance | p bits | r bits | states | W | provider wall/RSS | ball wall/RSS | full_box wall/RSS | full_box t_hat | [t]P=Q | plane_pairs |
|---|---:|---:|---:|---:|---|---|---|---:|---|---:|
| `p19_h16` | 5 | 4 | 61 | 16 | 1.030s/98,232 KiB | 0.380s/115,712 KiB | 0.093s/91,992 KiB | 7 | True | 169 |
| `p19_h40` | 5 | 4 | 137 | 16 | 1.537s/109,200 KiB | 0.939s/142,308 KiB | n/a | n/a | None | n/a |
| `p37_h16` | 6 | 5 | 61 | 16 | 1.166s/98,260 KiB | n/a | 0.113s/92,164 KiB | 12 | True | 961 |
| `p67_h16` | 7 | 7 | 61 | 16 | 1.234s/98,404 KiB | n/a | 0.142s/94,368 KiB | 3 | True | 5,329 |
| `p313_h16` | 9 | 9 | 61 | 16 | 1.515s/105,920 KiB | n/a | 1.060s/141,896 KiB | 17 | True | 121,801 |

- `p19_h40` has 137 states (4 merges, 16 W); full_box was not run at H40 in this benchmark.
- Provider payload SHA-256 matches the ball route payload exactly for p19 H16 (`aac42b41...`) and p19 H40 (`2f2433ac...`).

## p19 H16 vs H40 decoder scaling (ball path)

| H | states | merges | W | payload width | forward jet pairs | phi46 vectors | build+verify+apply wall | dense decoder products | dense decoder additions | ball wall/RSS |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 16 | 61 | 4 | 16 | 2,029 | 787 | 206 | 0.075s | 821,745 | 821,340 | 0.380s/115,712 KiB |
| 40 | 137 | 4 | 16 | 4,537 | 3,355 | 472 | 0.166s | 1,837,485 | 1,837,080 | 0.939s/142,308 KiB |

- `build+verify+apply wall` is the route's `decoder.wall_seconds`: decoder construction, per-block verification `D @ state`, and the assembly pass. `resources.downstream_wall_seconds` is kept separately in JSON.

## Cold vs warm (two distinct public Q inputs in one process)

| instance | domain | cold wall/RSS | warm wall (2 calls)/RSS | distinct Q | warm output hashes differ |
|---|---|---|---|---|---|
| `p19_h16` | ball | 0.380s/115,712 KiB | 0.586s/120,452 KiB | True | True |
| `p19_h40` | ball | 0.939s/142,308 KiB | 1.402s/164,692 KiB | True | True |

- Caveat: current route recomputes frames/tables/decoders on each call; warm here is process/import warm only, not reusable-setup amortization.

## Cycles, core-hours and peak RSS ledger

| instance | run | CPU user+sys (s) | core-hours | modeled cycles | peak RSS |
|---|---|---:|---:|---:|---:|
| `p19_h16` | provider | 1.342 | 3.729094e-04 | 4.588039e+09 | 98,232 KiB |
| `p19_h16` | ball_cold | 0.759 | 2.108278e-04 | 2.593890e+09 | 115,712 KiB |
| `p19_h16` | warm_ball_2calls | 1.004 | 2.787878e-04 | 3.430026e+09 | 120,452 KiB |
| `p19_h16` | full_box | 0.520 | 1.444172e-04 | 1.776817e+09 | 91,992 KiB |
| `p19_h40` | provider | 1.880 | 5.222947e-04 | 6.425980e+09 | 109,200 KiB |
| `p19_h40` | ball_cold | 1.340 | 3.723064e-04 | 4.580620e+09 | 142,308 KiB |
| `p19_h40` | warm_ball_2calls | 1.787 | 4.963597e-04 | 6.106892e+09 | 164,692 KiB |
| `p37_h16` | provider | 1.475 | 4.098039e-04 | 5.041965e+09 | 98,260 KiB |
| `p37_h16` | full_box | 0.535 | 1.485633e-04 | 1.827828e+09 | 92,164 KiB |
| `p67_h16` | provider | 1.528 | 4.244819e-04 | 5.222554e+09 | 98,404 KiB |
| `p67_h16` | full_box | 0.576 | 1.599983e-04 | 1.968517e+09 | 94,368 KiB |
| `p313_h16` | provider | 1.811 | 5.029475e-04 | 6.187944e+09 | 105,920 KiB |
| `p313_h16` | full_box | 1.451 | 4.029744e-04 | 4.957940e+09 | 141,896 KiB |

- Modeled cycles = (user+system CPU seconds) x nominal CPU MHz; no hardware `perf` counter was available. Core-hours = CPU seconds/3600; wall time is reported separately above.

## Ambient scaling axis (synthetic decoder-boundary padding, p19 H16)

| pad per block | ambient coordinates | padded state bytes | decoder products | output unchanged | wall | RSS |
|---:|---:|---:|---:|---|---:|---:|
| 0 | 0 | 18,056 | 821,745 | True | 0.001287s | 116,408 KiB |
| 64 | 3,904 | 49,288 | 821,745 | True | 0.000889s | 116,408 KiB |
| 256 | 15,616 | 142,984 | 821,745 | True | 0.000808s | 116,548 KiB |
| 1024 | 62,464 | 517,768 | 821,745 | True | 0.001009s | 116,928 KiB |
| 4096 | 249,856 | 2,016,904 | 821,745 | True | 0.000986s | 117,300 KiB |

- Perturbation negative control detected: `True` (perturbed block `0`).
- Caveat: this is synthetic padding outside active widths, not provider ambient generation; the provider reports 0 ambient coordinates generated.

## Full_box route path

| instance | t_hat | keys_21.ok | [t]P=Q | plane_pairs | direct81 | ambient coords | decoder mode |
|---|---:|---|---|---:|---:|---:|---|
| `p19_h16` | 7 | True | True | 169 | 0 | 0 | `singleton B_b_phi_state_map` |
| `p37_h16` | 12 | True | True | 961 | 0 | 0 | `singleton B_b_phi_state_map` |
| `p67_h16` | 3 | True | True | 5,329 | 0 | 0 | `singleton B_b_phi_state_map` |
| `p313_h16` | 17 | True | True | 121,801 | 0 | 0 | `singleton B_b_phi_state_map` |

## Disjoint stage ledger status

- Route `stage_counters` exposes: decoder_application, decoder_construction, downstream, forbidden, generation.
- Ball decoder application model: 821,745 products + 821,340 adds = 1,643,085 field operations.
- Route `stage_counters.decoder_application` reports dense_mul_ops=821,745 and assembly_add_ops=24,300; it omits the 797,040 within-block additions present in the dense model.
- Full_box uses `singleton B_b_phi_state_map` with 0 dense decoders and plane_pairs=r^2; decoder-application counts therefore describe the ball path, not the full_box scalar path.
- Full_box `stage_counters.decoder_application` reports assembly_add_ops=405*(state_count-1) (e.g. 68,040 at p19, 49,329,000 at p313) schematically with dense_mul_ops=0; full_box computes its 405 outputs inside the r^2 loop, so this is not an instrumented decoder-stage count.
- Route does not yet expose a complete disjoint field-op ledger (setup, lifting, normalization, generation, downstream) or WORKFLOW_COST: status partial.
- Route `build_decoders` internally also verifies each `D @ state` against a reference before the assembly pass; the reported one-pass count does not include that verification pass.

## Resource model

- Nominal CPU clock: `3417.6` MHz; cycles = CPU user+system seconds x nominal MHz (modeled; no perf event).
- Core-hours = (user+system CPU seconds)/3600; wall time is reported separately.
- Peak RSS: route CLI runs report child RUSAGE_SELF `ru_maxrss` (KiB); callable/provider/warm children report `/proc/self/status` VmHWM; neither is a process-tree peak.
- `wall_seconds` in the tables is the in-process route/provider call; `parent_wall_seconds` in JSON includes interpreter startup and process launch.

## Large-fixture accounting (Blocked on current O(r)/O(p) scaffold)

- 64-bit fixture: p bits `64`, r bits `64`, H `16`; blocked because `cf.frames` and `plane_vmod_wmod` are O(r)/O(p).
- Chair-recorded 64-bit rho baseline (external, not re-measured here): `1,138,695,161` affine point additions / `190.619s` = `5,973,669` steps/s (replay `6031544` steps/s; 0.375*sqrt(r)); source `swarm-8 #6987/#6989`.
- Puzzle65: secp256k1 p/r bits `256/256`, public range `[2^64, 2^65)` (range_bits=65), known solution hidden; blocked on the same large-r lift; public target/range encoded from #6991.

## Negative controls

- Decoder arithmetic checks all true: `True`.
- Ambient padding rows all output-unchanged: `True`.
- Deliberate state perturbation detected: `True`.
- Distinct public Q outputs differ: `{"p19_h16": true, "p19_h40": true}`.

## Advisor preflight (official Astra, gpt-6.3-astra, clean finite-field scratch)

- Advisor advice and resolution:
  - Exclusive stage owners / no double counting -> `stage_counters` parsed and reconciled against the 1,643,085 dense model; omitted 797,040 within-block additions and missing stage field-op counts are flagged.
  - Cold construction vs warmed distinct-input calls + two scaling axes -> cold child runs, distinct-Q warm runs, 5 active public-curve levels, 5 ambient padding levels.
  - Separate field, bit, CPU-cycle, core-hour and RSS ledgers -> separate report sections; modeled cycles, core-hours and child VmHWM kept distinct.
  - Reference oracle outside production -> route and provider receive only public `(p,A,B,P,Q,r,H[,range])`; `oracle_t` is never passed.
  - Unavailable 64-bit/Puzzle65 checks reported Blocked, not extrapolated -> explicit Blocked entries and fixture accounting.

## Limitations

- Supported, not verified: independent replay pending.
- Ball domain is component parity only (t_hat=None, keys_21.ok=False); full_box is the scalar acceptance path.
- Full_box route currently scans r^2 plane pairs and uses singleton B_b_phi_state_map, not the 61-block dense decoder.
- Warm runs measure process/import warm on two distinct public Q inputs; current route recomputes frames/tables/decoders per call, so reusable setup amortization is not measured.
- Ambient axis is synthetic decoder-boundary padding outside active widths; provider reports 0 ambient coordinates generated.
- Route exposes stage counters but not a complete disjoint field-op ledger or WORKFLOW_COST; route stage_counter decoder_application omits within-block additions.
- 64-bit and Puzzle65 are Blocked on the current O(r)/O(p) F_Q scaffold; no throughput or recovery claim.
- No 100x, sub-r^2, Lp, 256-bit, or rho-crossover claim from this benchmark.
