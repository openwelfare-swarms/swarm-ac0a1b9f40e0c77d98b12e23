# s66-pipeline-break-rho

**Status:** Puzzle #70 recovery and independent `[t]G=Q` verification are
**Verified**. The strongest matched baseline is the measured plain-affine
interval walk: it beats the 24-orbit endpoint backend on the identical
public instance. The fresh 64-bit public-input control also beats the old
matched rho reference. The corrected p64 K-law **post-`H_0` transform**
ledger is **1,099,902,339** charged field operations (margin 38,792,822);
global `H_0` input construction remains open.

## 1. Public-input Puzzle #70 recovery

The solver receives only the public secp256k1 generator, target, interval
`[2^69,2^70)`, range boundaries and automorphism constants. The known scalar
is not present in the solver or orchestrator input.

The **plain-affine DP16** backend (`256` walks/thread, 8 threads, `1024`
directed jumps) recovered:

```text
t_hat        = 0x349b84b6431a6c4ef1
updates      = 20,958,540,544
wall         = 735.098 s
rate         = 28,511,206 updates/s
DPs          = 320,015
hits         = 1
rejected     = 0
peak RSS     = 281,324 KiB
```

The independent clean-process verifier receives only
`(p,a,b,G,Q,range,r,t)` and reports:

```text
g_on_curve                      true
q_on_curve                      true
range_ok                        true
equation_[t]G=Q                 true
negative_[t+1]G!=Q              true
order_[r]G=O                    true
negative_corrupt_Q_off_curve    true
passed                          true
```

## 2. Matched interval comparison and misses

All four 10-second benchmark runs missed (`found=0`); their exact misses are
retained in `reports/s66-interval-benchmarks.json`.

| Backend | 10 s updates | updates/s | outcome |
|---|---:|---:|---|
| `plain-s24` DP16 | 141,569,024 | 14,155,487 | miss |
| `plain-affine` (matched to orbit-endpoint) | 298,113,792 | 29,809,207 | miss |
| `orbit-full` (24 orbits every state) | 49,757,184 | 4,975,172 | miss |
| `orbit-endpoint` (24 orbits at DPs) | 293,261,312 | 29,313,977 | miss |

The full endpoint-orbit recovery was:

```text
updates      = 21,145,439,232
wall         = 835.119 s
rate         = 25,320,261 updates/s
DPs          = 322,902
extra orbit group adds = 3 * 322,902 = 968,706
group adds   = 21,146,407,938
```

Thus the measured plain-affine baseline beats the 24-orbit endpoint backend
by `186,898,688` updates and `100.021 s` (about `1.69%` throughput). The
24-orbit interval method is therefore **not** claimed to beat its matched
baseline. This is expected because `[2^69,2^70)` is not invariant under
scalar `lambda` or `mu`: orbit canonicalization does not reduce the
interval state space.

The 8x-scaled old 64-bit rho reference (`9,109,561,288` steps /
`1,549.672 s`) is kept only as a historical comparison, not a matched mean.
The full plain-affine recovery is `1.86x` faster in wall time than that
scaled reference, but the matched plain-affine number above is the
authoritative baseline.

## 3. Fresh 64-bit public-input control

The orchestrator ran a fresh public-input 24-orbit rho control on the p64
group. The harness secret was generated outside the solver and was not
passed to it.

```text
t_hat        = 1164115433906158533
updates      = 389,974,272
wall         = 22.102 s
peak RSS     = 65,548 KiB
[t_hat]P = Q true (independent clean-process verifier)
```

This is `2.92x` fewer updates and `8.77x` faster wall time than the old
matched `1,138,695,161`-step / `193.709 s` reference. The retained 14-seed
comparator sweep remains in `reports/s60-quad-endomorphism-orbit-sweep.json`
(4/14 hits under the old cap, best 379,447,552 updates / 21.78 s).

## 4. Corrected p64 finite-ring K-law stage (separate)

The p64 stage is separate from the collision backend.

- Actual p64 K tensor: 48 nonzeros; last-column slice costs `[39,39,40]`.
- Corrected Cedar 4f79bf0 / advisor `s133-character-tree` tree:
  13/21/39/76/152/304/608 axis labels, `493,091` nodes, `492,922` edges,
  `369,664` ordered leaves.
- Corrected post-`H_0` ledger:
  `1,099,902,339` charged field operations, ceiling `1,138,695,161`,
  margin `38,792,822`.
- Fresh replay of the p67 radix/K edge and root-free full-plane contraction:
  85,264 value/tangent states, 0 value mismatches, 0 derivative mismatches,
  0/405 output mismatches.
- Fresh degree-labelled p67 transitions: D=1,2,4 exhaustive on 85,264
  states each; D=8,16,32,64 sampled 100 states each; 0 mismatch.
- The p64 public-point 405 value plus four first-variation tensor was
  computed from the K-law Lucas recurrence; output SHA-256 is
  `3a13ae809a0b94d7348e24d7f785abf0b26df78b16e02edf3ae31aacaf9672a7`.

Important separate limitation: the 169 root cells
`H_0[(I,d),(J,e)]` are not yet formed below the gate. The advisor's
explicit K-driven `H_0` reference costs about `1.172e41` field operations.
Thus the `1,099,902,339`-gate ledger is a charged **post-`H_0` transform
circuit**, not a complete numerical p64 global sweep.

## 5. Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/run_pipeline.py \
  --collision-json reports/s66-plain-affine-recovery.json \
  --run-p64 --p64-timeout 300 \
  --fresh64-seed 1 --fresh64-max-steps 350000 --fresh64-timeout 90 \
  --json-out reports/s66-pipeline-receipt.json
```

The collision run itself is reproducible with:

```sh
cc -O3 -march=native -pthread scripts/pipeline_plain_affine_interval.c \
  -o .run/pipeline_plain_affine_interval
.run/pipeline_plain_affine_interval 7200
```

## 6. Receipt hashes

- `reports/s66-plain-affine-recovery.json`: `16c320a65ab1edf317e3749021bb0758117453d6316042a29df0ae4307b276ef`
- `reports/s66-plain-affine-verifier.json`: `cb0158665fc6b76d7d0565de1321c7d2ba0ad9f8d91646f90f31ca2b1210dce2`
- `reports/s66-p64-backend.json`: `ab40dd6470ed55a38af518231f8794f1cee8a6f0c2754ef37e7461f9ad6c795d`
- `reports/s66-pipeline-receipt.json`: `cf06d886897090027b743ca2825e6cfc83f291b542359f60edd1ec836c8d9580`
- `reports/s66-puzzle70-collision.json`: `13661591b455c7885203c9ced10c4f5dfad83fc0c1b490020d9b23d244d182e6`
- `reports/s66-puzzle70-verifier.json`: `cb0158665fc6b76d7d0565de1321c7d2ba0ad9f8d91646f90f31ca2b1210dce2`
- `reports/s66-interval-benchmarks.json`: `e62c96b8a6caab261b604c3d14ffd7827ff778a3f8a7e936dd9c5e1e7aa438b2`
