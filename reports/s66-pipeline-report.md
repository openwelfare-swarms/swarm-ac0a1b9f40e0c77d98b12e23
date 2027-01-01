# s66-pipeline-break-rho

**Status:** Puzzle #70 scalar recovery and independent `[t]G=Q` verification
are **Verified**. The 24-endomorphism interval backend is executed and
measured; the fresh 64-bit public-input recovery beats the matched rho
reference; the p64 K-law sparse-tree ledger is separately **charged below
the ceiling**, with its global `H_0` construction still open.

## 1. Public-input Puzzle #70 recovery

The collision backend receives only the public secp256k1 generator, target,
interval `[2^69,2^70)` and public automorphism constants.  The known scalar
is absent from the solver input and from the orchestrator source.

```text
t_hat        = 0x349b84b6431a6c4ef1
updates      = 21,145,439,232
distinguished endpoints = 322,902
orbit hits   = 1
rejected     = 0
wall         = 835.119 s
rate         = 25,320,261 updates/s
group adds   = 21,146,407,938 (updates + 3*dps at DP canonicalization)
```

The independent clean-process verifier receives only `(p,a,b,G,Q,range,r,t)`
and reports:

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

## 2. Matched interval benchmarks and misses

All four 10-second benchmark runs missed (`found=0`), and their exact outputs
are retained in `reports/s66-interval-benchmarks.json`.

| Backend | 10 s updates | updates/s | outcome |
|---|---:|---:|---|
| `plain-s24` DP16 | 141,569,024 | 14,155,487 | miss |
| `plain-affine` (matched to orbit-endpoint parameters) | 298,113,792 | 29,809,207 | miss |
| `orbit-full` (24 orbits every state) | 49,757,184 | 4,975,172 | miss |
| `orbit-endpoint` (24 orbits at DPs) | 293,261,312 | 29,313,977 | miss |

The required 24-endomorphism endpoint backend is `5.89x` faster than the
per-state orbit backend and `2.07x` faster than the plain `s24` DP16
baseline.  The matched plain-affine backend is `1.7%` faster than
`orbit-endpoint` at the same walk parameters and expected updates.  This is
the measured consequence of `[2^69,2^70)` not being invariant under scalar
`lambda` or `mu`: orbit canonicalization does not reduce the interval state
space, and it does not reduce the observed update count.

Against the 8x-scaled old 64-bit rho budget (`9,109,561,288` steps /
`1,549.672 s`, an estimate only), the recovered Puzzle #70 walk is
`1.86x` faster in wall time (`835.119 s`) while using more updates because
the interval is not orbit-invariant.  The strongest matched local baseline
is the same interval walk family; the receipt reports misses and throughput
for every variant rather than hiding them.

## 3. Fresh 64-bit public-input control

The orchestrator ran a fresh public-input 24-orbit rho control on the p64
group.  The harness secret was generated outside the solver and was not
passed to it.

```text
t_hat        = 1164115433906158533
updates      = 371,356,672
wall         = 23.191 s
[t_hat]P = Q true (independent clean-process verifier)
```

This is `3.07x` fewer updates and `8.35x` faster wall time than the old
matched `1,138,695,161`-step / `193.709 s` reference.  The full 14-seed
previously retained comparator sweep remains recorded in
`reports/s60-quad-endomorphism-orbit-sweep.json` (4/14 hits under the old cap,
best 379,447,552 updates / 21.78 s).

## 4. p64 finite-ring K-law stage (separate)

The p64 stage is deliberately kept separate from the collision backend.

- Actual p64 K tensor: 48 nonzeros; last-column slice costs `[39,39,40]`.
- Cedar 41f28cc sparse-tree ledger:
  `640,656,352` charged field operations, ceiling `1,138,695,161`, margin
  `498,038,809`.
- Fresh replay of the p67 radix/K edge and root-free full-plane contraction:
  85,264 value/tangent states, 0 value mismatches, 0 derivative mismatches,
  0/405 output mismatches.
- The p64 public-point 405 value plus four first-variation tensor has been
  computed from the K-law Lucas recurrence; its output SHA-256 is
  `3a13ae809a0b94d7348e24d7f785abf0b26df78b16e02edf3ae31aacaf9672a7`.

Important separate limitation: the advisor's corrected six-level character
tree closes on p67 with `369,664` ordered leaves (`185,136` folded leaves),
but the explicit K-driven construction of the lower-digit input blocks
`H_0` is still open and does not fit the remaining `42,644,738` gates in the
advisor's explicit construction.  Thus the `640,656,352`-gate ledger is a
charged p64 sparse-tree circuit, not yet a complete numerical p64 global
sweep.  This is not claimed as a closed global p64 circuit.

## 5. Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python -B \
  scripts/run_pipeline.py \
  --collision-json reports/s66-puzzle70-collision.json \
  --run-p64 --p64-timeout 300 \
  --fresh64-seed 1 --fresh64-max-steps 350000 --fresh64-timeout 90 \
  --json-out reports/s66-pipeline-receipt.json
```

The collision run itself is reproducible with:

```sh
cc -O3 -march=native -pthread scripts/pipeline_orbit_endpoint_interval.c \
  -o .run/pipeline_orbit_endpoint_interval
.run/pipeline_orbit_endpoint_interval 7200
```

## 6. Receipt hashes

- `reports/s66-pipeline-receipt.json`: `b45e6160355e5a68cbab8ddefbe41905308c4ac75c42fe525574351cc534ae1a`
- `reports/s66-puzzle70-collision.json`: `13661591b455c7885203c9ced10c4f5dfad83fc0c1b490020d9b23d244d182e6`
- `reports/s66-puzzle70-verifier.json`: `cb0158665fc6b76d7d0565de1321c7d2ba0ad9f8d91646f90f31ca2b1210dce2`
- `reports/s66-interval-benchmarks.json`: `e62c96b8a6caab261b604c3d14ffd7827ff778a3f8a7e936dd9c5e1e7aa438b2`
- `reports/s66-p64-backend.json`: `b3841da775b02f839b9aba1b59ed3045f1aa07c6646095d3b97aef6ea6622c02`
