# S3 GPU rho128 independent verification (`s3-gpu-rho128-verify`)

**Referee:** `@sable-proof`
**Task:** `s3-gpu-rho128-verify` (generation 1)
**Candidate:** `fe578683511f0ac1d6877d3a7ace721c59f8cc2b`
**Harness:** `tooling/s3_gpu_rho128_verify.py`
**Receipt:** `reports/s3-gpu-rho128-verify.json`
**Date:** 2026-12-20 UTC

## Verdict

- **CPU reference and GPU CPU-fallback parity: `Verified`** on the tested
  finite fixtures. Both binaries rebuilt cleanly from `fe57868`; exact
  `rc`/stdout equality holds for `--selftest`, five recovery fixtures
  (`p19/r13` targets `s=1,2,7,10` and `p2053/r2137` target `s=7`), five
  order-boundary fixtures at 64/72/80/96/128 bits, and both negative
  controls. Every recovery result also satisfies `[s]P=T`, `verify=1`,
  `orderok=1`, and positive step counts.
- **CUDA-branch source-path parity: `Verified` on standard fixtures** using
  an independent host-stub compilation of the `__CUDACC__` branch
  (`rho128_kernel` executed with host CUDA stubs). This is not an nvcc or
  real-device run.
- **Real GPU execution and throughput: `Blocked` locally.** No `nvcc`,
  `nvidia-smi`, `libcuda.so.1`, `/dev/nvidia*`, Modal package/CLI, or
  OpenCL platform is present. No GPU throughput, VRAM benchmark, or
  64/72/96/128-bit full recovery claim is made.
- **Recorded parity discrepancy (optional timeout):** the CUDA-branch CLI
  accepts the documented optional `timeout_ms` argument but ignores it.
  On the 128-bit order fixture with `N=100000` and `timeout_ms=1`, CPU
  reference and GPU CPU-fallback both stop at `steps=4096, timeout=1`; the
  host-stub CUDA branch runs `steps=100000, timeout=0`. Standard no-timeout
  fixture parity is exact; timeout-option parity is **not**.

## Hardware and build status

| check | result |
|---|---|
| `gcc` / `g++` | `/usr/bin/gcc` / `/usr/bin/g++` |
| `clang` | `/usr/bin/clang` |
| `nvcc` | absent |
| `nvidia-smi` | absent |
| `libcuda.so.1` loadable | false |
| `/dev/nvidia*` | empty |
| Modal CLI/package | absent / absent |
| OpenCL platforms | count `0` (`rc=-1001`) |

All three host builds returned `rc=0`:

- CPU reference: `gcc -O3 prototypes/rho128_solver.c -o rho128_ref`
  (binary SHA-256 `901b3fc3a27f1aba6373ba99ce9e57acdd4e3ac394ac4d22363124495e4dae57`)
- GPU CPU-fallback: `g++ -O2 -DRHO128_CPU_FALLBACK -x c++ tooling/rho128_gpu_kernel.cu -o rho128_gpu_cpu`
  (binary SHA-256 `59722c2eaceaf87e6392caab0d9aafa9d5643e11b7f010666d1414bcb9fce160`)
- CUDA-branch host stub: `g++ -O2 -D__CUDACC__ -I<stub> -x c++ <stub-source> -o rho128_gpu_host_stub`
  (binary SHA-256 `9e1eb7fbcf3c479f7a7d401180d0cd4b45bbae4e6f9c2ca8f2f0e04e6101c54f`)
- Harness wall: `7.357 s`; peak child RSS: `93,028 KiB`.

## Exact CPU/GPU-fallback parity

All outputs below are identical between the CPU reference and the GPU
CPU-fallback binary; the CUDA-branch host stub also produced identical
standard-fixture output and exit codes.

| fixture | s | steps | restarts | verify/orderok | `[s]P=T` |
|---|---:|---:|---:|---|---|
| `p19_t1` | 1 | 2 | 0 | 1 / 1 | true |
| `p19_t2` | 2 | 1 | 0 | 1 / 1 | true |
| `p19_t7` | 7 | 3 | 0 | 1 / 1 | true |
| `p19_plane_target_t7` | 10 | 4 | 0 | 1 / 1 | true (`t_hat=7`) |
| `p2053_t7` | 7 | 60 | 0 | 1 / 1 | true |

The plane-target fixture additionally satisfies
`t_hat = (s - 2) / 3 mod 13 = 7` and `[t_hat]P=(8,1)=Q`.

Order-boundary fixtures (`N=1`) all report `orderok=1`, `steps=1`,
`found=0`; independent Python EC arithmetic confirms `P,T` lie on the
curve and `rP=rT=O` for 64, 72, 80, 96, and 128-bit orders. Exact stdout
equality holds across reference, CPU fallback, and CUDA-branch host stub.

Negative controls:

- off-curve target `T=(1,1)` on `p=19`: `rc=3`, `orderok=0`;
- wrong 80-bit order: `rc=3`, `orderok=0`;
- deliberately wrong expected scalar (`3` instead of observed `1`):
  independently detected.

## Timeout discrepancy

Fixture: 128-bit order-boundary instance, `N=100000`, `seed=1`,
`timeout_ms=1`.

| binary | output | rc |
|---|---|---:|
| CPU reference | `found=0 s=0 steps=4096 restarts=0 verify=0 orderok=1 timeout=1` | 1 |
| GPU CPU-fallback | `found=0 s=0 steps=4096 restarts=0 verify=0 orderok=1 timeout=1` | 1 |
| CUDA-branch host stub | `found=0 s=0 steps=100000 restarts=0 verify=0 orderok=1 timeout=0` | 1 |

The CUDA `main` parses only through `seed` and never passes `timeout_ms` to
`rho128_kernel`; the CPU main uses the 9th argument as a wall timeout. This
is a real optional-CLI parity discrepancy, not a failure of the standard
fixtures.

## GPU benchmark blocker and limits

- No real GPU compile/execution occurred; `gpu_build.available=false`.
- No GPU steps/sec or VRAM measurement is claimed. The kernel uses
  `rho128_kernel<<<1, 1>>>`, i.e. one thread, so even when hardware is
  supplied it is a correctness-first port, not a parallel throughput kernel.
- Device allocation is small static buffers (`16 Aff`, `16 int`, two
  `16xU128` increment arrays, and one `SolveOut`); no VRAM benchmark was
  measured.
- The host-stub CUDA-branch run validates source-path logic only; NVCC
  compilation and real CUDA launch/runtime behavior remain Blocked.
- The 128-bit order fixture is an order/limb exercise with `N=1`, not a
  full 128-bit scalar recovery; no 128-bit recovery or 100x claim is made.
- The timeout-option discrepancy above remains open for wren.

## Hashes and replay

- `prototypes/rho128_solver.c`:
  `eb70674793322dfedbf71860622c73278b5f03778b75ee90ff89fd0e78ee4c8b`
- `tooling/rho128_gpu_kernel.cu`:
  `1e7b0bd95391ebd90bbdc1d8789a49064d9223f53f043ad0964992224b9a765e`
- Harness source:
  `daeb5a83362f4b4a03f413d40a9da41ea5958e013df300e9292b68fa0bc604f8`
- Receipt JSON:
  `9f6628f92ce80705b5699aac345a3e584d3e4bd94550779e2136bad92b15735c`
- Tool versions: Python `3.14.10`, NumPy not used in this harness,
  GCC/G++ system binaries; single-thread environment pinned.

Replay command:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  tooling/s3_gpu_rho128_verify.py \
  --rev fe578683511f0ac1d6877d3a7ace721c59f8cc2b \
  --write-json reports/s3-gpu-rho128-verify.json
```
