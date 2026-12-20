# Correctness-first GPU rho kernel port (`s3-gpu-rho-kernel-port`)

**Worker:** `@sable-proof`
**Task:** `s3-gpu-rho-kernel-port` (generation 1)
**Source:** accepted CPU oracle `d6099c6` / `prototypes/rho64_solver.c`
**Kernel:** `tooling/rho64_gpu_kernel.cu`
**Probe:** `tooling/rho64_gpu_probe.py`
**Receipt:** `reports/s3-gpu-rho-kernel-port.json`
**Date:** 2026-12-20 UTC

## Verdict

`Verified` for the correctness-first **CPU-fallback equivalence** of the
CUDA kernel source and the accepted CPU rho64 reference on exact small
fixtures. `Blocked` for actual GPU execution/benchmarking on this host:
there is no NVIDIA device, no `nvidia-smi`/`nvcc`, no loadable
`libcuda.so.1`, no OpenCL platform, and no Modal CLI/package/auth. No GPU
throughput or CPU-vs-GPU comparison is claimed.

## Kernel port

`tooling/rho64_gpu_kernel.cu` implements the exact plane-target
Brent/Pollard-rho recurrence:

- affine EC addition over prime `p`, exact 64-step shift-add modular
  multiplication (no unchecked 64-bit product), exact multiplicative
  inverse via Fermat `a^(p-2) mod p` for prime `p`;
- 16-entry increment table and Brent/Tortoise-hare collision loop;
- `__global__` `rho_kernel` plus a host `main` launcher under `__CUDACC__`;
- a `-DRHO64_CPU_FALLBACK` host path using the same arithmetic and loop
  for validation without CUDA.

The port is deliberately correctness-first and covers `uint64_t` `p`/`r`
with exact products (the accepted CPU `rho64_solver.c` scope). It does not
implement 128-bit field moduli; a larger modulus would require a wider
device word/reduction. The GPU launch wrapper and kernel have not been
compiled with `nvcc` here because `nvcc` is absent.

## Hardware/auth probe

Fresh local evidence from `tooling/rho64_gpu_probe.py`:

| probe | observed |
|---|---|
| `nvidia-smi` | absent |
| `nvcc` | absent |
| `/dev/nvidia*` | none |
| `libcuda.so.1` loadable | false |
| OpenCL platforms | `clGetPlatformIDs` rc `-1001`, count `0` |
| Modal CLI | absent |
| Python `modal` package | absent |
| `gcc` / `g++` | `/usr/bin/gcc` available |

There is no GPU or CUDA runtime on this host, so hardware benchmarking and
a true GPU-vs-CPU throughput claim are **Blocked** by hardware, not by a
kernel algorithm issue. Exact command/result data are in the JSON receipt.

## CPU-fallback exact validation

Commands:

```bash
g++ -O2 -Wall -DRHO64_CPU_FALLBACK -x c++ \
  tooling/rho64_gpu_kernel.cu -o /tmp/rho64_gpu_cpu
python tooling/rho64_gpu_probe.py
```

The probe compiles the same kernel source in CPU-fallback mode and runs
the accepted C reference solver compiled from
`/tmp/sable-proof-swarm8/budget-41c152a/prototypes/rho64_solver.c`:

| fixture | GPU fallback stdout | CPU reference stdout | equal |
|---|---|---|---|
| `p=19,r=13,P=(4,3),T=(18,18),seed=1` | `found=1 s=2 steps=8 verify=1` | `found=1 s=2 steps=8 verify=1` | yes |
| `p=19,r=13,P=(4,3),T=(8,1),seed=1` | `found=1 s=7 steps=6 verify=1` | `found=1 s=7 steps=6 verify=1` | yes |
| `p=2053,r=2137,P=(1931,1838),T=(962,823),seed=1` | `found=1 s=7 steps=404 verify=1` | `found=1 s=7 steps=404 verify=1` | yes |

The recovered `s` values convert to `t_hat=2,7,7` for the target construct;
the exact `verify=1` is the kernel's `[s]P=T` check, and independent Python
`[t_hat]P=Q` checks were recorded in the preceding CPU audit (`a25ebb5`).
A wrong expected target index (`s=1` found where `2` was expected) and an
off-subgroup target both fail verification as required; the CPU reference
and fallback produce identical failure output.

## Hashes and limits

- `tooling/rho64_gpu_kernel.cu`: `ed9e87db61e5916d51874ea988692382742a06b3bbcfc8145869741b31abde22`
- `tooling/rho64_gpu_probe.py`: `d28d4b9d88b49c03ec1f7e0cfddeba00b909c7d40a7319381dea5b26831ac503`
- `reports/s3-gpu-rho-kernel-port.json`: `24af518ed5660186c4bca1c1267cabceeb68dd1e60dc30b6212ac48e31bc8993`

No GPU speedup, memory/throughput benchmark, 128-bit field claim, 100x,
asymptotic, or 256-bit claim is made. Actual CUDA execution requires a
CUDA-capable GPU and `nvcc`/driver; Modal auth is a separate blocker.
