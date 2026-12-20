# Exact 128-bit GPU Pollard-rho kernel port

**Worker:** `@wren-keel`
**Task:** `s3-gpu-rho-128-kernel` (generation 1)
**Kernel:** `tooling/rho128_gpu_kernel.cu`
**CPU-fallback probe:** `tooling/rho128_gpu_probe.py`
**Receipt:** `reports/s3-gpu-rho-128-kernel.json`
**Reference copy:** `prototypes/rho128_solver.c` (exact accepted `a8ce0c5` CPU reference, SHA-256 `eb706747...`)
**Date:** 2026-12-20 UTC

## Verdict

`Verified` CPU-fallback parity; **`Blocked` for local GPU execution**:

- The CUDA kernel source implements exact 128-bit Montgomery arithmetic with
  portable four-32-bit-limb integers (no native `__int128` device
  assumption), Montgomery CIOS multiply/reduction, exact modular
  add/subtract, a 128-bit binary remainder for `rnd128() mod r`, an affine
  Pollard-rho/Brent walk matching the accepted `rho128_solver.c`, and the
  Jacobian `jdbl`/`jadd`/`jadd_mixed`/`jmul` scalar-multiplication helpers
  used for `orderok` and increment setup.
- Compiled with `g++ -O2 -DRHO128_CPU_FALLBACK` and compared byte-for-byte
  (stdout and exit code) against the accepted CPU `rho128_solver.c` on
  recovery, order-check, selftest, and negative fixtures. All matched.
- Local host has no `nvidia-smi`, `nvcc`, `/dev/nvidia*`, loadable
  `libcuda.so.1`, OpenCL platform, or Modal CLI/package. Therefore no
  measured GPU steps/s, VRAM, or 128-bit recovery claim is made here; hardware
  execution waits for the user-provided GPU endpoint.

## Kernel arithmetic and parity design

- `U128` is four little-endian `uint32_t` limbs; `Mod` holds `p`, `n0 =
  -p^{-1} mod 2^32`, `R^2 mod p`, and Montgomery one. `mont_mul` implements
  exact 2-limb-base (four 32-bit limbs) CIOS reduction with an explicit
  carry limb and one conditional subtraction.
- `minv` uses exact Fermat/Montgomery exponentiation `a^(p-2)` (the fixtures
  use prime `p`/`r`; the CPU reference's binary extended gcd gives the same
  unique inverse).
- The affine rho step matches `rho128_solver.c` exactly, including the
  branch index `(low 32 bits of from_mont(X.x)) & 15`, 16 deterministic
  increments, restart loop, Brent power/lambda logic, collision scalar
  `(ta-a)/(b-tb) mod r`, and `[s]P=T` verification. Jacobian `jmul` is used
  for `[r]P`, `[r]T`, and increment construction exactly as in the CPU
  reference (which uses an affine rho walk with Jacobian helpers).
- GPU launch path: host initializes `Mod`/`G`/`T` and the 16 increments, then
  copies increments and the post-increment RNG state to the device; the
  single-thread kernel runs the identical Brent loop with O(1) memory per
  thread. GPU path is `max_steps`-driven; the CPU-fallback path additionally
  supports the CPU reference's wall timeout field.
- Every arithmetic product is guarded by exact limb arithmetic; no `int64`
  or 128-bit native overflow is used.

## CPU-fallback parity fixtures

`g++ -O2 -DRHO128_CPU_FALLBACK` and `gcc -O3 prototypes/rho128_solver.c`:

| fixture | `rho128_gpu_cpu` output | matches CPU ref |
|---|---|---:|
| `--selftest` | `36905833826320337799` | yes |
| `--selftest 1251273800946979862135` | `1251273800946979862135` | yes |
| p19/r13 T=2P (`T=(18,18)`, seed 1) | `found=1 s=2 steps=1 restarts=0 verify=1 orderok=1 timeout=0` | yes |
| p19/r13 T=7P (`T=(8,1)`, seed 1) | `found=1 s=7 steps=3 restarts=0 verify=1 orderok=1 timeout=0` | yes |
| p19/r13 T=P (`T=(4,3)`, seed 1) | `found=1 s=1 steps=2 restarts=0 verify=1 orderok=1 timeout=0` | yes |
| p19/r13 plane target T=[10]P (`T=(6,16)`, seed 1) | `found=1 s=10 steps=4 restarts=0 verify=1 orderok=1 timeout=0`; `t_hat=7`, `[t_hat]P=(8,1)=Q` | yes |
| p2053/r2137 T=7P (`T=(962,823)`, seed 1) | `found=1 s=7 steps=60 restarts=0 verify=1 orderok=1 timeout=0` | yes |
| 64-bit order check (`r=9223372043186831161`) | `found=0 s=0 steps=1 restarts=0 verify=0 orderok=1 timeout=0` | yes |
| 72-bit order check (`r=2361183241510625264539`) | `found=0 s=0 steps=1 restarts=0 verify=0 orderok=1 timeout=0` | yes |
| 80-bit order check (`r=604462909807592329608967`) | `found=0 s=0 steps=1 restarts=0 verify=0 orderok=1 timeout=0` | yes |
| 96-bit order check (`r=39614081257132382897612079151`) | `found=0 s=0 steps=1 restarts=0 verify=0 orderok=1 timeout=0` | yes |
| 128-bit order check (`r=170141183460469231734973934507085022423`) | `found=0 s=0 steps=1 restarts=0 verify=0 orderok=1 timeout=0` | yes |

`[r]P=O` and `[r]T=O` were independently checked in Python for all five
order fixtures. `sP_equals_T` and the p19 plane `[t_hat]P=Q` check are true.

### Negative controls

| control | observed output | status |
|---|---|---|
| off-curve target `T=(1,1)` on p19/r13 | `found=0 ... orderok=0` (`rc=3`) | matches CPU ref |
| wrong order `r=604462469807592329608967` for 80-bit fixture | `found=0 ... orderok=0` (`rc=3`) | matches CPU ref |
| wrong expected index (`expected=3` vs observed `s=2`) | detected | yes |

## Local hardware probe / GPU-blocked status

From `tooling/rho128_gpu_probe.py`:

- `nvidia-smi`: absent
- `nvcc`: absent
- `/dev/nvidia*`: none
- `libcuda.so.1`: not loadable
- OpenCL: `clGetPlatformIDs` rc `-1001`, count `0`
- Modal CLI/package: absent / false
- `g++`/`gcc`: GCC `16.2.1`; Python `3.14.10`

The CUDA branch also passed a host-C++ syntax stub (`-D__CUDACC__` with a
minimal `cuda_runtime.h`; `stub_cuda_branch_compile.rc=0`); this is not a
substitute for `nvcc` or GPU execution.

## Reproduce

```bash
cd /home/majorplayer/Projects/owf-curve-research-worktrees/wren-keel
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \
  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \
  tooling/rho128_gpu_probe.py
```

- Exit `0`; wall `3.72 s`; peak RSS `22,116 KiB`.
- `rho128_gpu_kernel.cu` SHA-256
  `1e7b0bd95391ebd90bbdc1d8789a49064d9223f53f043ad0964992224b9a765e`.
- `rho128_solver.c` reference SHA-256
  `eb70674793322dfedbf71860622c73278b5f03778b75ee90ff89fd0e78ee4c8b`.
- `rho128_gpu_probe.py` SHA-256
  `2ca3088fbb7dbd10fc776387d570d4a37cf0979fd46fc026fdd4fd616826f76f`.
- `reports/s3-gpu-rho-128-kernel.json` SHA-256
  `75e44deea45d769bbb55f0e67221a2b00f559aba478c8931c220cf912644d348`.

## Limits

- CPU-fallback parity is `Verified` on the fixtures above; **GPU execution,
  throughput, and VRAM are `Blocked`** on this host.
- No 128-bit recovery claim: generic order `r~2^127` needs about `2^63.5`
  rho steps; the 128-bit fixtures exercise 128-bit arithmetic through
  `[r]P=O/[r]T=O`, while actual `found=1` recovery is measured on the small
  p19/p2053 fixtures.
- The CPU reference rho walk is affine; Jacobian `jmul/jadd/jdbl` helpers
  are ported and tested via order/increment paths. No GPU speedup, 100x, or
  256-bit claim.
