# Approval-gated Modal GPU smoke (`s3-modal-gpu-smoke`)

- **Status:** `Prepared` — local dry-run `Verified` (CPU fallback/reference parity); **Modal GPU not launched**; explicit user approval required.
- **Runner:** `tooling/rho128_modal_smoke.py` (`modal.App("owf-s3-rho128-gpu-smoke")`), `tooling/rho128_modal_inside.py`, `configs/s3-modal-gpu-smoke.json`.
- **Kernel/probe/reference:** `tooling/rho128_gpu_kernel.cu` (SHA-256 `1e7b0bd9…`), `tooling/rho128_gpu_probe.py` (`2ca3088f…`), `prototypes/rho128_solver.c` (`eb706747…`), all matching pinned `fe57868` provenance.
- **GPU request:** one GPU from `["L40S", "L4"]` (`single_gpu=true`), image `nvidia/cuda:12.4.1-devel-ubuntu22.04` (CUDA 12 devel), compile `nvcc -O2 -arch=sm_89`; function `cpu=1.0`, `memory=4096 MiB`, `timeout=600 s`.
- **Credential handling:** uses the existing WSL Modal profile `future3000` (`/home/prop_/.modal.toml`); no token is copied to the repo or logged. Launch command (not executed yet):

```bash
MODAL_PROFILE=future3000 modal run tooling/rho128_modal_smoke.py
```

## Inside-container smoke (runs only after user approval)

1. Require exactly one GPU (`nvidia-smi -L` and query `name,memory.total,driver_version`).
2. Compile exact CUDA `nvcc -O2 -arch=sm_89 tooling/rho128_gpu_kernel.cu`, CPU fallback with `g++ -DRHO128_CPU_FALLBACK`, and CPU reference with `gcc -O3 prototypes/rho128_solver.c`.
3. Compare GPU vs CPU fallback/reference exactly on `--selftest` (including `1251273800946979862135`), small recoveries (`p19/r13` targets `s=7,10` and `p2053/r2137` `s=7`), 64/72/80/96/128-bit `orderok=1` one-step fixtures, and two negative controls; independently verify `[s]P=T`, plane `t_hat`, `orderok`, and `t_hat` reconstruction.
4. Measure one-thread `<<<1,1>>>` throughput on the 128-bit order fixture (`1,000,000` steps, no optional timeout; the CUDA branch's known `timeout_ms` omission is avoided).

## Local dry-run receipt

Local host has no `modal`, `nvcc`, `nvidia-smi`, or GPU; it ran `tooling/rho128_modal_dryrun.py` without launching Modal:
- static checks all pass (`gpu=["L40S","L4"]`, CUDA 12 devel image, `sm_89`, single GPU, approval gate, `future3000` profile);
- CPU fallback and reference compile cleanly; exact parity checks pass 2/2 selftests, 3/3 recoveries, 5/5 order fixtures, 2/2 negatives;
- local one-thread CPU fallback throughput `172,591 steps/s` vs reference `693,107 steps/s` at 1m steps (not a GPU result);
- `launched=false`, `gpu_execution` pending approval; no GPU/128-bit recovery claim yet.

Receipt: `reports/s3-modal-gpu-smoke-dryrun.json` (SHA-256 `8563428863ffa6cfbcb8a07750644f16800f23d47bfd73ad3a66e335f46e7989`).
