#!/usr/bin/env python3
"""Approval-gated Modal single-GPU smoke runner for the exact 128-bit rho kernel.

Do not run automatically.  From WSL with the user's existing Modal credentials:

    MODAL_PROFILE=future3000 modal run tooling/rho128_modal_smoke.py

This requests one GPU from ["L40S", "L4"], uses a CUDA 12 devel image, compiles
with nvcc -arch=sm_89, and returns the structured GPU/CPU parity and one-thread
throughput receipt.  Credentials are read only by the Modal CLI, never copied
into the repo or printed here.
"""
from __future__ import annotations

import json
import subprocess
from pathlib import Path

import modal

ROOT = Path(__file__).resolve().parent.parent
CUDA_IMAGE = "nvidia/cuda:12.4.1-devel-ubuntu22.04"

IMAGE = (
    modal.Image.from_registry(CUDA_IMAGE, add_python="3.11")
    .apt_install("g++")
    .add_local_file(str(ROOT / "tooling/rho128_gpu_kernel.cu"),
                    "/root/rho128_gpu_kernel.cu", copy=True)
    .add_local_file(str(ROOT / "prototypes/rho128_solver.c"),
                    "/root/rho128_cpu_reference.c", copy=True)
    .add_local_file(str(ROOT / "tooling/rho128_modal_inside.py"),
                    "/root/rho128_modal_inside.py", copy=True)
    .add_local_file(str(ROOT / "tooling/rho128_gpu_probe.py"),
                    "/root/rho128_gpu_probe.py", copy=True)
    .add_local_file(str(ROOT / "configs/s3-modal-gpu-smoke.json"),
                    "/root/s3-modal-gpu-smoke.json", copy=True)
)

app = modal.App("owf-s3-rho128-gpu-smoke")


@app.function(
    image=IMAGE,
    gpu=["L40S", "L4"],
    cpu=1.0,
    memory=4096,
    timeout=600,
)
def rho128_gpu_smoke():
    cmd = [
        "python3", "/root/rho128_modal_inside.py",
        "--config", "/root/s3-modal-gpu-smoke.json",
        "--kernel", "/root/rho128_gpu_kernel.cu",
        "--reference", "/root/rho128_cpu_reference.c",
    ]
    proc = subprocess.run(cmd, text=True, capture_output=True)
    try:
        result = json.loads(proc.stdout)
    except Exception:
        result = {
            "gate": "s3-modal-gpu-smoke-inside",
            "returncode": proc.returncode,
            "raw_stdout": proc.stdout[-4000:],
            "raw_stderr": proc.stderr[-4000:],
            "status": "Blocked: Modal inside harness did not return JSON",
        }
    result["modal_inside_returncode"] = proc.returncode
    return result


@app.local_entrypoint()
def main():
    result = rho128_gpu_smoke.remote()
    print(json.dumps(result, indent=2, sort_keys=True))
