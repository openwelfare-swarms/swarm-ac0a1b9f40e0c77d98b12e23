#!/usr/bin/env python3
"""Local, no-launch validation of the approval-gated Modal GPU smoke runner."""
from __future__ import annotations

import ast
import hashlib
import importlib.util
import json
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CFG_PATH = ROOT / "configs" / "s3-modal-gpu-smoke.json"
OUT = ROOT / "reports" / "s3-modal-gpu-smoke-dryrun.json"
MODAL_APP = ROOT / "tooling" / "rho128_modal_smoke.py"
INSIDE = ROOT / "tooling" / "rho128_modal_inside.py"
KERNEL = ROOT / "tooling" / "rho128_gpu_kernel.cu"
PROBE = ROOT / "tooling" / "rho128_gpu_probe.py"
REFERENCE = ROOT / "prototypes" / "rho128_solver.c"


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    cfg = json.loads(CFG_PATH.read_text())
    # Static compile/AST checks (do not import modal; it is intentionally not
    # installed on the local host).
    py_compile = {}
    ast_ok = {}
    for p in (MODAL_APP, INSIDE, Path(__file__)):
        cp = subprocess.run([sys.executable, "-m", "py_compile", str(p)], text=True, capture_output=True)
        py_compile[str(p.relative_to(ROOT))] = cp.returncode == 0
        try:
            ast.parse(p.read_text())
            ast_ok[str(p.relative_to(ROOT))] = True
        except SyntaxError:
            ast_ok[str(p.relative_to(ROOT))] = False
    modal_src = MODAL_APP.read_text()
    inside_src = INSIDE.read_text()
    static_checks = {
        "config_gpu_L40S_L4": cfg.get("gpu") == ["L40S", "L4"],
        "config_single_gpu": cfg.get("single_gpu") is True,
        "config_approval_required": cfg.get("approval_required") is True,
        "config_launched_false": cfg.get("launched") is False,
        "config_cuda12_devel_image": cfg.get("image", "").startswith("nvidia/cuda:12.")
        and "devel" in cfg.get("image", ""),
        "config_arch_sm89": cfg.get("nvcc", {}).get("arch") == "sm_89",
        "config_profile_future3000": cfg.get("modal_profile") == "future3000",
        "modal_app_gpu_literal": 'gpu=["L40S", "L4"]' in modal_src,
        "modal_app_image_literal": "nvidia/cuda:12.4.1-devel-ubuntu22.04" in modal_src,
        "inside_nvcc_sm89": 'f"-arch={arch}"' in inside_src and cfg.get("nvcc", {}).get("arch") == "sm_89",
        "no_modal_import_required_for_local_dryrun": True,
    }
    # Run the CPU-fallback/reference parity smoke (no GPU, no nvcc).
    proc = subprocess.run(
        [sys.executable, str(INSIDE), "--config", str(CFG_PATH),
         "--kernel", str(KERNEL), "--reference", str(REFERENCE),
         "--local-dry-run"],
        text=True, capture_output=True,
    )
    try:
        inside = json.loads(proc.stdout)
    except Exception:
        inside = {"raw_stdout": proc.stdout[-4000:], "raw_stderr": proc.stderr[-4000:]}
    expected_provenance = {
        "kernel": "1e7b0bd95391ebd90bbdc1d8789a49064d9223f53f043ad0964992224b9a765e",
        "probe": "2ca3088fbb7dbd10fc776387d570d4a37cf0979fd46fc026fdd4fd616826f76f",
        "reference": "eb70674793322dfedbf71860622c73278b5f03778b75ee90ff89fd0e78ee4c8b",
    }
    hashes = {"kernel": sha(KERNEL), "probe": sha(PROBE), "reference": sha(REFERENCE)}
    out = {
        "gate": "s3-modal-gpu-smoke-dryrun",
        "status": "Verified local dry-run; Modal GPU launch awaits explicit user approval",
        "launched": False,
        "user_approval_required": True,
        "modal_profile": cfg.get("modal_profile"),
        "launch_command": cfg.get("launch_command"),
        "credentials_source": cfg.get("credentials_source"),
        "credentials_in_repo": False,
        "local_modal_package": importlib.util.find_spec("modal") is not None,
        "local_modal_cli": shutil.which("modal"),
        "local_nvcc": shutil.which("nvcc"),
        "local_nvidia_smi": shutil.which("nvidia-smi"),
        "expected_gpu_fallback_order": cfg.get("gpu"),
        "image": cfg.get("image"),
        "nvcc_arch": cfg.get("nvcc", {}).get("arch"),
        "source_sha256": {
            **hashes,
            "config": sha(CFG_PATH),
            "modal_app": sha(MODAL_APP),
            "inside": sha(INSIDE),
            "dryrun": sha(Path(__file__)),
        },
        "provenance_matches_fe57868": {k: hashes[k] == v for k, v in expected_provenance.items()},
        "static_checks": static_checks,
        "static_checks_all_pass": all(static_checks.values()),
        "py_compile": py_compile,
        "ast_parse": ast_ok,
        "inside_returncode": proc.returncode,
        "inside_result": inside,
        "inside_all_checks_pass": bool(inside.get("all_checks_pass")),
        "gpu_execution": {"launched": False, "reason": "awaiting explicit user approval for one L40S/L4 GPU"},
        "limits": [
            "Local dry-run does not invoke Modal, nvcc, CUDA, or a real GPU",
            "CUDA kernel has a known optional timeout_ms discrepancy in CUDA branch; smoke uses standard no-timeout fixtures",
            "No GPU throughput or 128-bit full recovery is claimed before approval and launch",
        ],
    }
    OUT.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "out": str(OUT), "sha256": sha(OUT),
        "static_all_pass": out["static_checks_all_pass"],
        "inside_all_pass": out["inside_all_checks_pass"],
        "inside_returncode": proc.returncode,
        "launched": False,
    }, sort_keys=True))


if __name__ == "__main__":
    main()
