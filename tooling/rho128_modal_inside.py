#!/usr/bin/env python3
"""Approval-gated Modal GPU smoke work inside the CUDA 12 devel container.

Compiles the exact 128-bit CUDA rho kernel with nvcc -arch=sm_89, runs
nvidia-smi/single-GPU checks, compares GPU against the CPU fallback and the
accepted CPU reference on small fixtures, checks [s]P=T/orderok, and measures
one-thread steps/s.  In --local-dry-run mode it uses only the CPU fallback and
reference (no GPU/nvcc is required).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run(cmd, timeout=180):
    env = dict(os.environ)
    env["PATH"] = "/usr/local/cuda/bin:" + env.get("PATH", "")
    t0 = time.perf_counter()
    try:
        p = subprocess.run(cmd, text=True, capture_output=True, timeout=timeout, env=env)
        return {
            "command": cmd, "returncode": p.returncode,
            "stdout": p.stdout, "stderr": p.stderr,
            "wall_seconds": time.perf_counter() - t0,
        }
    except subprocess.TimeoutExpired as e:
        out = e.stdout.decode() if isinstance(e.stdout, bytes) else (e.stdout or "")
        err = e.stderr.decode() if isinstance(e.stderr, bytes) else (e.stderr or "")
        return {
            "command": cmd, "returncode": 124, "stdout": out, "stderr": err,
            "wall_seconds": time.perf_counter() - t0, "timeout": True,
        }


def parse_fields(stdout):
    out = {}
    for tok in stdout.strip().split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            try:
                out[k] = int(v)
            except ValueError:
                pass
    return out


def ec_add(p, A, P, Q):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        m = (3 * x1 * x1 + A) * pow(2 * y1, -1, p) % p
    else:
        m = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (m * m - x1 - x2) % p
    return x3, (m * (x1 - x3) - y1) % p


def ec_mul(p, A, k, P):
    out = None
    base = P
    while k:
        if k & 1:
            out = ec_add(p, A, out, base)
        base = ec_add(p, A, base, base)
        k >>= 1
    return out


def compact_run(r):
    return {
        "command": r["command"], "returncode": r["returncode"],
        "stdout": r["stdout"].strip(), "stderr_tail": r["stderr"][-1000:],
        "wall_seconds": r["wall_seconds"], "timeout": r.get("timeout", False),
    }


def run_triplet(execs, args, timeout=180):
    rows = {}
    for name, exe in execs.items():
        rows[name] = run([str(exe), *map(str, args)], timeout=timeout) if exe else None
    vals = [r for r in rows.values() if r is not None]
    equal = len(vals) >= 2 and all(
        r["returncode"] == vals[0]["returncode"] and r["stdout"] == vals[0]["stdout"]
        for r in vals[1:]
    )
    return {
        "args": list(map(str, args)),
        "results": {k: (compact_run(v) if v else None) for k, v in rows.items()},
        "exact_stdout_equal": equal,
        "fields": parse_fields(vals[0]["stdout"]) if vals else {},
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="/root/s3-modal-gpu-smoke.json")
    ap.add_argument("--kernel", default="/root/rho128_gpu_kernel.cu")
    ap.add_argument("--reference", default="/root/rho128_cpu_reference.c")
    ap.add_argument("--local-dry-run", action="store_true")
    args = ap.parse_args()
    cfg = json.loads(Path(args.config).read_text())
    build = Path("/tmp/rho128_modal_build")
    build.mkdir(parents=True, exist_ok=True)
    kernel = Path(args.kernel)
    reference = Path(args.reference)
    out = {
        "gate": "s3-modal-gpu-smoke-inside",
        "mode": "local_dry_run" if args.local_dry_run else "modal_gpu",
        "config_profile": cfg.get("modal_profile"),
        "image": cfg.get("image"),
        "gpu_requested": cfg.get("gpu"),
        "single_gpu_required": cfg.get("single_gpu"),
        "nvcc_arch": cfg.get("nvcc", {}).get("arch"),
        "kernel_sha256": sha(kernel),
        "reference_sha256": sha(reference),
        "probe_sha256": sha(Path(__file__).parent / "rho128_gpu_probe.py")
        if (Path(__file__).parent / "rho128_gpu_probe.py").exists() else None,
    }
    gpu_available = False
    if not args.local_dry_run:
        smi = shutil.which("nvidia-smi")
        nvcc = shutil.which("nvcc")
        out["tools"] = {"nvidia_smi": smi, "nvcc": nvcc, "gcc": shutil.which("gcc"), "g++": shutil.which("g++")}
        if not smi or not nvcc:
            out["status"] = "Blocked: nvidia-smi or nvcc missing in Modal container"
            print(json.dumps(out, sort_keys=True))
            return 2
        smi_list = run([smi, "-L"], timeout=30)
        smi_query = run([smi, "--query-gpu=name,memory.total,driver_version", "--format=csv,noheader"], timeout=30)
        gpu_lines = [ln for ln in smi_query["stdout"].splitlines() if ln.strip()]
        out["nvidia_smi"] = {"list": compact_run(smi_list), "query": compact_run(smi_query), "gpu_count": len(gpu_lines)}
        if len(gpu_lines) != 1:
            out["status"] = f"Blocked: expected exactly one GPU, got {len(gpu_lines)}"
            print(json.dumps(out, sort_keys=True))
            return 2
        gpu_available = True

    gpu_bin = build / "rho128_gpu"
    cpu_bin = build / "rho128_gpu_cpu"
    ref_bin = build / "rho128_cpu_ref"
    out["builds"] = {}
    out["builds"]["cpu_fallback"] = compact_run(run(["g++", "-O2", "-DRHO128_CPU_FALLBACK", "-x", "c++", str(kernel), "-o", str(cpu_bin)]))
    out["builds"]["cpu_reference"] = compact_run(run(["gcc", "-O3", str(reference), "-o", str(ref_bin)]))
    if gpu_available:
        arch = cfg.get("nvcc", {}).get("arch", "sm_89")
        out["builds"]["cuda"] = compact_run(run(["nvcc", "-O2", f"-arch={arch}", str(kernel), "-o", str(gpu_bin)], timeout=300))
        if out["builds"]["cuda"]["returncode"] != 0:
            out["status"] = "Blocked: nvcc compile failed"
            print(json.dumps(out, sort_keys=True))
            return 3
    else:
        out["builds"]["cuda"] = {"skipped": True, "reason": "local dry run (no GPU/nvcc required)"}
        out["nvidia_smi"] = {"skipped": True, "reason": "local dry run"}
    execs = {"cpu_fallback": cpu_bin, "cpu_reference": ref_bin}
    if gpu_available:
        execs["gpu"] = gpu_bin
    else:
        execs["gpu"] = None

    # Exact selftests: full u128 output including >64-bit values.
    out["selftests"] = []
    for test in cfg["smoke"]["selftests"]:
        row = run_triplet(execs, test["args"])
        row["expected"] = test["expected"]
        row["passed"] = row["exact_stdout_equal"] and all(
            r["returncode"] == 0 and r["stdout"].strip() == test["expected"]
            for r in row["results"].values() if r is not None
        )
        out["selftests"].append(row)

    # Small exact recovery parity fixtures.
    out["recovery_fixtures"] = []
    for f in cfg["smoke"]["recovery_fixtures"]:
        p, r = f["p"], f["r"]
        P, T = tuple(f["P"]), tuple(f["T"])
        row = run_triplet(execs, [p, r, P[0], P[1], T[0], T[1], f["max_steps"], f["seed"]])
        fld = row["fields"]
        s = fld.get("s")
        exact_s = bool(fld.get("found") == 1 and s == f["expect_s"] and
                       ec_mul(p, 0, s or 0, P) == T and fld.get("verify") == 1 and
                       fld.get("orderok") == 1 and (fld.get("steps") or 0) > 0)
        plane_ok = None
        if "t" in f and s is not None:
            t_hat = ((s - f["av"]) % r) * pow(f["bv"] % r, -1, r) % r
            plane_ok = t_hat == f["t"] and ec_mul(p, 0, t_hat, P) == tuple(f["Q"])
        row["passed"] = bool(row["exact_stdout_equal"] and exact_s and (plane_ok is not False))
        row["s_equals_expected"] = exact_s
        row["plane_target_reconstruction_ok"] = plane_ok
        out["recovery_fixtures"].append(row)

    # Full 128-bit-limb order/one-step checks at 64/72/80/96/128 bits.
    out["order_fixtures"] = []
    for f in cfg["smoke"]["order_fixtures"]:
        p, r = f["p"], f["r"]
        P, T = tuple(f["P"]), tuple(f["T"])
        row = run_triplet(execs, [p, r, P[0], P[1], T[0], T[1], 1, 1])
        py_order = ec_mul(p, 0, r, P) is None and ec_mul(p, 0, r, T) is None
        row["rP_equals_O"] = ec_mul(p, 0, r, P) is None
        row["rT_equals_O"] = ec_mul(p, 0, r, T) is None
        row["passed"] = bool(row["exact_stdout_equal"] and py_order and
                             row["fields"].get("orderok") == 1 and row["fields"].get("steps") == 1)
        out["order_fixtures"].append(row)

    # Negative controls.
    out["negative_controls"] = []
    for neg in cfg["smoke"]["negative_controls"]:
        row = run_triplet(execs, neg["args"])
        row["passed"] = bool(row["exact_stdout_equal"] and
                             all(r["returncode"] == neg["expect_rc"] for r in row["results"].values() if r is not None) and
                             row["fields"].get("orderok") == 0)
        out["negative_controls"].append(row)

    # One-thread throughput: kernel launch is <<<1,1>>> in the CUDA branch.
    tf = cfg["smoke"]["throughput"]
    fixture = next(x for x in cfg["smoke"]["order_fixtures"] if x["bits"] == int(tf["fixture"].split("_")[1].rstrip("b")))
    p, r, P, T = fixture["p"], fixture["r"], tuple(fixture["P"]), tuple(fixture["T"])
    thr_args = [p, r, P[0], P[1], T[0], T[1], tf["max_steps"], tf["seed"]]
    out["throughput"] = {"fixture": tf["fixture"], "max_steps": tf["max_steps"], "args": list(map(str, thr_args)), "results": {}}
    for name, exe in execs.items():
        if exe is None:
            continue
        rr = run([str(exe), *map(str, thr_args)], timeout=300)
        fld = parse_fields(rr["stdout"])
        steps = fld.get("steps", 0)
        out["throughput"]["results"][name] = {
            "returncode": rr["returncode"], "stdout": rr["stdout"].strip(),
            "wall_seconds": rr["wall_seconds"], "steps": steps,
            "steps_per_second": (steps / rr["wall_seconds"]) if rr["wall_seconds"] and steps else None,
            "orderok": fld.get("orderok"), "found": fld.get("found"),
        }
    out["throughput"]["note"] = "single-thread <<<1,1>>> kernel; CUDA main omits the optional timeout_ms argument"

    checks = [r["passed"] for r in out["selftests"]] + [r["passed"] for r in out["recovery_fixtures"]] + \
             [r["passed"] for r in out["order_fixtures"]] + [r["passed"] for r in out["negative_controls"]]
    out["all_checks_pass"] = bool(checks) and all(checks)
    out["status"] = ("Verified exact single-GPU CUDA 12 / sm_89 smoke" if gpu_available and out["all_checks_pass"]
                     else ("Verified local CPU-fallback/reference smoke (GPU not launched)" if args.local_dry_run and out["all_checks_pass"]
                           else "Blocked: smoke checks failed"))
    out["gpu_launched"] = bool(gpu_available)
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0 if out["all_checks_pass"] else 4


if __name__ == "__main__":
    raise SystemExit(main())
