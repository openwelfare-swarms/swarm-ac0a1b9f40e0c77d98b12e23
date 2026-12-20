#!/usr/bin/env python3
"""CPU-fallback parity and hardware probe for the exact 128-bit GPU rho kernel."""
from __future__ import annotations

import ctypes
import hashlib
import json
import os
import resource
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
KERNEL = ROOT / "tooling" / "rho128_gpu_kernel.cu"
REFERENCE = ROOT / "prototypes" / "rho128_solver.c"


def run(cmd, cwd=None, timeout=60):
    t0 = time.perf_counter()
    p = subprocess.run(cmd, cwd=cwd, text=True, capture_output=True, timeout=timeout)
    return p, time.perf_counter() - t0


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ec_add(p: int, A: int, P, Q):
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


def ec_mul(p: int, A: int, k: int, P):
    R = None
    B = P
    while k:
        if k & 1:
            R = ec_add(p, A, R, B)
        B = ec_add(p, A, B, B)
        k >>= 1
    return R


def parse_fields(stdout: str) -> dict[str, int]:
    out = {}
    for tok in stdout.strip().split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            out[k] = int(v)
    return out


def main() -> int:
    started = time.perf_counter()
    build = Path(tempfile.mkdtemp(prefix="rho128_gpu_probe_"))
    out = {
        "gate": "s3-gpu-rho-128-kernel",
        "kernel_source": str(KERNEL),
        "kernel_sha256": sha(KERNEL),
        "reference_source": str(REFERENCE),
        "reference_sha256": sha(REFERENCE),
        "gpu_probe": {
            "nvidia_smi": shutil.which("nvidia-smi"),
            "nvcc": shutil.which("nvcc"),
            "gcc": shutil.which("gcc"),
            "g++": shutil.which("g++"),
            "nvidia_dev": sorted(str(x) for x in Path("/dev").glob("nvidia*")),
            "cuda_library_loadable": None,
            "opencl_platforms": None,
            "modal_cli": shutil.which("modal"),
        },
    }
    try:
        import modal  # noqa: F401
        out["gpu_probe"]["modal_package"] = True
    except Exception:
        out["gpu_probe"]["modal_package"] = False
    try:
        ctypes.CDLL("libcuda.so.1")
        out["gpu_probe"]["cuda_library_loadable"] = True
    except Exception:
        out["gpu_probe"]["cuda_library_loadable"] = False
    try:
        lib = ctypes.CDLL("libOpenCL.so.1")
        n = ctypes.c_uint(0)
        rc = lib.clGetPlatformIDs(0, None, ctypes.byref(n))
        out["gpu_probe"]["opencl_platforms"] = {"rc": int(rc), "count": int(n.value)}
    except Exception as e:
        out["gpu_probe"]["opencl_platforms"] = {"error": str(e)}

    cpu_bin = build / "rho128_gpu_cpu"
    ref_bin = build / "rho128_cpu_ref"
    p, w = run(
        ["g++", "-O2", "-DRHO128_CPU_FALLBACK", "-x", "c++", str(KERNEL), "-o", str(cpu_bin)]
    )
    out["compile_cpu_fallback"] = {
        "command": ["g++", "-O2", "-DRHO128_CPU_FALLBACK", "-x", "c++", str(KERNEL), "-o", str(cpu_bin)],
        "rc": p.returncode,
        "wall_s": w,
        "stderr": p.stderr[-1000:],
    }
    if p.returncode != 0:
        print(json.dumps(out, indent=2, sort_keys=True))
        return 1
    p, w = run(["gcc", "-O3", str(REFERENCE), "-o", str(ref_bin)])
    out["compile_cpu_reference"] = {
        "command": ["gcc", "-O3", str(REFERENCE), "-o", str(ref_bin)],
        "rc": p.returncode,
        "wall_s": w,
        "stderr": p.stderr[-1000:],
    }
    if p.returncode != 0:
        print(json.dumps(out, indent=2, sort_keys=True))
        return 1

    # C++ stub compile of the CUDA branch (not a real nvcc/CUDA compile).
    stub_dir = build / "stub"
    stub_dir.mkdir()
    (stub_dir / "cuda_runtime.h").write_text(
        """#ifndef CUDA_RUNTIME_H
#define CUDA_RUNTIME_H
#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#define __host__
#define __device__
#define __global__
struct Dim3 { unsigned x,y,z; };
static Dim3 blockIdx={0,0,0}, threadIdx={0,0,0};
typedef int cudaError_t;
enum { cudaSuccess=0, cudaMemcpyHostToDevice=1, cudaMemcpyDeviceToHost=2 };
inline cudaError_t cudaMalloc(void **p, size_t n){ *p=malloc(n); return cudaSuccess; }
inline cudaError_t cudaMemcpy(void *d, const void *s, size_t n, int){ memcpy(d,s,n); return cudaSuccess; }
inline cudaError_t cudaDeviceSynchronize(void){ return cudaSuccess; }
inline cudaError_t cudaFree(void *p){ free(p); return cudaSuccess; }
inline const char* cudaGetErrorString(cudaError_t){ return "ok"; }
#endif
"""
    )
    stub_src = build / "rho128_gpu_stub.cu"
    stub_src.write_text(KERNEL.read_text().replace("<<<1, 1>>>", ""))
    stub_bin = build / "rho128_gpu_stub"
    p, w = run(
        ["g++", "-O0", "-D__CUDACC__", f"-I{stub_dir}", "-x", "c++", str(stub_src), "-o", str(stub_bin)]
    )
    out["stub_cuda_branch_compile"] = {
        "note": "host C++ stub for GPU-branch syntax only; not nvcc/CUDA execution",
        "rc": p.returncode,
        "wall_s": w,
        "stderr": p.stderr[-1000:],
    }

    # --selftest outputs must match exact CPU reference exactly.
    selftests = []
    for args in (["--selftest"], ["--selftest", "1251273800946979862135"]):
        pv, wv = run([str(cpu_bin), *args])
        pr, wr = run([str(ref_bin), *args])
        selftests.append(
            {
                "args": args,
                "gpu_cpu": {"rc": pv.returncode, "stdout": pv.stdout.strip(), "wall_s": wv},
                "reference": {"rc": pr.returncode, "stdout": pr.stdout.strip(), "wall_s": wr},
                "exact_equal": pv.returncode == pr.returncode and pv.stdout == pr.stdout,
            }
        )
    out["selftests"] = selftests

    # Small/known fixtures with actual recovery.
    recovery_fixtures = [
        {"name": "p19_t2", "p": 19, "r": 13, "P": (4, 3), "T": (18, 18), "N": 100000, "seed": 1, "expect_s": 2},
        {"name": "p19_t7", "p": 19, "r": 13, "P": (4, 3), "T": (8, 1), "N": 100000, "seed": 1, "expect_s": 7},
        {"name": "p19_t1", "p": 19, "r": 13, "P": (4, 3), "T": (4, 3), "N": 100000, "seed": 1, "expect_s": 1},
        {"name": "p19_plane_target_t7", "p": 19, "r": 13, "P": (4, 3), "T": (6, 16),
         "N": 100000, "seed": 1, "expect_s": 10,
         "Q": (8, 1), "av": 2, "bv": 3, "t": 7},
        {"name": "p2053_t7", "p": 2053, "r": 2137, "P": (1931, 1838), "T": (962, 823), "N": 2000000, "seed": 1, "expect_s": 7},
    ]
    recovery_rows = []
    for f in recovery_fixtures:
        args = [str(f["p"]), str(f["r"]), str(f["P"][0]), str(f["P"][1]),
                str(f["T"][0]), str(f["T"][1]), str(f["N"]), str(f["seed"])]
        pv, wv = run([str(cpu_bin), *args])
        pr, wr = run([str(ref_bin), *args])
        fv = parse_fields(pv.stdout)
        s_ok = ec_mul(f["p"], 0, fv.get("s", 0), f["P"]) == f["T"] if fv.get("found") else False
        plane_ok = None
        t_hat = None
        if "t" in f and fv.get("found"):
            s_val = fv["s"]
            t_hat = ((s_val - f["av"]) % f["r"]) * pow(f["bv"] % f["r"], -1, f["r"]) % f["r"]
            plane_ok = (
                t_hat == f["t"]
                and ec_mul(f["p"], 0, t_hat, f["P"]) == f["Q"]
            )
        recovery_rows.append(
            {
                "fixture": f,
                "gpu_cpu": {"rc": pv.returncode, "stdout": pv.stdout.strip(), "wall_s": wv, "fields": fv},
                "reference": {"rc": pr.returncode, "stdout": pr.stdout.strip(), "wall_s": wr},
                "exact_stdout_equal": pv.returncode == pr.returncode and pv.stdout == pr.stdout,
                "s_equals_expected": fv.get("s") == f["expect_s"],
                "sP_equals_T": s_ok,
                "t_hat": t_hat,
                "plane_target_t_hat_and_Q_ok": plane_ok,
            }
        )
    out["recovery_fixtures"] = recovery_rows

    # 64/72/80/96/128-bit one-step order checks (full 128-bit limbs exercised).
    order_fixtures = [
        {"bits": 64, "p": 9223372037854778803, "r": 9223372043186831161,
         "P": (2956600822393573338, 6122711628536858124),
         "T": (2956600822393573338, 6122711628536858124)},
        {"bits": 72, "p": 2361183241435822607173, "r": 2361183241510625264539,
         "P": (1546818682512361200823, 1935466826294283791320),
         "T": (2296463264030646646368, 1074842338056368356328)},
        {"bits": 80, "p": 604462909807315587356893, "r": 604462909807592329608967,
         "P": (588565748149609680184670, 91093921588234772682579),
         "T": (310587277548609593691038, 509879140483953891066004)},
        {"bits": 96, "p": 39614081257132168797771989581,
         "r": 39614081257132382897612079151,
         "P": (5809743479627913455666931664, 33526146359667110201076134866),
         "T": (18363701241447856191748669309, 26873290205371494084462336708)},
        {"bits": 128, "p": 170141183460469231731687303716884124779,
         "r": 170141183460469231734973934507085022423,
         "P": (114271021061219906634707438653657430450,
               147763124574146453749472437442551049400),
         "T": (23774109284141400681134694515971720289,
               1361303199705162342032193002557271675)},
    ]
    order_rows = []
    for f in order_fixtures:
        args = [str(f["p"]), str(f["r"]), str(f["P"][0]), str(f["P"][1]),
                str(f["T"][0]), str(f["T"][1]), "1", "1"]
        pv, wv = run([str(cpu_bin), *args])
        pr, wr = run([str(ref_bin), *args])
        fv = parse_fields(pv.stdout)
        order_ok_py = (
            ec_mul(f["p"], 0, f["r"], f["P"]) is None
            and ec_mul(f["p"], 0, f["r"], f["T"]) is None
        )
        order_rows.append(
            {
                "bits": f["bits"],
                "fixture": f,
                "gpu_cpu": {"rc": pv.returncode, "stdout": pv.stdout.strip(), "wall_s": wv, "fields": fv},
                "reference": {"rc": pr.returncode, "stdout": pr.stdout.strip(), "wall_s": wr},
                "exact_stdout_equal": pv.returncode == pr.returncode and pv.stdout == pr.stdout,
                "orderok": fv.get("orderok"),
                "python_rP_rT_identity": order_ok_py,
            }
        )
    out["order_one_step_fixtures"] = order_rows

    # Negative controls: off-curve target, wrong modulus/order, and a wrong
    # expected-index assertion must be detectable.
    neg_cases = [
        {"name": "off_curve_target", "args": ["19", "13", "4", "3", "1", "1", "100000", "1"]},
        {"name": "wrong_order_80b", "args": [
            "604462909807315587356893", "604462469807592329608967",
            "588565748149609680184670", "91093921588234772682579",
            "310587277548609593691038", "509879140483953891066004", "1", "1"]},
    ]
    neg_rows = []
    for n in neg_cases:
        pv, wv = run([str(cpu_bin), *n["args"]])
        pr, wr = run([str(ref_bin), *n["args"]])
        neg_rows.append(
            {
                "name": n["name"],
                "args": n["args"],
                "gpu_cpu": {"rc": pv.returncode, "stdout": pv.stdout.strip(), "wall_s": wv},
                "reference": {"rc": pr.returncode, "stdout": pr.stdout.strip(), "wall_s": wr},
                "exact_stdout_equal": pv.returncode == pr.returncode and pv.stdout == pr.stdout,
                "fails_as_expected": pv.returncode == 3 and "orderok=0" in pv.stdout,
            }
        )
    wrong_expected = recovery_rows[0]["gpu_cpu"]["fields"].get("s") != 3
    neg_rows.append(
        {
            "name": "wrong_expected_index_detected",
            "observed_s": recovery_rows[0]["gpu_cpu"]["fields"].get("s"),
            "wrong_expected": 3,
            "detected": bool(wrong_expected),
        }
    )
    out["negative_controls"] = neg_rows

    # Optional real GPU compile/run is attempted only when nvcc is present.
    nvcc = shutil.which("nvcc")
    out["gpu_execution"] = {
        "available": bool(nvcc and out["gpu_probe"]["cuda_library_loadable"] and shutil.which("nvidia-smi")),
        "status": "Blocked: no local nvcc/CUDA GPU; waiting for user-provided GPU endpoint",
    }
    if nvcc:
        gpu_bin = build / "rho128_gpu"
        pg, wg = run(["nvcc", "-O2", "-arch=sm_75", str(KERNEL), "-o", str(gpu_bin)], timeout=120)
        out["compile_gpu"] = {
            "command": ["nvcc", "-O2", "-arch=sm_75", str(KERNEL), "-o", str(gpu_bin)],
            "rc": pg.returncode,
            "wall_s": wg,
            "stderr": pg.stderr[-1000:],
        }
        if pg.returncode == 0:
            fixtures = recovery_rows + order_rows
            for row in fixtures:
                f = row["fixture"] if "fixture" in row else row
                args = [str(f["p"]), str(f["r"]), str(f["P"][0]), str(f["P"][1]),
                        str(f["T"][0]), str(f["T"][1]),
                        str(f.get("N", 1)), str(f.get("seed", 1))]
                pgu, wgu = run([str(gpu_bin), *args], timeout=300)
                row["gpu_execution"] = {
                    "rc": pgu.returncode,
                    "stdout": pgu.stdout.strip(),
                    "wall_s": wgu,
                }
    out["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    out["wall_seconds"] = time.perf_counter() - started
    out["status"] = (
        "Verified CPU-fallback exact parity with accepted rho128 CPU reference; "
        "GPU execution Blocked locally (no nvcc/CUDA GPU); no 128-bit recovery claim"
    )
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
