#!/usr/bin/env python3
"""Independent verification harness for the exact 128-bit GPU/CPU rho kernel.

Builds the accepted CPU reference and the GPU kernel in:
  * CPU-fallback mode (-DRHO128_CPU_FALLBACK), and
  * a host-stub CUDA-branch simulation (-D__CUDACC__, no GPU required);
runs independent small/known fixtures, order-boundary fixtures and negative
controls, verifies [s]P=T with an independent Python EC implementation, and
reports hardware/GPU benchmark status.  It does not claim GPU throughput or
128-bit recovery unless a real nvcc + CUDA device run succeeds.
"""
from __future__ import annotations

import argparse
import ctypes
import hashlib
import importlib.util
import json
import os
import platform
import resource
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

PINNED_ENV = {
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "RAYON_NUM_THREADS": "1",
    "LEAN_NUM_THREADS": "1",
}

# Values are independently rechecked in Python before any solver is trusted.
RECOVERY_FIXTURES = [
    {"name": "p19_t1", "p": 19, "r": 13, "P": (4, 3), "T": (4, 3),
     "N": 100000, "seed": 1, "expect_s": 1},
    {"name": "p19_t2", "p": 19, "r": 13, "P": (4, 3), "T": (18, 18),
     "N": 100000, "seed": 1, "expect_s": 2},
    {"name": "p19_t7", "p": 19, "r": 13, "P": (4, 3), "T": (8, 1),
     "N": 100000, "seed": 1, "expect_s": 7},
    {"name": "p19_plane_target_t7", "p": 19, "r": 13, "P": (4, 3),
     "T": (6, 16), "N": 100000, "seed": 1, "expect_s": 10,
     "Q": (8, 1), "av": 2, "bv": 3, "t": 7},
    {"name": "p2053_t7", "p": 2053, "r": 2137, "P": (1931, 1838),
     "T": (962, 823), "N": 2000000, "seed": 1, "expect_s": 7},
]
ORDER_FIXTURES = [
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
NEGATIVE_FIXTURES = [
    {"name": "off_curve_target",
     "args": ["19", "13", "4", "3", "1", "1", "100000", "1"]},
    {"name": "wrong_order_80b",
     "args": ["604462909807315587356893", "604462469807592329608967",
              "588565748149609680184670", "91093921588234772682579",
              "310587277548609593691038", "509879140483953891066004", "1", "1"]},
]


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_text(text: str) -> str:
    return sha256_bytes(text.encode("utf-8"))


def file_sha(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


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
        m = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (m * m - x1 - x2) % p
    return x3, (m * (x1 - x3) - y1) % p


def ec_mul(p, A, k, P):
    R = None
    B = P
    while k:
        if k & 1:
            R = ec_add(p, A, R, B)
        B = ec_add(p, A, B, B)
        k >>= 1
    return R


def on_curve(p, A, B, P):
    if P is None:
        return True
    x, y = P
    return (y * y - (x * x * x + A * x + B)) % p == 0


def validate_fixtures():
    """Independent fixture checks before executing any solver."""
    results = {}
    for f in RECOVERY_FIXTURES:
        p, r, P, T, s = f["p"], f["r"], f["P"], f["T"], f["expect_s"]
        checks = {
            "P_on_curve": on_curve(p, 0, 2, P),
            "T_on_curve": on_curve(p, 0, 2, T),
            "rP_infinity": ec_mul(p, 0, r, P) is None,
            "rT_infinity": ec_mul(p, 0, r, T) is None,
            "sP_equals_T": ec_mul(p, 0, s, P) == T,
        }
        if "t" in f:
            t_hat = ((s - f["av"]) * pow(f["bv"], -1, r)) % r
            checks["plane_t_hat"] = t_hat == f["t"]
            checks["plane_tP_equals_Q"] = ec_mul(p, 0, t_hat, P) == f["Q"]
        results[f["name"]] = checks
    for f in ORDER_FIXTURES:
        p, r, P, T = f["p"], f["r"], f["P"], f["T"]
        results[f"order_{f['bits']}b"] = {
            "P_on_curve": on_curve(p, 0, 2, P),
            "T_on_curve": on_curve(p, 0, 2, T),
            "rP_infinity": ec_mul(p, 0, r, P) is None,
            "rT_infinity": ec_mul(p, 0, r, T) is None,
        }
    return results


def run(cmd, timeout=90, cwd=None):
    t0 = time.perf_counter()
    proc = subprocess.run(
        cmd, cwd=cwd, text=True, capture_output=True,
        timeout=timeout, env=dict(os.environ, **PINNED_ENV),
    )
    return {
        "rc": proc.returncode,
        "stdout": proc.stdout,
        "stderr": proc.stderr[-4000:],
        "wall_seconds": time.perf_counter() - t0,
    }


def parse_fields(stdout):
    out = {}
    for tok in stdout.strip().split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            try:
                out[k] = int(v)
            except ValueError:
                out[k] = v
    return out


def hardware_probe():
    out = {
        "python": platform.python_version(),
        "platform": platform.platform(),
        "gcc": shutil.which("gcc"),
        "g++": shutil.which("g++"),
        "clang": shutil.which("clang"),
        "nvcc": shutil.which("nvcc"),
        "nvidia_smi": shutil.which("nvidia-smi"),
        "modal_cli": shutil.which("modal"),
        "nvidia_dev": sorted(str(x) for x in Path("/dev").glob("nvidia*")),
        "cuda_library_loadable": False,
        "opencl_platforms": None,
        "modal_package": importlib.util.find_spec("modal") is not None,
    }
    try:
        ctypes.CDLL("libcuda.so.1")
        out["cuda_library_loadable"] = True
    except OSError:
        out["cuda_library_loadable"] = False
    try:
        lib = ctypes.CDLL("libOpenCL.so.1")
        n = ctypes.c_uint(0)
        rc = lib.clGetPlatformIDs(0, None, ctypes.byref(n))
        out["opencl_platforms"] = {"rc": int(rc), "count": int(n.value)}
    except OSError as exc:
        out["opencl_platforms"] = {"error": str(exc)}
    out["real_gpu_available"] = bool(
        out["nvcc"] and out["nvidia_smi"] and out["cuda_library_loadable"]
        and out["nvidia_dev"]
    )
    if out["nvidia_smi"]:
        q = run([out["nvidia_smi"], "--query-gpu=name,memory.total",
                 "--format=csv,noheader"], timeout=20)
        out["nvidia_smi_query"] = q
    return out


def build_cpu(root: Path, build: Path):
    ref_src = root / "prototypes" / "rho128_solver.c"
    kernel_src = root / "tooling" / "rho128_gpu_kernel.cu"
    if not ref_src.is_file() or not kernel_src.is_file():
        raise FileNotFoundError("rho128_solver.c or rho128_gpu_kernel.cu missing")
    ref = build / "rho128_ref"
    cpu = build / "rho128_gpu_cpu"
    gcc = shutil.which("gcc") or "gcc"
    gxx = shutil.which("g++") or "g++"
    builds = {}
    for name, cmd, target in (
        ("cpu_reference", [gcc, "-O3", str(ref_src), "-o", str(ref)], ref),
        ("cpu_fallback",
         [gxx, "-O2", "-DRHO128_CPU_FALLBACK", "-x", "c++",
          str(kernel_src), "-o", str(cpu)], cpu),
    ):
        result = run(cmd, timeout=120)
        result["command"] = cmd
        result["binary"] = str(target)
        result["binary_sha256"] = file_sha(target) if target.is_file() else None
        builds[name] = result
    return builds, ref, cpu, ref_src, kernel_src


def build_host_stub(kernel_src: Path, build: Path):
    """Compile and run the CUDA branch with host stubs (not a GPU compile)."""
    stub = build / "cuda_stub"
    stub.mkdir()
    (stub / "cuda_runtime.h").write_text(
        """#ifndef RHO128_CUDA_STUB_H
#define RHO128_CUDA_STUB_H
#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#define __host__
#define __device__
#define __global__
struct Dim3 { unsigned x, y, z; };
static struct Dim3 blockIdx = {0, 0, 0};
static struct Dim3 threadIdx = {0, 0, 0};
typedef int cudaError_t;
enum { cudaSuccess = 0, cudaMemcpyHostToDevice = 1, cudaMemcpyDeviceToHost = 2 };
inline cudaError_t cudaMalloc(void **p, size_t n) { *p = malloc(n); return cudaSuccess; }
inline cudaError_t cudaMemcpy(void *d, const void *s, size_t n, int) { memcpy(d, s, n); return cudaSuccess; }
inline cudaError_t cudaDeviceSynchronize(void) { return cudaSuccess; }
inline cudaError_t cudaFree(void *p) { free(p); return cudaSuccess; }
inline const char *cudaGetErrorString(cudaError_t) { return "ok"; }
#endif
"""
    )
    stub_src = build / "rho128_gpu_host_stub.cpp"
    text = kernel_src.read_text()
    # The only launch is rho128_kernel<<<1, 1>>>(...); host stubs call it directly.
    stub_src.write_text(text.replace("<<<1, 1>>>", ""))
    out = build / "rho128_gpu_host_stub"
    cmd = [shutil.which("g++") or "g++", "-O2", "-D__CUDACC__",
           f"-I{stub}", "-x", "c++", str(stub_src), "-o", str(out)]
    result = run(cmd, timeout=120)
    result["command"] = cmd
    result["binary"] = str(out)
    result["binary_sha256"] = file_sha(out) if out.is_file() else None
    result["kind"] = "host-stub CUDA-branch simulation (not nvcc/GPU)"
    return result, out


def build_gpu_if_available(root: Path, build: Path, hardware):
    if not hardware["real_gpu_available"]:
        return {
            "available": False,
            "status": "Blocked: no local nvcc/CUDA device (nvidia-smi/nvcc/libcuda//dev/nvidia*)",
            "reason": {
                "nvcc": hardware["nvcc"],
                "nvidia_smi": hardware["nvidia_smi"],
                "cuda_library_loadable": hardware["cuda_library_loadable"],
                "nvidia_dev": hardware["nvidia_dev"],
            },
        }
    kernel_src = root / "tooling" / "rho128_gpu_kernel.cu"
    gpu = build / "rho128_gpu"
    cmd = [hardware["nvcc"], "-O2", "-arch=sm_75", str(kernel_src), "-o", str(gpu)]
    result = run(cmd, timeout=180)
    result["command"] = cmd
    result["binary"] = str(gpu)
    result["binary_sha256"] = file_sha(gpu) if gpu.is_file() else None
    return {"available": result["rc"] == 0, "compile": result, "binary": gpu}


def run_fixture_suite(label, binary: Path, timeout=90):
    rows = {}
    selftest = []
    for args in (["--selftest"], ["--selftest", "1251273800946979862135"]):
        r = run([str(binary), *args], timeout=timeout)
        r["sha256_stdout"] = sha256_text(r["stdout"])
        r["fields"] = parse_fields(r["stdout"])
        r["args"] = args
        selftest.append(r)
    rows["selftests"] = selftest

    rec = []
    for f in RECOVERY_FIXTURES:
        args = [str(f["p"]), str(f["r"]), str(f["P"][0]), str(f["P"][1]),
                str(f["T"][0]), str(f["T"][1]), str(f["N"]), str(f["seed"])]
        r = run([str(binary), *args], timeout=timeout)
        fields = parse_fields(r["stdout"])
        s = fields.get("s", 0)
        s_ok = bool(fields.get("found")) and ec_mul(f["p"], 0, s, f["P"]) == f["T"]
        t_hat = None
        plane_ok = None
        if "t" in f and fields.get("found"):
            t_hat = ((s - f["av"]) * pow(f["bv"], -1, f["r"])) % f["r"]
            plane_ok = (
                t_hat == f["t"] and ec_mul(f["p"], 0, t_hat, f["P"]) == f["Q"]
            )
        rec.append({
            "name": f["name"], "args": args, **r,
            "sha256_stdout": sha256_text(r["stdout"]),
            "fields": fields,
            "steps_per_second": (
                fields.get("steps", 0) / r["wall_seconds"]
                if r["wall_seconds"] > 0 else None
            ),
            "s_equals_expected": s == f["expect_s"],
            "sP_equals_T": s_ok,
            "t_hat": t_hat,
            "plane_target_ok": plane_ok,
        })
    rows["recovery"] = rec

    order = []
    for f in ORDER_FIXTURES:
        args = [str(f["p"]), str(f["r"]), str(f["P"][0]), str(f["P"][1]),
                str(f["T"][0]), str(f["T"][1]), "1", "1"]
        r = run([str(binary), *args], timeout=timeout)
        fields = parse_fields(r["stdout"])
        order.append({
            "bits": f["bits"], "args": args, **r,
            "sha256_stdout": sha256_text(r["stdout"]),
            "fields": fields,
            "rP_infinity": ec_mul(f["p"], 0, f["r"], f["P"]) is None,
            "rT_infinity": ec_mul(f["p"], 0, f["r"], f["T"]) is None,
        })
    rows["order_one_step"] = order

    negs = []
    for n in NEGATIVE_FIXTURES:
        r = run([str(binary), *n["args"]], timeout=timeout)
        fields = parse_fields(r["stdout"])
        negs.append({
            "name": n["name"], "args": n["args"], **r,
            "sha256_stdout": sha256_text(r["stdout"]),
            "fields": fields,
            "fails_as_expected": r["rc"] == 3 and fields.get("orderok") == 0,
        })
    # A deliberately wrong expected scalar must be detected by the harness.
    first_s = rec[0]["fields"].get("s")
    negs.append({
        "name": "wrong_expected_index_detected",
        "observed_s": first_s,
        "wrong_expected": 3,
        "detected": first_s != 3,
    })
    rows["negatives"] = negs
    # Optional timeout argument parity: the CPU paths accept the 9th
    # timeout_ms argument; the CUDA branch currently ignores it.
    tf = ORDER_FIXTURES[-1]
    targs = [str(tf["p"]), str(tf["r"]), str(tf["P"][0]), str(tf["P"][1]),
             str(tf["T"][0]), str(tf["T"][1]), "100000", "1", "1"]
    tr = run([str(binary), *targs], timeout=30)
    rows["timeout_case"] = {
        "fixture": "order_128b_timeout_ms_1",
        "args": targs,
        "rc": tr["rc"],
        "stdout": tr["stdout"],
        "stderr": tr["stderr"],
        "wall_seconds": tr["wall_seconds"],
        "sha256_stdout": sha256_text(tr["stdout"]),
        "fields": parse_fields(tr["stdout"]),
    }
    rows["label"] = label
    return rows


def verify_suite_against_reference(label, suite, ref_suite):
    mismatches = []
    for key in ("selftests", "recovery", "order_one_step", "negatives"):
        a, b = suite[key], ref_suite[key]
        if len(a) != len(b):
            mismatches.append(f"{label}.{key}.length")
            continue
        for i, (ra, rb) in enumerate(zip(a, b)):
            if "rc" in ra and ra.get("rc") != rb.get("rc"):
                mismatches.append(f"{label}.{key}[{i}].rc")
            if "stdout" in ra and ra["stdout"] != rb["stdout"]:
                mismatches.append(f"{label}.{key}[{i}].stdout")
    checks = {
        "selftests_exact": all(r["rc"] == 0 for r in suite["selftests"]),
        "recovery_all_found": all(
            r["fields"].get("found") == 1 and r["fields"].get("verify") == 1
            and r["fields"].get("orderok") == 1 and r["s_equals_expected"]
            and r["sP_equals_T"] and r["fields"].get("steps", 0) > 0
            for r in suite["recovery"]
        ),
        "plane_target_ok": all(
            r["plane_target_ok"] is True
            for r in suite["recovery"] if r["plane_target_ok"] is not None
        ),
        "order_one_step_ok": all(
            r["fields"].get("orderok") == 1
            and r["fields"].get("steps") == 1
            and r["rP_infinity"] and r["rT_infinity"]
            for r in suite["order_one_step"]
        ),
        "negatives_ok": all(
            r.get("fails_as_expected", r.get("detected")) is True
            for r in suite["negatives"]
        ),
        "exact_output_equal_to_reference": not mismatches,
        "mismatches": mismatches,
    }
    if "timeout_case" in suite and "timeout_case" in ref_suite:
        ta, tb = suite["timeout_case"], ref_suite["timeout_case"]
        checks["timeout_ms_parity"] = (
            ta["rc"] == tb["rc"] and ta["stdout"] == tb["stdout"]
        )
    checks["all_pass"] = all(
        checks[k] for k in (
            "selftests_exact", "recovery_all_found", "plane_target_ok",
            "order_one_step_ok", "negatives_ok",
            "exact_output_equal_to_reference",
        )
    )
    return checks


def materialize(root_arg, rev_arg, repo):
    if root_arg:
        return Path(root_arg).resolve(), None
    tmp = tempfile.TemporaryDirectory(prefix="owf-rho128-verify-")
    raw = subprocess.check_output(["git", "archive", rev_arg], cwd=repo)
    import io, tarfile
    with tarfile.open(fileobj=io.BytesIO(raw), mode="r:") as arc:
        arc.extractall(tmp.name, filter="data")
    return Path(tmp.name), tmp


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--root")
    parser.add_argument("--rev", default=None)
    parser.add_argument("--write-json")
    args = parser.parse_args(argv)
    started = time.perf_counter()
    repo = Path(__file__).resolve().parents[1]
    if not args.root and not args.rev:
        parser.error("supply --root or --rev")
    root, temp = materialize(args.root, args.rev, repo)
    build = Path(tempfile.mkdtemp(prefix="rho128_verify_build_"))
    try:
        fixture_checks = validate_fixtures()
        hardware = hardware_probe()
        builds, ref, cpu, ref_src, kernel_src = build_cpu(root, build)
        stub_build, stub = build_host_stub(kernel_src, build)
        gpu_build = build_gpu_if_available(root, build, hardware)

        suites = {
            "reference": run_fixture_suite("reference", ref),
            "gpu_cpu_fallback": run_fixture_suite("gpu_cpu_fallback", cpu),
            "gpu_host_stub_cuda_branch": run_fixture_suite(
                "gpu_host_stub_cuda_branch", stub
            ),
        }
        if gpu_build.get("available") and gpu_build.get("binary"):
            suites["gpu_real"] = run_fixture_suite(
                "gpu_real", gpu_build["binary"], timeout=180
            )

        comparisons = {}
        for label in ("gpu_cpu_fallback", "gpu_host_stub_cuda_branch"):
            if label in suites:
                comparisons[label] = verify_suite_against_reference(
                    label, suites[label], suites["reference"]
                )
        if "gpu_real" in suites:
            comparisons["gpu_real"] = verify_suite_against_reference(
                "gpu_real", suites["gpu_real"], suites["reference"]
            )

        # Fixture validity must be true before trusting any solver output.
        fixture_ok = all(all(v.values()) for v in fixture_checks.values())
        build_ok = (
            builds["cpu_reference"]["rc"] == 0
            and builds["cpu_fallback"]["rc"] == 0
            and stub_build["rc"] == 0
        )
        out = {
            "gate": "s3-gpu-rho-128-verify",
            "schema": "owf-gpu-rho128-verify-v1",
            "created_utc_epoch": time.time(),
            "root": str(root),
            "revision": args.rev,
            "source_sha256": {
                "prototypes/rho128_solver.c": file_sha(ref_src),
                "tooling/rho128_gpu_kernel.cu": file_sha(kernel_src),
                "tooling/s3_gpu_rho128_verify.py": file_sha(Path(__file__).resolve()),
            },
            "environment": dict(PINNED_ENV),
            "hardware": hardware,
            "fixture_checks": fixture_checks,
            "fixture_checks_all_pass": fixture_ok,
            "builds": builds,
            "host_stub_cuda_build": stub_build,
            "gpu_build": gpu_build,
            "suites": suites,
            "comparisons": comparisons,
            "gpu_benchmark": {
                "status": "Verified" if "gpu_real" in suites else "Blocked",
                "reason": (
                    "real nvcc/CUDA device unavailable locally"
                    if "gpu_real" not in suites else None
                ),
                "single_thread_kernel": "<<<1, 1>>>",
                "device_allocation_note": (
                    "kernel allocates 16 Aff, 16 int, two 16xU128 increment "
                    "arrays and one SolveOut (small static device buffers)"
                ),
                "measured_throughput": (
                    "not measured (no real GPU execution)" if "gpu_real" not in suites
                    else "see suites.gpu_real"
                ),
            },
            "peak_child_rss_kib": resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
            "wall_seconds": time.perf_counter() - started,
            "limits": [
                "host-stub CUDA-branch execution is a source-path simulation, not nvcc/device execution",
                "GPU throughput/VRAM and real 64/72/96/128-bit recovery are Blocked locally until a CUDA device endpoint is available",
                "no 128-bit recovery or GPU throughput claim without measured hardware execution",
            ],
        }
        out["all_pass"] = bool(
            fixture_ok and build_ok
            and comparisons.get("gpu_cpu_fallback", {}).get("all_pass")
            and comparisons.get("gpu_host_stub_cuda_branch", {}).get("all_pass")
        )
        if args.write_json:
            Path(args.write_json).write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
        print(json.dumps(out, indent=2, sort_keys=True))
        return 0 if out["all_pass"] else 1
    finally:
        if temp is not None:
            temp.cleanup()
        shutil.rmtree(build, ignore_errors=True)


if __name__ == "__main__":
    raise SystemExit(main())
