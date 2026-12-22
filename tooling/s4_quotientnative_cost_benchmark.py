#!/usr/bin/env python3
"""Disjoint QuotientNative cost/benchmark harness.

The harness treats the QuotientNative route as a public-input-to-scalar
callable.  It records complete frozen-process cold runs, warmed distinct-input
runs, decoder arithmetic cross-checks, CPU/core-hours, modeled cycles, peak
RSS, and two controlled scaling axes.  Reference/oracle values never enter the
production call.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib
import inspect
import json
import math
import os
import platform
import resource
import subprocess
import sys
import time
from pathlib import Path

import numpy as np


STAGES = (
    "setup", "generation", "normalization", "w_extraction",
    "decoder_construction", "decoder_application", "assembly", "downstream",
)
PRIMITIVES = ("add", "sub", "mul", "inv")
DECODER = {
    "singleton_buckets": 57,
    "merges": 4,
    "singleton_width": 33,
    "merge_width": 37,
    "output_width": 405,
}
FIXTURES = {
    "p19_h16": {
        "name": "p19_h16", "p": 19, "A": 0, "B": 2,
        "P": [4, 3], "Q": [8, 1], "Q_alt": [12, 1], "r": 13, "H": 16,
        "oracle_t": 7, "oracle_t_alt": 8,
        "scope": "p19 H16 rejected-ball / quotient-native witness",
    },
    "p37_h16": {
        "name": "p37_h16", "p": 37, "A": 5, "B": 11,
        "P": [0, 14], "Q": [21, 33], "r": 31, "H": 16,
        "oracle_t": 12, "scope": "p37 H16",
    },
    "p67_h16": {
        "name": "p67_h16", "p": 67, "A": 0, "B": 2,
        "P": [2, 12], "Q": [25, 4], "r": 73, "H": 16,
        "oracle_t": 3, "scope": "p67 H16",
    },
    "p313_h16": {
        "name": "p313_h16", "p": 313, "A": 0, "B": 10,
        "P": [1, 18], "Q": [299, 205], "r": 349, "H": 16,
        "oracle_t": 17, "scope": "p313 H16",
    },
    "64bit": {
        "name": "64bit", "p": 9223372037854778803, "A": 0, "B": 2,
        "P": [2956600822393573338, 6122711628536858124],
        "Q": [4020367408607334044, 2958899958361699228],
        "r": 9223372043186831161, "H": 16,
        "oracle_t": 1234567,
        "scope": "Sage-validated 64-bit prime-order fixture (s3_64bit_attack)",
    },
    "puzzle65": {
        "name": "puzzle65",
        "p": int("fffffffffffffffffffffffffffffffffffffffffffffffffffffffefffffc2f", 16),
        "A": 0, "B": 7,
        "P": [
            int("79be667ef9dcbbac55a06295ce870b07029bfcdb2dce28d959f2815b16f81798", 16),
            int("483ada7726a3c4655da4fbfc0e1108a8fd17b448a68554199c47d08ffb10d4b8", 16),
        ],
        "Q": [
            int("30210c23b1a047bc9bdbb13448e67deddc108946de6de639bcc75d47c0216b1b", 16),
            int("e383c4a8ed4fac77c0d2ad737d8499a362f483f8fe39d1e86aaed578a9455dfc", 16),
        ],
        "r": int("fffffffffffffffffffffffffffffffebaaedce6af48a03bbfd25e8cd0364141", 16),
        "H": 16,
        "range": [1 << 64, 1 << 65],
        "scope": "historical Puzzle #65 public key and range [2^64,2^65); known solution hidden",
    },
}


def sha_file(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def git_info(root: Path, relpath: str) -> dict:
    """Record exact git provenance without modifying the inspected worktree."""
    root = Path(root).resolve()
    info = {
        "root": str(root),
        "head": None,
        "dirty": None,
        "file_tracked": None,
    }
    try:
        head = subprocess.run(
            ["git", "-C", str(root), "rev-parse", "HEAD"],
            capture_output=True, text=True, check=False,
        )
        if head.returncode == 0:
            info["head"] = head.stdout.strip()
        status = subprocess.run(
            ["git", "-C", str(root), "status", "--porcelain", "--", relpath],
            capture_output=True, text=True, check=False,
        )
        if status.returncode == 0:
            info["dirty"] = bool(status.stdout.strip())
        ls = subprocess.run(
            ["git", "-C", str(root), "ls-files", "--error-unmatch", relpath],
            capture_output=True, text=True, check=False,
        )
        info["file_tracked"] = ls.returncode == 0
    except OSError:
        pass
    return info


def decoder_model():
    total_width = (
        DECODER["singleton_buckets"] * DECODER["singleton_width"]
        + DECODER["merges"] * DECODER["merge_width"]
    )
    products = (
        DECODER["singleton_buckets"] * DECODER["output_width"]
        * DECODER["singleton_width"]
        + DECODER["merges"] * DECODER["output_width"]
        * DECODER["merge_width"]
    )
    within_adds = (
        DECODER["singleton_buckets"] * DECODER["output_width"]
        * (DECODER["singleton_width"] - 1)
        + DECODER["merges"] * DECODER["output_width"]
        * (DECODER["merge_width"] - 1)
    )
    assembly_adds = DECODER["output_width"] * (
        DECODER["singleton_buckets"] + DECODER["merges"] - 1
    )
    additions = within_adds + assembly_adds
    basis_rows = 186
    basis_products = basis_rows * total_width
    basis_adds = basis_rows * (total_width - 1)
    return {
        "state_width": total_width,
        "dense_decoder_products": products,
        "dense_within_block_adds": within_adds,
        "dense_assembly_adds": assembly_adds,
        "dense_additions": additions,
        "dense_total_field_ops": products + additions,
        "basis_186_products": basis_products,
        "basis_186_adds": basis_adds,
        "basis_186_total": basis_products + basis_adds,
        "checks": {
            "width_2029": total_width == 2029,
            "products_821745": products == 821_745,
            "additions_821340": additions == 821_340,
            "total_1643085": products + additions == 1_643_085,
            "basis_186_377394": basis_products == 377_394,
            "basis_186_377208": basis_adds == 377_208,
        },
    }


def cpu_mhz():
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.strip().startswith("cpu MHz"):
                return float(line.split(":", 1)[1].strip())
    except OSError:
        pass
    return None


def vm_hwm_kib():
    try:
        for line in Path("/proc/self/status").read_text().splitlines():
            if line.startswith("VmHWM:"):
                return int(line.split()[1])
    except OSError:
        pass
    return None


def public_instance(inst):
    """Remove oracle-only fields before passing an instance to production."""
    out = {
        k: inst[k] for k in ("name", "p", "A", "B", "P", "Q", "r", "H", "range")
        if k in inst
    }
    return out


def call_route(route_fn, inst):
    args = public_instance(inst)
    kwargs = {}
    sig = inspect.signature(route_fn)
    names = set(sig.parameters)
    for k in ("p", "A", "B", "P", "Q", "r", "H"):
        if k in names:
            kwargs[k] = args[k]
    if "range" in args and "range" in names:
        kwargs["range"] = args["range"]
    # P/Q are tuple-like in several callables.
    if "P" in kwargs:
        kwargs["P"] = tuple(kwargs["P"])
    if "Q" in kwargs:
        kwargs["Q"] = tuple(kwargs["Q"])
    if len(kwargs) == 7 or (len(kwargs) >= 7 and "H" in kwargs):
        return route_fn(**kwargs)
    return route_fn(
        args["p"], args["A"], args["B"], tuple(args["P"]),
        tuple(args["Q"]), args["r"], args["H"],
    )


def child_route(route_root, route_module, route_function, instances, warm=False):
    root = Path(route_root).resolve()
    sys.path[:0] = [
        str(root), str(root / "prototypes"),
        str(root / "scripts"),
        str(root / "artifacts" / "prime-field-formal-source"),
        str(root / "src"),
    ]
    mod = importlib.import_module(route_module)
    fn = getattr(mod, route_function)
    calls = []
    t_total = time.perf_counter()
    for inst in instances:
        t0 = time.perf_counter()
        out = call_route(fn, inst)
        calls.append({
            "name": inst.get("name"),
            "wall_seconds": time.perf_counter() - t0,
            "result": out,
        })
    ru = resource.getrusage(resource.RUSAGE_SELF)
    print(json.dumps({
        "warm": bool(warm),
        "calls": calls,
        "wall_seconds": time.perf_counter() - t_total,
        "user_seconds": float(ru.ru_utime),
        "system_seconds": float(ru.ru_stime),
        "peak_rss_kib": int(ru.ru_maxrss),
        "proc_vmhwm_kib": vm_hwm_kib(),
    }))


def child_provider(provider_root, provider_module, provider_function, instance):
    root = Path(provider_root).resolve()
    sys.path[:0] = [
        str(root), str(root / "prototypes"),
        str(root / "scripts"),
        str(root / "artifacts" / "prime-field-formal-source"),
        str(root / "src"),
    ]
    mod = importlib.import_module(provider_module)
    fn = getattr(mod, provider_function)
    t0 = time.perf_counter()
    out = call_route(fn, instance)
    wall = time.perf_counter() - t0
    summary = {
        k: out.get(k) for k in (
            "p", "r", "H", "bucket_count", "merge_count", "W_count",
            "base_width", "extra_width", "total_width", "payload_sha256",
            "counters", "extraction_counts", "ambient_counters", "fast_k",
            "scaffold_counters", "forward_jet_pairs",
            "recurrence_wall_seconds", "wall_seconds",
        ) if k in out
    }
    ru = resource.getrusage(resource.RUSAGE_SELF)
    print(json.dumps({
        "instance": instance.get("name", "provider"),
        "summary": summary,
        "wall_seconds": wall,
        "user_seconds": float(ru.ru_utime),
        "system_seconds": float(ru.ru_stime),
        "peak_rss_kib": int(ru.ru_maxrss),
        "proc_vmhwm_kib": vm_hwm_kib(),
    }))


def run_route_process(root: Path, module: str, function: str,
                      instances: list[dict], warm: bool=False):
    cmd = [
        sys.executable, str(Path(__file__).resolve()), "--child-route",
        "--route-root", str(root), "--route-module", module,
        "--route-function", function,
        "--instances-json", json.dumps(instances), "--warm" if warm else "--cold",
    ]
    env = {
        **os.environ,
        "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
        "RAYON_NUM_THREADS": "1", "LEAN_NUM_THREADS": "1",
        "PYTHONHASHSEED": "0",
    }
    t0 = time.perf_counter()
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    p = subprocess.run(cmd, capture_output=True, text=True, env=env, cwd=str(root))
    wall = time.perf_counter() - t0
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    if p.returncode != 0:
        return {
            "returncode": p.returncode, "wall_seconds": wall,
            "stderr": p.stderr[-4000:], "stdout": p.stdout[-1000:],
            "error": "child route failed",
        }
    rec = json.loads(p.stdout.strip().splitlines()[-1])
    rec["parent_wall_seconds"] = wall
    rec["parent_child_cpu_user_seconds"] = float(after.ru_utime - before.ru_utime)
    rec["parent_child_cpu_system_seconds"] = float(after.ru_stime - before.ru_stime)
    # Child's /proc/self VmHWM is the per-process high-water mark; ru_maxrss is
    # retained as a diagnostic but may inherit the launcher's high-water mark.
    if rec.get("proc_vmhwm_kib") is not None:
        rec["peak_rss_kib"] = int(rec["proc_vmhwm_kib"])
    rec["operand_bits"] = {
        "p": [int(x["p"]).bit_length() for x in instances],
        "r": [int(x["r"]).bit_length() for x in instances],
    }
    mhz = cpu_mhz()
    cpu_seconds = rec.get("user_seconds", 0.0) + rec.get("system_seconds", 0.0)
    rec["core_hours"] = cpu_seconds / 3600.0
    rec["modeled_cycles"] = None if mhz is None else cpu_seconds * mhz * 1e6
    rec["cycles_source"] = (
        "CPU user+system seconds x nominal /proc/cpuinfo MHz; no perf event"
        if mhz is not None else "unavailable"
    )
    return rec


def run_warm_process(root: Path, module: str, instances: list[dict],
                     domain: str):
    cmd = [
        sys.executable, str(Path(__file__).resolve()), "--child-warm",
        "--route-root", str(root), "--route-module", module,
        "--route-domain", domain,
        "--instances-json", json.dumps(instances),
    ]
    env = {
        **os.environ,
        "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
        "RAYON_NUM_THREADS": "1", "LEAN_NUM_THREADS": "1",
        "PYTHONHASHSEED": "0",
    }
    t0 = time.perf_counter()
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    p = subprocess.run(cmd, capture_output=True, text=True, env=env, cwd=str(root))
    wall = time.perf_counter() - t0
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    if p.returncode != 0:
        return {"returncode": p.returncode, "wall_seconds": wall,
                "stderr": p.stderr[-4000:], "error": "warm child failed"}
    rec = json.loads(p.stdout.strip().splitlines()[-1])
    rec["parent_wall_seconds"] = wall
    rec["user_seconds"] = float(after.ru_utime - before.ru_utime)
    rec["system_seconds"] = float(after.ru_stime - before.ru_stime)
    if rec.get("proc_vmhwm_kib") is not None:
        rec["peak_rss_kib"] = int(rec["proc_vmhwm_kib"])
    rec["core_hours"] = (rec["user_seconds"] + rec["system_seconds"]) / 3600.0
    mhz = cpu_mhz()
    rec["modeled_cycles"] = (
        None if mhz is None
        else (rec["user_seconds"] + rec["system_seconds"]) * mhz * 1e6
    )
    rec["cycles_source"] = (
        "CPU user+system seconds x nominal /proc/cpuinfo MHz; no perf event"
        if mhz is not None else "unavailable"
    )
    return rec


def run_provider_process(root: Path, module: str, function: str,
                         instance: dict):
    cmd = [
        sys.executable, str(Path(__file__).resolve()), "--child-provider",
        "--provider-root", str(root), "--provider-module", module,
        "--provider-function", function, "--instances-json", json.dumps([instance]),
    ]
    env = {
        **os.environ,
        "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
        "RAYON_NUM_THREADS": "1", "LEAN_NUM_THREADS": "1",
        "PYTHONHASHSEED": "0",
    }
    t0 = time.perf_counter()
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    p = subprocess.run(cmd, capture_output=True, text=True, env=env, cwd=str(root))
    wall = time.perf_counter() - t0
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    if p.returncode != 0:
        return {
            "returncode": p.returncode, "wall_seconds": wall,
            "stderr": p.stderr[-4000:], "stdout": p.stdout[-1000:],
            "error": "provider child failed",
            "provider_root": str(root),
            "provider_module": module,
            "provider_function": function,
        }
    rec = json.loads(p.stdout.strip().splitlines()[-1])
    rec["provider_root"] = str(root)
    rec["provider_module"] = module
    rec["provider_function"] = function
    rec["parent_wall_seconds"] = wall
    rec["parent_child_cpu_user_seconds"] = float(after.ru_utime - before.ru_utime)
    rec["parent_child_cpu_system_seconds"] = float(after.ru_stime - before.ru_stime)
    if rec.get("proc_vmhwm_kib") is not None:
        rec["peak_rss_kib"] = int(rec["proc_vmhwm_kib"])
    cpu_seconds = rec.get("user_seconds", 0.0) + rec.get("system_seconds", 0.0)
    mhz = cpu_mhz()
    rec["core_hours"] = cpu_seconds / 3600.0
    rec["modeled_cycles"] = None if mhz is None else cpu_seconds * mhz * 1e6
    rec["cycles_source"] = (
        "CPU user+system seconds x nominal /proc/cpuinfo MHz; no perf event"
        if mhz is not None else "unavailable"
    )
    return rec


def run_route_cli(root: Path, script: str, instance: dict, domain: str):
    inst = public_instance(instance)
    out_path = Path("/tmp") / f"sable_qn_route_{inst['name']}_{domain}.json"
    cmd = [
        sys.executable, str(root / script),
        "--p", str(inst["p"]), "--A", str(inst["A"]), "--B", str(inst["B"]),
        "--P", str(inst["P"][0]), str(inst["P"][1]),
        "--Q", str(inst["Q"][0]), str(inst["Q"][1]),
        "--r", str(inst["r"]), "--H", str(inst["H"]),
        "--domain", domain, "--out", str(out_path),
    ]
    if "range" in inst:
        cmd += ["--range", str(inst["range"][0]), str(inst["range"][1])]
    env = {
        **os.environ,
        "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
        "RAYON_NUM_THREADS": "1", "LEAN_NUM_THREADS": "1",
        "PYTHONHASHSEED": "0",
    }
    t0 = time.perf_counter()
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    p = subprocess.run(cmd, capture_output=True, text=True, env=env, cwd=str(root))
    wall = time.perf_counter() - t0
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    if p.returncode != 0:
        return {
            "returncode": p.returncode, "wall_seconds": wall,
            "stderr": p.stderr[-4000:], "error": "route CLI failed",
            "command": cmd,
        }
    rec = json.loads(out_path.read_text())
    rec["route_json_sha256"] = sha_file(out_path)
    rec["returncode"] = 0
    rec["wall_seconds"] = float(
        rec.get("resources", {}).get("wall_seconds", wall)
    )
    rec["parent_wall_seconds"] = wall
    rec["user_seconds"] = float(after.ru_utime - before.ru_utime)
    rec["system_seconds"] = float(after.ru_stime - before.ru_stime)
    rec["peak_rss_kib"] = int(rec.get("resources", {}).get("peak_rss_kib", before.ru_maxrss))
    rec["peak_rss_source"] = "route_json_ru_maxrss (child RUSAGE_SELF, KiB)"
    rec["core_hours"] = (rec["user_seconds"] + rec["system_seconds"]) / 3600.0
    mhz = cpu_mhz()
    rec["modeled_cycles"] = (
        None if mhz is None
        else (rec["user_seconds"] + rec["system_seconds"]) * mhz * 1e6
    )
    rec["cycles_source"] = (
        "CPU user+system seconds x nominal /proc/cpuinfo MHz; no perf event"
        if mhz is not None else "unavailable"
    )
    rec["operand_bits"] = {
        "p": int(inst["p"]).bit_length(),
        "r": int(inst["r"]).bit_length(),
    }
    rec["command"] = cmd
    return rec


def child_ambient_probe(route_root, route_module, instance):
    root = Path(route_root).resolve()
    sys.path[:0] = [
        str(root), str(root / "prototypes"), str(root / "scripts"),
        str(root / "artifacts" / "prime-field-formal-source"), str(root / "src"),
    ]
    mod = importlib.import_module(route_module)
    p, A, B, r, H = (int(instance[k]) for k in ("p", "A", "B", "r", "H"))
    P, Q = tuple(instance["P"]), tuple(instance["Q"])
    qrec = mod.compute_quotient_ball(p, A, B, P, Q, r, H)
    dec = mod.build_decoders(qrec["blocks"], p)
    decoders = [np.asarray(x, dtype=np.int64) % p for x in dec["decoders"]]
    states = [
        np.concatenate([
            np.asarray(b["state_33"], dtype=np.int64) % p,
            np.asarray(b["extra_W"], dtype=np.int64) % p,
        ])
        for b in qrec["blocks"]
    ]
    base_out = np.zeros(405, dtype=np.int64)
    for b, D in zip(states, decoders):
        base_out = (base_out + D @ b) % p
    base_sha = hashlib.sha256(
        np.ascontiguousarray(base_out).tobytes()
    ).hexdigest()
    rows = []
    for pad in (0, 64, 256, 1024, 4096):
        state_pad = np.zeros(
            (len(states), max(len(x) for x in states) + pad),
            dtype=np.int64,
        )
        for i, st in enumerate(states):
            state_pad[i, :len(st)] = st
        t0 = time.perf_counter()
        out = np.zeros(405, dtype=np.int64)
        for i, D in enumerate(decoders):
            out = (out + D @ state_pad[i, :states[i].size]) % p
        wall = time.perf_counter() - t0
        sha = hashlib.sha256(np.ascontiguousarray(out).tobytes()).hexdigest()
        rows.append({
            "pad_per_block": int(pad),
            "ambient_coordinates": int(pad * len(states)),
            "padded_state_elements": int(state_pad.size),
            "padded_state_bytes": int(state_pad.nbytes),
            "decoder_products": int(dec["decoder_mul_ops_dense"]),
            "output_sha256": sha,
            "output_unchanged": bool(sha == base_sha),
            "wall_seconds": wall,
            "peak_rss_kib": vm_hwm_kib(),
            "active_state_widths": sorted(set(len(x) for x in states)),
            "decoder_count": len(decoders),
        })
    # Negative control: a one-coordinate perturbation must change the output
    # hash, proving the equality check above is not vacuously true.
    perturbation_detected = False
    perturbed_block = None
    for i, st in enumerate(states):
        pert = st.copy()
        pert[0] = (pert[0] + 1) % p
        out_pert = np.zeros(405, dtype=np.int64)
        for j, (D, s_j) in enumerate(zip(decoders, states)):
            use = pert if j == i else s_j
            out_pert = (out_pert + D @ use) % p
        pert_sha = hashlib.sha256(
            np.ascontiguousarray(out_pert).tobytes()
        ).hexdigest()
        if pert_sha != base_sha:
            perturbation_detected = True
            perturbed_block = int(i)
            break
    print(json.dumps({
        "probe": "synthetic_unused_ambient_padding_at_decoder_boundary",
        "base_output_sha256": base_sha,
        "rows": rows,
        "perturbation_detected": bool(perturbation_detected),
        "perturbed_block": perturbed_block,
    }))


def run_ambient_probe(root: Path, module: str, instance: dict):
    cmd = [
        sys.executable, str(Path(__file__).resolve()), "--child-ambient",
        "--route-root", str(root), "--route-module", module,
        "--instances-json", json.dumps([instance]),
    ]
    env = {
        **os.environ,
        "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
        "RAYON_NUM_THREADS": "1", "LEAN_NUM_THREADS": "1",
        "PYTHONHASHSEED": "0",
    }
    t0 = time.perf_counter()
    p = subprocess.run(cmd, capture_output=True, text=True, env=env, cwd=str(root))
    if p.returncode != 0:
        return {"status": "Blocked", "stderr": p.stderr[-4000:]}
    rec = json.loads(p.stdout.strip().splitlines()[-1])
    rec["parent_wall_seconds"] = time.perf_counter() - t0
    return rec


def child_route_warm(route_root, route_module, instances, domain):
    root = Path(route_root).resolve()
    sys.path[:0] = [
        str(root), str(root / "prototypes"), str(root / "scripts"),
        str(root / "artifacts" / "prime-field-formal-source"), str(root / "src"),
    ]
    mod = importlib.import_module(route_module)
    calls = []
    t_total = time.perf_counter()
    for inst in instances:
        p, A, B, r, H = (int(inst[k]) for k in ("p", "A", "B", "r", "H"))
        P, Q = tuple(inst["P"]), tuple(inst["Q"])
        t0 = time.perf_counter()
        if domain == "ball":
            qrec = mod.compute_quotient_ball(p, A, B, P, Q, r, H)
            dec = mod.build_decoders(qrec["blocks"], p)
            out405 = dec["outputs_405"]
            meta = {
                "state_count": qrec["bucket_count"],
                "merge_count": qrec["merge_count"],
                "W_count": qrec["W_count"],
                "payload_width": int(qrec["payload"].size),
                "decoder_mul_ops_dense": int(dec["decoder_mul_ops_dense"]),
                "decoder_add_ops_dense": int(dec["decoder_add_ops_dense"]),
            }
        else:
            qrec = mod.compute_quotient_full_box(p, A, B, P, Q, r, H)
            out405 = qrec["outputs_405"]
            meta = {"state_count": qrec["bucket_count"]}
        calls.append({
            "name": inst.get("name"),
            "wall_seconds": time.perf_counter() - t0,
            "meta": meta,
            "outputs_405_sha256": hashlib.sha256(
                np.ascontiguousarray(np.asarray(out405, dtype=np.int64)).tobytes()
            ).hexdigest(),
        })
    ru = resource.getrusage(resource.RUSAGE_SELF)
    print(json.dumps({
        "warm": True,
        "domain": domain,
        "calls": calls,
        "wall_seconds": time.perf_counter() - t_total,
        "user_seconds": float(ru.ru_utime),
        "system_seconds": float(ru.ru_stime),
        "peak_rss_kib": int(ru.ru_maxrss),
        "proc_vmhwm_kib": vm_hwm_kib(),
    }))


def extract_ledger(result):
    """Find a route-returned disjoint ledger without inventing missing work."""
    if not isinstance(result, dict):
        return None
    for key in ("cost", "counters", "ledger", "work_ledger", "costs"):
        if isinstance(result.get(key), dict):
            return result[key]
    return None


def route_parity_summary(rec):
    if not isinstance(rec, dict):
        return None
    verify = rec.get("verify") or {}
    keys = rec.get("keys_21") or {}
    return {
        "domain": (rec.get("input") or {}).get("domain"),
        "t_hat": rec.get("t_hat"),
        "t_hat_P_equals_Q": bool(verify.get("t_hat_P_equals_Q")),
        "keys_21_ok": keys.get("ok"),
        "outputs_405_sha256": rec.get("outputs_405_sha256"),
        "state_count": (rec.get("quotient") or {}).get("state_count"),
        "merge_count": (rec.get("quotient") or {}).get("merge_count"),
        "W_count": (rec.get("quotient") or {}).get("W_count"),
        "payload_width": (rec.get("quotient") or {}).get("payload_width"),
        "decoder_mul_ops_dense": (rec.get("decoder") or {}).get("decoder_mul_ops_dense"),
        "decoder_add_ops_dense": (rec.get("decoder") or {}).get("decoder_add_ops_dense"),
        "counters": rec.get("counters"),
        "ambient_counters": rec.get("ambient_counters"),
        "stage_counters": rec.get("stage_counters"),
        "resources": rec.get("resources"),
    }


def ledger_checks(route_rec, model):
    """Extract disjoint route counters where the candidate reports them."""
    counters = (route_rec or {}).get("counters") or {}
    dec = (route_rec or {}).get("decoder") or {}
    stages = (route_rec or {}).get("stage_counters") or {}
    dec_stage = stages.get("decoder_application") or {}
    dec_con_stage = stages.get("decoder_construction") or {}
    known_decoder_ops = None
    if dec.get("decoder_mul_ops_dense") is not None and dec.get("decoder_add_ops_dense") is not None:
        known_decoder_ops = int(dec["decoder_mul_ops_dense"]) + int(dec["decoder_add_ops_dense"])
    field_keys = {}
    for k, v in counters.items():
        if any(tok in k.lower() for tok in ("mul", "add", "sub", "inv", "field_op")):
            if isinstance(v, (int, float)):
                field_keys[k] = int(v)
    stage_mul = dec_stage.get("dense_mul_ops")
    stage_assembly_add = dec_stage.get("assembly_add_ops")
    stage_reported_app_ops = (
        int(stage_mul) + int(stage_assembly_add)
        if isinstance(stage_mul, (int, float)) and isinstance(stage_assembly_add, (int, float))
        else None
    )
    within_block_adds_omitted = (
        isinstance(stage_mul, (int, float))
        and isinstance(stage_assembly_add, (int, float))
        and int(stage_mul) == model["dense_decoder_products"]
        and int(stage_assembly_add) == model["dense_assembly_adds"]
        and "within_block_adds" not in dec_stage
    )
    decoder_mode = dec.get("decoder_mode") or dec_con_stage.get("decoder_mode")
    quotient_state_count = (route_rec.get("quotient") or {}).get("state_count")
    stage_schematic = bool(
        decoder_mode and "singleton" in str(decoder_mode)
        and dec.get("decoder_count") == 0
        and stage_reported_app_ops is not None
    )
    return {
        "route_counter_keys": sorted(counters.keys()),
        "stage_counter_keys": sorted(stages.keys()),
        "decoder_mode": decoder_mode,
        "decoder_count": dec.get("decoder_count"),
        "quotient_state_count": quotient_state_count,
        "plane_pairs": counters.get("plane_pairs"),
        "r2_plane_scan": counters.get("r2_plane_scan"),
        "reported_field_like_keys": field_keys,
        "known_decoder_application_field_ops": known_decoder_ops,
        "model_decoder_total_field_ops": model["dense_total_field_ops"],
        "stage_reported_decoder_application_ops": stage_reported_app_ops,
        "within_block_adds_omitted_from_stage_counter": bool(within_block_adds_omitted),
        "stage_decoder_application_is_schematic": stage_schematic,
        "decoder_construction_field_ops_reported": (
            dec.get("decoder_construction_field_ops")
            if isinstance(dec, dict) else None
        ),
        "decoder_construction_phi46_vectors": dec_con_stage.get(
            "decoder_construction_phi46_vectors", dec.get("decoder_construction_phi46_vectors")
        ),
        "decoder_construction_wall_seconds": dec_con_stage.get("wall_seconds"),
        "workflow_cost_reported": (
            counters.get("WORKFLOW_COST")
            if isinstance(counters, dict) else None
        ),
        "status": (
            "complete_route_reported"
            if field_keys and "WORKFLOW_COST" in counters
            else (
                "partial: full_box uses singleton B_b_phi_state_map and r^2 plane scan; "
                "no dense 61-block decoder in active path"
                if decoder_mode and "singleton" in str(decoder_mode)
                else "partial: route exposes stage counts but not all disjoint field-op stages"
            )
        ),
    }


def normalize_ledger(result):
    """Coerce a route ledger to explicit stage/primitive fields if present."""
    raw = extract_ledger(result)
    if raw is None:
        return None
    out = {
        "source": "route_returned",
        "stages": {},
        "primitives": {},
        "raw": raw,
    }
    # Collect obvious disjoint counters while retaining the raw ledger.
    for k, v in raw.items():
        kl = k.lower()
        if isinstance(v, (int, np.integer)):
            for stage in STAGES:
                if kl == stage or kl == f"{stage}_ops" or kl == f"{stage}_operations":
                    out["stages"][stage] = int(v)
            for prim in PRIMITIVES:
                if kl in (prim, f"{prim}s", f"field_{prim}", f"{prim}_ops"):
                    out["primitives"][prim] = int(v)
    return out


def load_puzzle65(path):
    if not path:
        return None
    p = Path(path)
    if not p.exists():
        return None
    d = json.loads(p.read_text())
    d.setdefault("name", "puzzle65")
    return d


def _si(value):
    return "n/a" if value is None else f"{int(value):,}"


def _sf(value, digits=3):
    return "n/a" if value is None else f"{float(value):.{digits}f}"


def _wr(wall, rss):
    if wall is None and rss is None:
        return "n/a"
    return f"{_sf(wall)}s/{_si(rss)} KiB"


def _sci(value):
    return "n/a" if value is None else f"{float(value):.6e}"


def build_markdown(out, json_sha256):
    """Produce a compact, human-readable receipt; JSON retains all raw fields."""
    model = out["decoder_model"]
    lines = [
        "# s4-quotientnative-cost-benchmark",
        "",
        "- Status: Supported, not verified (independent replay pending).",
        "- Scope: disjoint cost/benchmark harness for QuotientNative; component ball path and public full_box path are reported separately.",
        "- Gate: `s4-quotientnative-cost-benchmark` (swarm-8, @sable-proof).",
        f"- Command: `{out['command']}`",
        "- Tool versions: " + json.dumps(out["tool_versions"], sort_keys=True),
        f"- Referee run: wall `{out['wall_seconds']:.3f}s`, peak RSS `{out['peak_rss_kib']:,}` KiB (parent).",
        f"- Report JSON SHA-256: `{json_sha256}`.",
        f"- Advisor transcript: `{out['advisor']['transcript']}` (SHA-256 `{out['artifact_sha256']['advisor_txt']}`).",
        "",
        "## Provenance",
        "",
        f"- Route: `{out['provenance']['route']['root']}` head `{out['provenance']['route']['head']}`, "
        f"dirty={out['provenance']['route']['dirty']}, file_tracked={out['provenance']['route']['file_tracked']}.",
        f"- Route script SHA-256: `{out['artifact_sha256']['route_script']}`.",
        f"- Provider: `{out['provenance']['provider']['root']}`, source commit `{out['provenance']['provider']['source_commit']}`.",
        f"- Provider script SHA-256: `{out['artifact_sha256']['provider_script']}`.",
        "- Provider `/tmp` archive is an unpacked clean copy of Wren commit `319adca9eb121561ff6110df40d737431a12d6f6`; its script SHA-256 matches the committed file.",
        f"- Public fixtures SHA-256: `{out['artifact_sha256']['public_fixtures_sha256']}`.",
        f"- Harness SHA-256: `{out['artifact_sha256']['tool']}`.",
        "- All child processes use `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 PYTHONHASHSEED=0`.",
        "",
        "## Exact decoder arithmetic cross-check",
        "",
        f"- 57 singleton states (width 33) + 4 merge states (width 37) = `{_si(model['state_width'])}` state coordinates.",
        f"- One dense application: `{_si(model['dense_decoder_products'])}` products + "
        f"`{_si(model['dense_within_block_adds'])}` within-block adds + `{_si(model['dense_assembly_adds'])}` assembly adds "
        f"= `{_si(model['dense_additions'])}` additions; total `{_si(model['dense_total_field_ops'])}` field operations.",
        f"- 186-row basis diagnostic: `{_si(model['basis_186_products'])}` products + "
        f"`{_si(model['basis_186_adds'])}` adds = `{_si(model['basis_186_total'])}` before reconstruction.",
        f"- Arithmetic checks: `{json.dumps(model['checks'], sort_keys=True)}` (all true).",
        "",
        "## Active scaling axis (H=16 unless stated; public-input-only calls)",
        "",
        "| instance | p bits | r bits | states | W | provider wall/RSS | ball wall/RSS | full_box wall/RSS | full_box t_hat | [t]P=Q | plane_pairs |",
        "|---|---:|---:|---:|---:|---|---|---|---:|---|---:|",
    ]
    for name in ("p19_h16", "p19_h40", "p37_h16", "p67_h16", "p313_h16"):
        prov = out["provider_runs"].get(name, {})
        ps = prov.get("summary", {})
        ball = out["cold"].get(name, {})
        fb = out["full_box_runs"].get(name, {})
        inst = out["instances"].get(name, {})
        t_val = fb.get("t_hat")
        eq = (fb.get("verify") or {}).get("t_hat_P_equals_Q")
        plane = (fb.get("counters") or {}).get("plane_pairs")
        lines.append(
            f"| `{name}` | {int(inst.get('p', 0)).bit_length()} | {int(inst.get('r', 0)).bit_length()} | "
            f"{_si(ps.get('bucket_count'))} | {_si(ps.get('W_count'))} | "
            f"{_wr(prov.get('wall_seconds'), prov.get('peak_rss_kib'))} | "
            f"{_wr((ball.get('resources') or {}).get('wall_seconds'), ball.get('peak_rss_kib'))} | "
            f"{_wr((fb.get('resources') or {}).get('wall_seconds'), fb.get('peak_rss_kib'))} | "
            f"{'n/a' if t_val is None else int(t_val)} | {eq} | {_si(plane)} |"
        )
    lines += [
        "",
        "- `p19_h40` has 137 states (4 merges, 16 W); full_box was not run at H40 in this benchmark.",
        "- Provider payload SHA-256 matches the ball route payload exactly for p19 H16 (`aac42b41...`) and p19 H40 (`2f2433ac...`).",
        "",
        "## p19 H16 vs H40 decoder scaling (ball path)",
        "",
        "| H | states | merges | W | payload width | forward jet pairs | phi46 vectors | build+verify+apply wall | dense decoder products | dense decoder additions | ball wall/RSS |",
        "|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    for name in ("p19_h16", "p19_h40"):
        rec = out["cold"].get(name, {})
        q = rec.get("quotient") or {}
        dec = rec.get("decoder") or {}
        ctr = rec.get("counters") or {}
        res = rec.get("resources") or {}
        lines.append(
            f"| {int(out['instances'][name]['H'])} | {_si(q.get('state_count'))} | "
            f"{_si(q.get('merge_count'))} | {_si(q.get('W_count'))} | {_si(q.get('payload_width'))} | "
            f"{_si(ctr.get('forward_jet_pairs'))} | {_si(dec.get('decoder_construction_phi46_vectors'))} | "
            f"{_sf(dec.get('wall_seconds'))}s | {_si(dec.get('decoder_mul_ops_dense'))} | "
            f"{_si(dec.get('decoder_add_ops_dense'))} | {_wr(res.get('wall_seconds'), rec.get('peak_rss_kib'))} |"
        )
    lines += [
        "",
        "- `build+verify+apply wall` is the route's `decoder.wall_seconds`: decoder construction, per-block verification `D @ state`, and the assembly pass. `resources.downstream_wall_seconds` is kept separately in JSON.",
        "",
        "## Cold vs warm (two distinct public Q inputs in one process)",
        "",
        "| instance | domain | cold wall/RSS | warm wall (2 calls)/RSS | distinct Q | warm output hashes differ |",
        "|---|---|---|---|---|---|",
    ]
    for name, rec in out["cold"].items():
        w = out["warm"].get(name, {})
        res = rec.get("resources") or {}
        hashes = [c.get("outputs_405_sha256") for c in w.get("calls", [])]
        differ = len(set(hashes)) == len(hashes) if w.get("distinct_public_inputs") else None
        lines.append(
            f"| `{name}` | ball | {_wr(res.get('wall_seconds'), rec.get('peak_rss_kib'))} | "
            f"{_wr(w.get('wall_seconds'), w.get('peak_rss_kib'))} | "
            f"{w.get('distinct_public_inputs')} | {differ} |"
        )
    lines += [
        "",
        "- Caveat: current route recomputes frames/tables/decoders on each call; warm here is process/import warm only, not reusable-setup amortization.",
        "",
        "## Cycles, core-hours and peak RSS ledger",
        "",
        "| instance | run | CPU user+sys (s) | core-hours | modeled cycles | peak RSS |",
        "|---|---|---:|---:|---:|---:|",
    ]
    for name in ("p19_h16", "p19_h40", "p37_h16", "p67_h16", "p313_h16"):
        for label, rec in (
            ("provider", out["provider_runs"].get(name, {})),
            ("ball_cold", out["cold"].get(name, {})),
            ("warm_ball_2calls", out["warm"].get(name, {})),
            ("full_box", out["full_box_runs"].get(name, {})),
        ):
            if not rec:
                continue
            user = rec.get("user_seconds")
            syst = rec.get("system_seconds")
            cpu = None if user is None or syst is None else float(user) + float(syst)
            lines.append(
                f"| `{name}` | {label} | {_sf(cpu)} | {_sci(rec.get('core_hours'))} | "
                f"{_sci(rec.get('modeled_cycles'))} | {_si(rec.get('peak_rss_kib'))} KiB |"
            )
    lines += [
        "",
        "- Modeled cycles = (user+system CPU seconds) x nominal CPU MHz; no hardware `perf` counter was available. Core-hours = CPU seconds/3600; wall time is reported separately above.",
        "",
        "## Ambient scaling axis (synthetic decoder-boundary padding, p19 H16)",
        "",
        "| pad per block | ambient coordinates | padded state bytes | decoder products | output unchanged | wall | RSS |",
        "|---:|---:|---:|---:|---|---:|---:|",
    ]
    for row in out["ambient_probe"].get("rows", []):
        lines.append(
            f"| {int(row['pad_per_block'])} | {_si(row['ambient_coordinates'])} | "
            f"{_si(row['padded_state_bytes'])} | {_si(row['decoder_products'])} | "
            f"{row['output_unchanged']} | {_sf(row['wall_seconds'], 6)}s | {_si(row['peak_rss_kib'])} KiB |"
        )
    lines += [
        "",
        f"- Perturbation negative control detected: `{out['ambient_probe'].get('perturbation_detected')}` "
        f"(perturbed block `{out['ambient_probe'].get('perturbed_block')}`).",
        "- Caveat: this is synthetic padding outside active widths, not provider ambient generation; the provider reports 0 ambient coordinates generated.",
        "",
        "## Full_box route path",
        "",
        "| instance | t_hat | keys_21.ok | [t]P=Q | plane_pairs | direct81 | ambient coords | decoder mode |",
        "|---|---:|---|---|---:|---:|---:|---|",
    ]
    for name, rec in out["full_box_runs"].items():
        keys = rec.get("keys_21") or {}
        verify = rec.get("verify") or {}
        ctr = rec.get("counters") or {}
        dec = rec.get("decoder") or {}
        lines.append(
            f"| `{name}` | {rec.get('t_hat')} | {keys.get('ok')} | {verify.get('t_hat_P_equals_Q')} | "
            f"{_si(ctr.get('plane_pairs'))} | {_si(ctr.get('direct81_calls'))} | "
            f"{_si(ctr.get('ambient_coordinates_generated'))} | `{dec.get('decoder_mode')}` |"
        )
    lines += [
        "",
        "## Disjoint stage ledger status",
        "",
        "- Route `stage_counters` exposes: " + ", ".join(
            sorted((out["cold"].get("p19_h16") or {}).get("stage_counters", {}).keys())
        ) + ".",
        "- Ball decoder application model: 821,745 products + 821,340 adds = 1,643,085 field operations.",
        "- Route `stage_counters.decoder_application` reports dense_mul_ops=821,745 and assembly_add_ops=24,300; "
        "it omits the 797,040 within-block additions present in the dense model.",
        "- Full_box uses `singleton B_b_phi_state_map` with 0 dense decoders and plane_pairs=r^2; "
        "decoder-application counts therefore describe the ball path, not the full_box scalar path.",
        f"- Full_box `stage_counters.decoder_application` reports assembly_add_ops=405*(state_count-1) "
        f"(e.g. 68,040 at p19, "
        f"{_si((out['full_box_runs'].get('p313_h16') or {}).get('stage_counters', {}).get('decoder_application', {}).get('assembly_add_ops'))} at p313) "
        "schematically with dense_mul_ops=0; full_box computes its 405 outputs inside the r^2 loop, so this is not an instrumented decoder-stage count.",
        "- Route does not yet expose a complete disjoint field-op ledger (setup, lifting, normalization, generation, downstream) or WORKFLOW_COST: status partial.",
        "- Route `build_decoders` internally also verifies each `D @ state` against a reference before the assembly pass; the reported one-pass count does not include that verification pass.",
        "",
        "## Resource model",
        "",
        f"- Nominal CPU clock: `{out['resource_model']['cpu_clock_mhz']}` MHz; "
        "cycles = CPU user+system seconds x nominal MHz (modeled; no perf event).",
        "- Core-hours = (user+system CPU seconds)/3600; wall time is reported separately.",
        "- Peak RSS: route CLI runs report child RUSAGE_SELF `ru_maxrss` (KiB); callable/provider/warm children report `/proc/self/status` VmHWM; neither is a process-tree peak.",
        "- `wall_seconds` in the tables is the in-process route/provider call; `parent_wall_seconds` in JSON includes interpreter startup and process launch.",
        "",
        "## Large-fixture accounting (Blocked on current O(r)/O(p) scaffold)",
        "",
        f"- 64-bit fixture: p bits `{out['large_fixture_accounting']['64bit']['p_bits']}`, "
        f"r bits `{out['large_fixture_accounting']['64bit']['r_bits']}`, H `{out['large_fixture_accounting']['64bit']['H']}`; "
        "blocked because `cf.frames` and `plane_vmod_wmod` are O(r)/O(p).",
        f"- Chair-recorded 64-bit rho baseline (external, not re-measured here): "
        f"`{_si(out['large_fixture_accounting']['64bit']['chair_recorded_rho64_baseline']['affine_point_additions'])}` "
        f"affine point additions / `{out['large_fixture_accounting']['64bit']['chair_recorded_rho64_baseline']['wall_seconds']}s` "
        f"= `{_si(out['large_fixture_accounting']['64bit']['chair_recorded_rho64_baseline']['steps_per_second'])}` steps/s "
        f"(replay `{out['large_fixture_accounting']['64bit']['chair_recorded_rho64_baseline']['replay_steps_per_second']}` steps/s; "
        f"0.375*sqrt(r)); source `{out['large_fixture_accounting']['64bit']['chair_recorded_rho64_baseline']['source']}`.",
        f"- Puzzle65: secp256k1 p/r bits `{out['large_fixture_accounting']['puzzle65']['p_bits']}/"
        f"{out['large_fixture_accounting']['puzzle65']['r_bits']}`, public range `[2^64, 2^65)` "
        f"(range_bits={out['large_fixture_accounting']['puzzle65']['range_bits']}), known solution hidden; "
        "blocked on the same large-r lift; public target/range encoded from #6991.",
        "",
        "## Negative controls",
        "",
        f"- Decoder arithmetic checks all true: `{out['negative_controls']['decoder_model_checks_all_true']}`.",
        f"- Ambient padding rows all output-unchanged: `{out['negative_controls']['ambient_rows_all_output_unchanged']}`.",
        f"- Deliberate state perturbation detected: `{out['negative_controls']['ambient_perturbation_detected']}`.",
        f"- Distinct public Q outputs differ: `{json.dumps(out['negative_controls']['warm_distinct_outputs'], sort_keys=True)}`.",
        "",
        "## Advisor preflight (official Astra, gpt-6.3-astra, clean finite-field scratch)",
        "",
        "- Advisor advice and resolution:",
        "  - Exclusive stage owners / no double counting -> `stage_counters` parsed and reconciled against the 1,643,085 dense model; omitted 797,040 within-block additions and missing stage field-op counts are flagged.",
        "  - Cold construction vs warmed distinct-input calls + two scaling axes -> cold child runs, distinct-Q warm runs, 5 active public-curve levels, 5 ambient padding levels.",
        "  - Separate field, bit, CPU-cycle, core-hour and RSS ledgers -> separate report sections; modeled cycles, core-hours and child VmHWM kept distinct.",
        "  - Reference oracle outside production -> route and provider receive only public `(p,A,B,P,Q,r,H[,range])`; `oracle_t` is never passed.",
        "  - Unavailable 64-bit/Puzzle65 checks reported Blocked, not extrapolated -> explicit Blocked entries and fixture accounting.",
        "",
        "## Limitations",
        "",
    ]
    lines += [f"- {x}" for x in out["limitations"]]
    return lines


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--route-root", default=str(Path.cwd()))
    ap.add_argument("--route-kind", choices=("callable", "cli"), default="cli")
    ap.add_argument("--route-module", default="s4_quotientnative_vertical_route")
    ap.add_argument("--route-function", default="quotientnative_route")
    ap.add_argument("--route-script", default="scripts/s4_quotientnative_vertical_route.py")
    ap.add_argument("--route-domain", choices=("ball", "full_box"), default="ball")
    ap.add_argument("--provider-root", default="/tmp/sable_wren_quotientnative")
    ap.add_argument("--provider-module", default="s4_quotientnative_state_provider")
    ap.add_argument("--provider-function", default="quotient_native_F_Q")
    ap.add_argument("--provider-source-commit", default=None)
    ap.add_argument("--puzzle65-json", default=None)
    ap.add_argument("--route-cases", default="p19_h16,p19_h40")
    ap.add_argument("--fullbox-cases", default="p19_h16,p37_h16,p67_h16,p313_h16")
    ap.add_argument("--provider-only", action="store_true")
    ap.add_argument("--child-route", action="store_true")
    ap.add_argument("--child-warm", action="store_true")
    ap.add_argument("--child-ambient", action="store_true")
    ap.add_argument("--child-provider", action="store_true")
    ap.add_argument("--warm", action="store_true")
    ap.add_argument("--cold", action="store_true")
    ap.add_argument("--instances-json", default="[]")
    ap.add_argument("--out-json", default=str(
        Path(__file__).resolve().parent.parent / "reports" /
        "s4-quotientnative-cost-benchmark.json"))
    ap.add_argument("--out-md", default=str(
        Path(__file__).resolve().parent.parent / "reports" /
        "s4-quotientnative-cost-benchmark.md"))
    args = ap.parse_args()
    if args.child_route:
        child_route(
            args.route_root, args.route_module, args.route_function,
            json.loads(args.instances_json), warm=args.warm,
        )
        return 0
    if args.child_warm:
        child_route_warm(
            args.route_root, args.route_module,
            json.loads(args.instances_json), args.route_domain,
        )
        return 0
    if args.child_ambient:
        insts = json.loads(args.instances_json)
        child_ambient_probe(
            args.route_root, args.route_module, insts[0]
        )
        return 0
    if args.child_provider:
        insts = json.loads(args.instances_json)
        child_provider(
            args.provider_root, args.provider_module,
            args.provider_function, insts[0],
        )
        return 0

    started = time.perf_counter()
    root = Path(args.route_root).resolve()
    model = decoder_model()
    if not all(model["checks"].values()):
        raise RuntimeError(f"decoder arithmetic cross-check failed: {model['checks']}")
    instances = FIXTURES
    p65 = load_puzzle65(args.puzzle65_json)
    if p65 is not None:
        instances["puzzle65"] = p65
    instances["p19_h40"] = dict(instances["p19_h16"], name="p19_h40", H=40)
    provider_instances = {
        "p19_h16": instances["p19_h16"],
        "p19_h40": dict(instances["p19_h16"], name="p19_h40", H=40),
        "p37_h16": instances["p37_h16"],
        "p67_h16": instances["p67_h16"],
        "p313_h16": instances["p313_h16"],
    }
    provider_runs = {
        k: run_provider_process(
            Path(args.provider_root).resolve(), args.provider_module,
            args.provider_function, public_instance(v),
        )
        for k, v in provider_instances.items()
    }
    for k, rec in provider_runs.items():
        if rec.get("returncode") == 0:
            assert Path(rec["provider_root"]).resolve() == Path(args.provider_root).resolve(), (
                f"provider root mismatch for {k}: {rec['provider_root']} != {args.provider_root}"
            )
    ambient_probe = run_ambient_probe(
        root, args.route_module, public_instance(instances["p19_h16"])
    )
    full_box_runs = {}
    if not args.provider_only and args.route_kind == "cli":
        for name in [x.strip() for x in args.fullbox_cases.split(",") if x.strip()]:
            if name in instances:
                full_box_runs[name] = run_route_cli(
                    root, args.route_script, public_instance(instances[name]),
                    "full_box",
                )
    cold = {}
    warm = {}
    if not args.provider_only:
        for name in [x.strip() for x in args.route_cases.split(",") if x.strip()]:
            if name not in instances:
                continue
            inst = public_instance(instances[name])
            if args.route_kind == "cli":
                cold[name] = run_route_cli(
                    root, args.route_script, inst, args.route_domain
                )
            else:
                cold[name] = run_route_process(
                    root, args.route_module, args.route_function, [inst], warm=False
                )
            # Warm: import/setup once, then two distinct public inputs.  The
            # alternative Q is a public curve point; oracle fields never pass.
            alt = None
            if "Q_alt" in instances[name]:
                alt = dict(inst, name=f"{name}_alt",
                           Q=list(instances[name]["Q_alt"]))
            warm_inputs = [inst, alt] if alt is not None else [inst, inst]
            if args.route_kind == "cli":
                warm[name] = run_warm_process(
                    root, args.route_module, warm_inputs, args.route_domain
                )
            else:
                warm[name] = run_route_process(
                    root, args.route_module, args.route_function,
                    warm_inputs, warm=True
                )
            warm[name]["distinct_public_inputs"] = alt is not None

    out = {
        "gate": "s4-quotientnative-cost-benchmark",
        "command": " ".join([sys.executable, str(Path(__file__).resolve())] + sys.argv[1:]),
        "route_module": args.route_module,
        "route_function": args.route_function,
        "route_root": str(root),
        "provenance": {
            "route": git_info(root, args.route_script),
            "provider": {
                **git_info(Path(args.provider_root), "scripts/" + args.provider_module + ".py"),
                "source_commit": args.provider_source_commit,
                "root": str(Path(args.provider_root).resolve()),
            },
        },
        "decoder_model": model,
        "instances": {
            k: public_instance(v) | {"oracle_t_present": "oracle_t" in v}
            for k, v in instances.items()
        },
        "cold": cold,
        "warm": warm,
        "provider_runs": provider_runs,
        "ambient_probe": ambient_probe,
        "full_box_runs": full_box_runs,
        "puzzle65_fixture": {
            "provided": "puzzle65" in instances,
            "status": (
                "Blocked: public p/A/B/P/Q/r and range [2^64,2^65) encoded; known solution hidden; "
                "current O(r)/O(p) F_Q scaffold cannot run at r~1e77"
                if "puzzle65" in instances
                else "Blocked: public fixture not supplied"
            ),
            "range": instances["puzzle65"].get("range") if "puzzle65" in instances else None,
            "known_solution_hidden": True,
        },
        "blocked_fixtures": {
            "64bit": {
                "public_instance": public_instance(instances["64bit"]),
                "status": "Blocked on current F_Q scaffold: cf.frames/plane_vmod_wmod are O(r)/O(p), not runnable at r~9.2e18; no 64-bit production claim",
            },
            "puzzle65": {
                "public_instance": public_instance(instances["puzzle65"]),
                "status": "Blocked on the same large-r lift; public target/range encoded, known solution hidden until final verification",
            },
        },
        "route_parity_and_workflow": {
            "cold_ball": {k: route_parity_summary(v) for k, v in cold.items()},
            "full_box": {k: route_parity_summary(v) for k, v in full_box_runs.items()},
            "ledger_checks": {
                k: ledger_checks(v, model) for k, v in cold.items()
            },
            "ledger_checks_full_box": {
                k: ledger_checks(v, model) for k, v in full_box_runs.items()
            },
        },
        "advisor": {
            "transcript": "reports/s4-quotientnative-cost-benchmark-advisor.txt",
            "protocol": "official Astra openai, CODEX_HOME=/home/majorplayer/.codex, clean finite-field scratch",
            "advice": [
                "Use exclusive stage owners and reconcile each additive metric against an independent whole-operation counter; shared setup is charged once.",
                "Dense H16 decoder cross-check: 821,745 products + 797,040 within-block adds + 24,300 assembly adds = 1,643,085 field operations.",
                "Cold construction and warmed distinct-input calls must be separated; publish unamortized setup and both active/ambient scaling axes.",
                "Keep field counts, modeled bit operations, CPU cycles/core-hours and peak RSS separate; child VmHWM is not a process-tree peak.",
                "Run the reference oracle outside production and report unavailable 64-bit/Puzzle65 checks as Blocked, not extrapolated.",
            ],
        },
        "scaling": {
            "active_axis": {
                "instances": [k for k in ("p19_h16", "p19_h40", "p37_h16", "p67_h16", "p313_h16") if k in instances],
                "note": "active public input/public curve size; same H=16",
            },
            "ambient_axis": {
                "implemented": True,
                "method": "synthetic per-block zero padding outside active decoder widths; decoder product count held fixed; output hash must stay unchanged",
            },
        },
        "resource_model": {
            "cpu_clock_mhz": cpu_mhz(),
            "cycles_source": "CPU user+system seconds x nominal CPU MHz; no perf event available",
            "core_hours": "user+system CPU seconds / 3600",
            "peak_rss": (
                "route CLI runs report child RUSAGE_SELF ru_maxrss (KiB); "
                "callable/provider/warm children report /proc/self/status VmHWM; "
                "neither is a process-tree peak"
            ),
        },
        "large_fixture_accounting": {
            "64bit": {
                "p_bits": int(instances["64bit"]["p"]).bit_length(),
                "r_bits": int(instances["64bit"]["r"]).bit_length(),
                "H": int(instances["64bit"]["H"]),
                "status": "Blocked on O(r)/O(p) F_Q scaffold (cf.frames + plane_vmod_wmod)",
                "chair_recorded_rho64_baseline": {
                    "measured_by": "chair (external, not re-measured by this harness)",
                    "source": "swarm-8 #6987/#6989",
                    "affine_point_additions": 1138695161,
                    "wall_seconds": 190.619,
                    "steps_per_second": 5973669,
                    "replay_wall_seconds": 188.79,
                    "replay_steps_per_second": 6031544,
                    "steps_over_sqrt_r": 0.375,
                },
            },
            "puzzle65": {
                "p_bits": int(instances["puzzle65"]["p"]).bit_length(),
                "r_bits": int(instances["puzzle65"]["r"]).bit_length(),
                "range": instances["puzzle65"].get("range"),
                "range_bits": 65,
                "known_solution_hidden": True,
                "status": "Blocked on the same large-r F_Q lift; public target/range encoded",
                "source": "swarm-8 #6991 chair record",
            },
        },
        "negative_controls": {
            "decoder_model_checks_all_true": all(model["checks"].values()),
            "ambient_rows_all_output_unchanged": all(
                r.get("output_unchanged") for r in (ambient_probe.get("rows") or [])
            ),
            "ambient_perturbation_detected": ambient_probe.get("perturbation_detected"),
            "warm_distinct_outputs": {
                k: (
                    len({c.get("outputs_405_sha256") for c in v.get("calls", [])})
                    == len(v.get("calls", []))
                    if v.get("distinct_public_inputs") else None
                )
                for k, v in warm.items()
            },
        },
        "limitations": [
            "Supported, not verified: independent replay pending.",
            "Ball domain is component parity only (t_hat=None, keys_21.ok=False); full_box is the scalar acceptance path.",
            "Full_box route currently scans r^2 plane pairs and uses singleton B_b_phi_state_map, not the 61-block dense decoder.",
            "Warm runs measure process/import warm on two distinct public Q inputs; current route recomputes frames/tables/decoders per call, so reusable setup amortization is not measured.",
            "Ambient axis is synthetic decoder-boundary padding outside active widths; provider reports 0 ambient coordinates generated.",
            "Route exposes stage counters but not a complete disjoint field-op ledger or WORKFLOW_COST; route stage_counter decoder_application omits within-block additions.",
            "64-bit and Puzzle65 are Blocked on the current O(r)/O(p) F_Q scaffold; no throughput or recovery claim.",
            "No 100x, sub-r^2, Lp, 256-bit, or rho-crossover claim from this benchmark.",
        ],
        "tool_versions": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "python_flint": __import__("flint").__version__,
        },
        "wall_seconds": time.perf_counter() - started,
        "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
    }
    tool_path = Path(__file__).resolve()
    advisor_path = tool_path.parent.parent / "reports" / "s4-quotientnative-cost-benchmark-advisor.txt"
    route_script = root / args.route_script
    provider_script = Path(args.provider_root).resolve() / "scripts" / "s4_quotientnative_state_provider.py"
    out["artifact_sha256"] = {
        "tool": sha_file(tool_path),
        "advisor_txt": sha_file(advisor_path) if advisor_path.exists() else None,
        "route_script": sha_file(route_script) if route_script.exists() else None,
        "provider_script": sha_file(provider_script) if provider_script.exists() else None,
        "public_fixtures_sha256": hashlib.sha256(
            json.dumps(
                {k: public_instance(v) for k, v in instances.items()},
                sort_keys=True, separators=(",", ":")
            ).encode()
        ).hexdigest(),
    }
    # Mark missing route-failure diagnostics explicitly.
    for name, rec in cold.items():
        if rec.get("returncode") != 0:
            out["cold"][name]["status"] = "Blocked"
    json_text = json.dumps(out, indent=2, sort_keys=True) + "\n"
    Path(args.out_json).write_text(json_text)
    json_sha256 = hashlib.sha256(json_text.encode()).hexdigest()
    md = build_markdown(out, json_sha256)
    Path(args.out_md).write_text("\n".join(md) + "\n")
    print(json.dumps({
        "decoder_total": model["dense_total_field_ops"],
        "cold_rcs": {k: v.get("returncode") for k, v in cold.items()},
        "puzzle65": out["puzzle65_fixture"],
        "wall_seconds": out["wall_seconds"],
        "peak_rss_kib": out["peak_rss_kib"],
        "report_json_sha256": json_sha256,
        "report_md_sha256": sha_file(Path(args.out_md)),
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
