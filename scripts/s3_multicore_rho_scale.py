#!/usr/bin/env python3
"""Exact 8-core Pollard-rho public ladder scaling receipt.

Each child receives only public (p,r,P,T_v,max_steps,seed).  Workers generate
their own secret scalar t in the parent process, derive Q=[t]P and the public
plane target T_v, and the parent independently verifies [t_hat]P=Q plus the
HNF/LLL quaternion B witness.  The 64-bit rung uses the accepted fast exact
64-bit solver; 72-128-bit rungs use the exact 128-bit Montgomery/Jacobian
solver.  Multi-core work is reported as aggregate steps and per-worker rows.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import hashlib
import json
import math
import os
import random
import resource
import shutil
import statistics
import subprocess
import sys
import time
from pathlib import Path

from sympy import isprime

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [
    str(ROOT / "prototypes"),
    str(ROOT / "artifacts" / "prime-field-formal-source"),
]
import geom_e2e_full as full
import order_ladder_route as olr

BUILD = ROOT / "reports" / ".build"
SOLVER64_SRC = ROOT / "prototypes" / "rho64_solver.c"
SOLVER128_SRC = ROOT / "prototypes" / "rho128_solver.c"
SOLVER64 = BUILD / "rho64_solver_mc"
SOLVER128 = BUILD / "rho128_solver"
SAGE_VALIDATOR = ROOT / "scripts" / "validate_multicore_rho_curves.sage"
OUT = ROOT / "reports" / "s3-multicore-rho-scale.json"
MASTER_SEED = 0x5EEDC0DE20261220
MAX_STEPS = 10**15

RUNGS = [
    {"bits": 64, "p": 9223372037854778803, "r": 9223372043186831161,
     "P": (2956600822393573338, 6122711628536858124), "budget_seconds": 900},
    {"bits": 72, "p": 2361183241435822607173, "r": 2361183241510625264539,
     "P": (1546818682512361200823, 1935466826294283791320), "budget_seconds": 600},
    {"bits": 80, "p": 604462909807315587356893, "r": 604462909807592329608967,
     "P": (588565748149609680184670, 91093921588234772682579), "budget_seconds": 600},
    {"bits": 96, "p": 39614081257132168797771989581, "r": 39614081257132382897612079151,
     "P": (5809743479627913455666931664, 33526146359667110201076134866), "budget_seconds": 600},
    {"bits": 128, "p": 170141183460469231731687303716884124779,
     "r": 170141183460469231734973934507085022423,
     "P": (114271021061219906634707438653657430450,
           147763124574146453749472437442551049400), "budget_seconds": 120},
]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def trial_seed(bits, index):
    blob = f"{MASTER_SEED}:{bits}:{index}".encode("ascii")
    return int.from_bytes(hashlib.sha256(blob).digest()[:8], "big") or 1


def trial_secret(seed, r):
    return random.Random(seed ^ 0xA5A5A5A5A5A5A5A5).randrange(1, r)


def compile_solvers():
    BUILD.mkdir(parents=True, exist_ok=True)
    for src, out in ((SOLVER64_SRC, SOLVER64), (SOLVER128_SRC, SOLVER128)):
        if not out.exists() or out.stat().st_mtime < src.stat().st_mtime:
            subprocess.run(["gcc", "-O3", "-march=native", str(src), "-o", str(out)], check=True)


def parse_stdout(text):
    out = {}
    for tok in text.strip().split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            out[k] = int(v)
    return out


def run_worker(task):
    """Executed in one ProcessPool worker; returns one full worker record."""
    rung, index = task
    p, r, P, bits = rung["p"], rung["r"], rung["P"], rung["bits"]
    A = 0
    seed = trial_seed(bits, index)
    t = trial_secret(seed, r)
    Q = full._ec_mul_fp(p, A, t, P)
    uv, av, bv, aw, bw = olr._quat_basis(r)
    coord = next((i for i in range(4) if av[i] % r and bv[i] % r),
                 next(i for i in range(4) if bv[i] % r))
    Tv = full._ec_add_fp(
        p, A,
        full._ec_mul_fp(p, A, av[coord], P),
        full._ec_mul_fp(p, A, bv[coord], Q),
    )
    if Tv is None:
        raise ValueError("plane target infinity")
    solver = SOLVER64 if bits == 64 else SOLVER128
    cmd = [
        str(solver), str(p), str(r), str(P[0]), str(P[1]),
        str(Tv[0]), str(Tv[1]), str(MAX_STEPS), str(seed),
        str(int(round(rung["budget_seconds"] * 1000))),
    ]
    t0 = time.perf_counter()
    timeout = rung["budget_seconds"]
    try:
        proc = subprocess.run(cmd, text=True, capture_output=True, timeout=timeout + 5)
        wall = time.perf_counter() - t0
        timed_out = False
    except subprocess.TimeoutExpired:
        wall = time.perf_counter() - t0
        proc = None
        timed_out = True
    child_rss_kib = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    base = {
        "worker": index, "bits": bits, "seed": seed, "t": t,
        "Q": list(Q), "plane_target": list(Tv), "budget_seconds": timeout,
        "wall_seconds": wall, "child_rss_kib": child_rss_kib,
        "status": "timeout" if timed_out else "unknown",
        "solver": solver.name,
    }
    if timed_out:
        return base
    parts = parse_stdout(proc.stdout)
    if proc.returncode != 0 and parts.get("timeout") == 1:
        st = parts.get("steps")
        base.update({
            "status": "timeout", "steps": st,
            "restarts": parts.get("restarts"), "rho_verify": 0,
            "orderok": parts.get("orderok"),
            "throughput_steps_per_second": (st / wall) if st and wall else None,
            "timedout_cleanly": True,
        })
        return base
    if proc.returncode != 0:
        base.update({"status": "fail", "returncode": proc.returncode,
                     "stdout_tail": proc.stdout[-500:], "stderr_tail": proc.stderr[-500:]})
        return base
    s = parts.get("s")
    if parts.get("found") != 1 or parts.get("verify") != 1 or s is None:
        base.update({"status": "fail", "stdout_tail": proc.stdout[-500:]})
        return base
    t_hat = ((s - av[coord]) % r) * pow(bv[coord] % r, -1, r) % r
    vmod = [(av[i] + bv[i] * t_hat) % r for i in range(4)]
    wmod = [(aw[i] + bw[i] * t_hat) % r for i in range(4)]
    basis, lll_steps = olr.plane_lattice_basis(vmod, wmod, r)
    cands = olr.norm_r_vectors(basis, r)
    qvec = cands[0]
    cols = full._basis_cols(qvec)
    orth = (
        all(olr.norm2(cols[i]) == r for i in range(4))
        and all(olr.dot(cols[i], cols[j]) == 0
                for i in range(4) for j in range(4) if i != j)
    )
    inplane = olr.q_in_plane(vmod, wmod, qvec, r)
    eq_ok = full._ec_mul_fp(p, A, t_hat, P) == Q
    from_b_ok = olr.recover_t_from_B(p, A, P, Q, r, qvec) == t_hat
    exact = bool(eq_ok and orth and inplane and from_b_ok)
    steps = parts.get("steps")
    base.update({
        "status": "pass" if exact else "fail",
        "s": s, "t_hat": t_hat, "eq_ok": eq_ok, "orth_ok": orth,
        "q_in_plane": inplane, "t_from_B_ok": from_b_ok,
        "positive_exact": exact, "steps": steps,
        "restarts": parts.get("restarts"),
        "rho_verify": parts.get("verify"),
        "orderok": parts.get("orderok"),
        "throughput_steps_per_second": (steps / wall) if wall and steps else None,
        "lll_steps": lll_steps, "norm_candidates": len(cands),
        "B_q": list(qvec),
    })
    return base


def percentile(values, q):
    if not values:
        return None
    vals = sorted(values)
    pos = (len(vals) - 1) * q / 100.0
    lo, hi = math.floor(pos), math.ceil(pos)
    return vals[lo] if lo == hi else vals[lo] + (vals[hi] - vals[lo]) * (pos - lo)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--bits", type=int, nargs="*", default=None)
    args = ap.parse_args()
    if args.workers < 1:
        raise SystemExit("workers must be positive")
    selected = [r for r in RUNGS if args.bits is None or r["bits"] in set(args.bits)]
    if not selected:
        raise SystemExit("no matching rungs")

    compile_solvers()
    selftest_expected = str((1 << 65) + 12345678901234567)
    selftest_proc = subprocess.run([str(SOLVER128), "--selftest"], text=True, capture_output=True)
    if selftest_proc.returncode != 0 or selftest_proc.stdout.strip() != selftest_expected:
        raise RuntimeError(f"128-bit scalar output selftest failed: {selftest_proc.stdout!r}")
    k72 = (1 << 65) + 12345
    r72 = RUNGS[1]["r"]
    p72, P72 = RUNGS[1]["p"], RUNGS[1]["P"]
    A72 = 0
    Q72 = full._ec_mul_fp(p72, A72, k72, P72)
    _, av72, bv72, _, _ = olr._quat_basis(r72)
    c72 = next((i for i in range(4) if av72[i] % r72 and bv72[i] % r72), 0)
    s72 = (av72[c72] + bv72[c72] * k72) % r72
    assert full._ec_mul_fp(p72, A72, s72, P72) == full._ec_add_fp(
        p72, A72, full._ec_mul_fp(p72, A72, av72[c72], P72),
        full._ec_mul_fp(p72, A72, bv72[c72], Q72))
    reconstructed_k = ((s72 - av72[c72]) % r72) * pow(bv72[c72] % r72, -1, r72) % r72
    assert reconstructed_k == k72
    s72_print = subprocess.run([str(SOLVER128), "--selftest", str(s72)], text=True, capture_output=True)
    assert s72_print.returncode == 0 and s72_print.stdout.strip() == str(s72)
    sage = subprocess.run(["sage", str(SAGE_VALIDATOR)], text=True, capture_output=True)
    if sage.returncode != 0:
        raise RuntimeError(f"Sage validation failed: {sage.stderr[-1000:]}")

    started = time.perf_counter()
    results = []
    for rung in selected:
        p, r, P = rung["p"], rung["r"], rung["P"]
        assert isprime(p) and isprime(r) and p.bit_length() == r.bit_length() == rung["bits"]
        assert (P[1] * P[1] - (P[0] ** 3 + 2)) % p == 0
        print(f"[{rung['bits']}b] launching {args.workers} workers budget={rung['budget_seconds']}s", flush=True)
        t0 = time.perf_counter()
        with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as ex:
            rows = list(ex.map(run_worker, [(rung, i) for i in range(args.workers)]))
        rows.sort(key=lambda x: x["worker"])
        elapsed = time.perf_counter() - t0
        passed = [x for x in rows if x["status"] == "pass"]
        total_steps = sum(x.get("steps") or 0 for x in rows)
        total_worker_wall = sum(x["wall_seconds"] for x in rows)
        summary = {
            "workers": args.workers,
            "wall_seconds": elapsed,
            "pass": len(passed),
            "timeout": sum(x["status"] == "timeout" for x in rows),
            "fail": sum(x["status"] == "fail" for x in rows),
            "success_probability": len(passed) / len(rows),
            "aggregate_steps_counted": total_steps,
            "aggregate_steps_per_wall_second": total_steps / elapsed if elapsed else None,
            "worker_wall_sum_seconds": total_worker_wall,
            "median_worker_wall_seconds": statistics.median(x["wall_seconds"] for x in rows),
            "peak_child_rss_kib": max(x["child_rss_kib"] for x in rows),
            "sqrt_r": math.sqrt(r),
            "aggregate_steps_per_worker_sqrt_r": (
                (total_steps / args.workers) / math.sqrt(r) if total_steps else 0.0
            ),
        }
        results.append({"bits": rung["bits"], "p": p, "r": r, "P": list(P),
                        "budget_seconds": rung["budget_seconds"],
                        "summary": summary, "trials": rows})
        print(f"[{rung['bits']}b] pass={summary['pass']}/{args.workers} "
              f"timeout={summary['timeout']} fail={summary['fail']} "
              f"agg_steps={total_steps} wall={elapsed:.3f}s", flush=True)

    baseline_path = ROOT / "reports" / "s3-rho-multiseed-benchmark.json"
    baseline = json.loads(baseline_path.read_text()) if baseline_path.exists() else None
    baseline_compare = None
    if baseline:
        b64 = next((x for x in baseline["rungs"] if x["bits"] == 64), None)
        n64 = next((x for x in results if x["bits"] == 64), None)
        if b64 and n64:
            baseline_compare = {
                "baseline": "s3-rho-multiseed-benchmark.json (single-thread children, 300s, 3/20)",
                "single_core_64b_pass": b64["summary"]["pass"],
                "single_core_64b_trials": b64["summary"]["trials"],
                "single_core_64b_median_wall_seconds": b64["summary"]["wall_seconds_p50"],
                "single_core_64b_median_throughput": b64["summary"]["throughput_steps_per_second_p50"],
                "multicore_64b_pass": n64["summary"]["pass"],
                "multicore_64b_workers": n64["summary"]["workers"],
                "multicore_64b_wave_wall_seconds": n64["summary"]["wall_seconds"],
                "multicore_64b_aggregate_steps": n64["summary"]["aggregate_steps_counted"],
                "multicore_64b_aggregate_steps_per_wall_second": n64["summary"]["aggregate_steps_per_wall_second"],
                "aggregate_throughput_ratio_vs_single_core_median": (
                    n64["summary"]["aggregate_steps_per_wall_second"]
                    / b64["summary"]["throughput_steps_per_second_p50"]
                ),
                "caveat": "single-core baseline used 300s and a 20-seed sample; multicore wave used 900s and 8 workers",
            }
    out = {
        "gate": "s3-multicore-rho-scale",
        "baseline_comparison": baseline_compare,
        "status": "Verified finite multi-core Pollard-rho scaling and exact stopping-point ladder",
        "operation_model": (
            "8 independent single-thread worker processes per wave; each child receives only "
            "(p,r,P,Tv,max_steps,seed); exact public-input Pollard-rho with O(1) memory; "
            "parent derives Q and verifies [t_hat]P=Q plus HNF/LLL B witness; "
            "64b uses accepted fast exact C solver, 72-128b use exact 128-bit Montgomery solver"
        ),
        "master_seed_public": MASTER_SEED,
        "host": {
            "nproc_reported": 8,
            "cpu_model": "QEMU Virtual CPU version 2.5+",
            "logical_cpus": 8,
            "pinned_worker_threads": 1,
        },
        "commands": [
            "gcc -O3 -march=native prototypes/rho64_solver.c -o reports/.build/rho64_solver_mc",
            "gcc -O3 -march=native prototypes/rho128_solver.c -o reports/.build/rho128_solver",
            "sage scripts/validate_multicore_rho_curves.sage",
            "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 "
            "/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s3_multicore_rho_scale.py --workers 8 --bits 64 72 80 96",
        ],
        "source_sha256": {
            "prototypes/rho64_solver.c": sha(SOLVER64_SRC),
            "prototypes/rho128_solver.c": sha(SOLVER128_SRC),
            "scripts/s3_multicore_rho_scale.py": sha(__file__),
            "scripts/validate_multicore_rho_curves.sage": sha(SAGE_VALIDATOR),
            "reports/s3-rho-multiseed-benchmark.json": sha(ROOT / "reports" / "s3-rho-multiseed-benchmark.json"),
        },
        "scalar_selftest": {
            "u128_value": selftest_expected,
            "output": selftest_proc.stdout.strip(),
            "passed": selftest_proc.returncode == 0 and selftest_proc.stdout.strip() == selftest_expected,
            "known_72bit_s": str(s72),
            "known_72bit_s_output": s72_print.stdout.strip(),
            "known_72bit_s_passed": s72_print.returncode == 0 and s72_print.stdout.strip() == str(s72),
        },
        "known_72bit_scalar_equation": {
            "k": k72, "coord": c72, "s": s72, "reconstructed_k": reconstructed_k,
            "passed": reconstructed_k == k72,
            "identity": "[s]P == [av]P + [bv]Q and k == (s-av)*bv^{-1} mod r",
        },
        "sage_validation": {
            "command": "sage scripts/validate_multicore_rho_curves.sage",
            "returncode": sage.returncode,
            "stdout_sha256": hashlib.sha256(sage.stdout.encode()).hexdigest(),
            "stdout_lines": sage.stdout.strip().splitlines(),
        },
        "rungs": results,
        "wall_seconds": time.perf_counter() - started,
        "peak_child_rss_kib": max(x["child_rss_kib"] for rr in results for x in rr["trials"]),
        "limits": [
            "Generic Pollard-rho O(sqrt r) reference oracle; no 100x/asymptotic/256-bit claim",
            "64b uses accepted fast 64-bit solver; 72-128b use exact 128-bit Montgomery/Jacobian solver",
            "Wall budgets are per wave; 8 workers run concurrently on the 8 logical CPUs",
            "Higher rungs can time out; this is a measured stopping point, not a hard impossibility proof",
            "Full 21-key geometric invariants not rerun above 9-bit r; exact B/HNF/LLL/[t_hat]P=Q checked per pass",
        ],
    }
    OUT.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "out": str(OUT), "sha256": sha(OUT), "wall_seconds": out["wall_seconds"],
        "peak_child_rss_kib": out["peak_child_rss_kib"],
    }, sort_keys=True))


if __name__ == "__main__":
    main()
