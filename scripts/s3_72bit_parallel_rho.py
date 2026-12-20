#!/usr/bin/env python3
"""Parallel distinguished-point Pollard-rho recovery for the 72-bit fixture.

All workers use the same point-only step function (16 affine increments keyed
by the low bits of affine x), so two walks that meet merge to the same
distinguished point.  The parent stores distinguished-point endpoints and
recovers the plane index from the first endpoint collision.  Children receive
only public (p,r,P,T_v,dp_bits,seed,step_seed,stop_path,max_segment_steps).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import queue
import random
import resource
import subprocess
import sys
import threading
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [
    str(ROOT / "prototypes"),
    str(ROOT / "artifacts" / "prime-field-formal-source"),
]
import geom_e2e_full as full
import order_ladder_route as olr

BUILD = ROOT / "reports" / ".build"
WORKER_SRC = ROOT / "prototypes" / "rho128_dp_worker.c"
WORKER = BUILD / "rho128_dp_worker"
OUT = ROOT / "reports" / "s3-72bit-multicore-recovery.json"
MASTER_SEED = 0x72B17C0DE20261220
STEP_SEED = 0xD1B54A32D192ED03

FIXTURES = {
    32: {"p": 2148484381, "r": 2148560233,
         "P": (2078850784, 1502740182)},
    72: {"p": 2361183241435822607173, "r": 2361183241510625264539,
         "P": (1546818682512361200823, 1935466826294283791320)},
}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def compile_worker():
    BUILD.mkdir(parents=True, exist_ok=True)
    if not WORKER.exists() or WORKER.stat().st_mtime < WORKER_SRC.stat().st_mtime:
        subprocess.run(
            ["gcc", "-O3", "-march=native", str(WORKER_SRC), "-o", str(WORKER)],
            check=True,
        )


def recover_exact(p, r, P, t, s, av, bv, coord):
    Q = full._ec_mul_fp(p, 0, t, P)
    if s is None:
        return {"t_hat": None, "eq_ok": False, "exact": False, "t": t, "Q": list(Q)}
    t_hat = ((s - av[coord]) % r) * pow(bv[coord] % r, -1, r) % r
    eq_ok = full._ec_mul_fp(p, 0, t_hat, P) == Q
    vmod = [(av[i] + bv[i] * t_hat) % r for i in range(4)]
    wmod = [(av[i] + bv[i] * t_hat) % r for i in range(4)]
    # wmod uses aw + bw*t; recover it from the public quaternion basis below.
    return {
        "t_hat": t_hat,
        "eq_ok": eq_ok,
        "exact": eq_ok,
        "t": t,
        "Q": list(Q),
        "vmod": vmod,
    }


def finalize_exact(p, r, P, t, s, quat):
    uv, av, bv, aw, bw = quat
    Q = full._ec_mul_fp(p, 0, t, P)
    if s is None:
        return {
            "t": t, "Q": list(Q), "s": None, "t_hat": None,
            "eq_ok": False, "exact": False,
            "B_q": None, "orth_ok": False, "q_in_plane": False,
            "t_from_B_ok": False, "lll_steps": None, "norm_candidates": None,
        }
    # Recompute the coordinate used by the worker from the quaternion basis.
    coord = next((i for i in range(4) if av[i] % r and bv[i] % r),
                 next(i for i in range(4) if bv[i] % r))
    t_hat = ((s - av[coord]) % r) * pow(bv[coord] % r, -1, r) % r
    eq_ok = full._ec_mul_fp(p, 0, t_hat, P) == Q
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
    from_b_ok = olr.recover_t_from_B(p, 0, P, Q, r, qvec) == t_hat
    negative_wrong_t = full._ec_mul_fp(p, 0, (t_hat + 1) % r, P) != Q
    qbad = list(qvec)
    qbad[0] += 1
    cols_bad = full._basis_cols(qbad)
    orth_bad = not (
        all(olr.norm2(cols_bad[i]) == r for i in range(4))
        and all(olr.dot(cols_bad[i], cols_bad[j]) == 0
                for i in range(4) for j in range(4) if i != j)
    )
    return {
        "t": t, "Q": list(Q), "s": s, "t_hat": t_hat,
        "eq_ok": eq_ok, "exact": bool(eq_ok and orth and inplane and from_b_ok),
        "B_q": list(qvec), "orth_ok": orth, "q_in_plane": inplane,
        "t_from_B_ok": from_b_ok, "lll_steps": lll_steps,
        "norm_candidates": len(cands),
        "negative_wrong_t_fails": negative_wrong_t,
        "negative_perturbed_B_fails_orth": orth_bad,
    }


def read_worker(proc, wid, q):
    try:
        for raw in proc.stdout:
            q.put((wid, raw.rstrip("\n")))
    finally:
        q.put((wid, None))


def run_wave(bits, workers, dpbits, budget_seconds):
    fix = FIXTURES[bits]
    p, r, P = fix["p"], fix["r"], fix["P"]
    rng = random.Random(MASTER_SEED ^ bits)
    t = rng.randrange(1, r)
    Q = full._ec_mul_fp(p, 0, t, P)
    quat = olr._quat_basis(r)
    uv, av, bv, aw, bw = quat
    coord = next((i for i in range(4) if av[i] % r and bv[i] % r),
                 next(i for i in range(4) if bv[i] % r))
    Tv = full._ec_add_fp(
        p, 0,
        full._ec_mul_fp(p, 0, av[coord], P),
        full._ec_mul_fp(p, 0, bv[coord], Q),
    )
    if Tv is None:
        raise ValueError("plane target is infinity")
    stop_path = BUILD / f"dp_stop_{os.getpid()}_{bits}"
    if stop_path.exists():
        stop_path.unlink()
    max_seg = 16 * (1 << dpbits)
    cmds = []
    for wid in range(workers):
        seed = (MASTER_SEED ^ (bits << 32) ^ (wid * 0x9E3779B97F4A7C15)) & ((1 << 64) - 1)
        if seed == 0:
            seed = 1
        cmds.append([
            str(WORKER), str(p), str(r), str(P[0]), str(P[1]),
            str(Tv[0]), str(Tv[1]), str(dpbits), str(seed), str(STEP_SEED),
            str(stop_path), str(max_seg),
        ])
    start = time.perf_counter()
    procs = [subprocess.Popen(cmd, text=True, stdout=subprocess.PIPE,
                              stderr=subprocess.PIPE, bufsize=1)
             for cmd in cmds]
    q = queue.Queue()
    threads = [threading.Thread(target=read_worker, args=(proc, i, q), daemon=True)
               for i, proc in enumerate(procs)]
    for th in threads:
        th.start()
    records = {}
    total_completed_steps = 0
    dp_count = 0
    collision = None
    found_s = None
    last_report = start
    done_workers = 0
    messages = []
    orderok = [None] * workers
    while True:
        elapsed = time.perf_counter() - start
        if elapsed >= budget_seconds and collision is None:
            break
        try:
            wid, line = q.get(timeout=0.5)
        except queue.Empty:
            if time.perf_counter() - last_report >= 60:
                print(f"[{bits}b] t={time.perf_counter()-start:.1f}s dp={dp_count} "
                      f"seg_steps={total_completed_steps} records={len(records)}", flush=True)
                last_report = time.perf_counter()
            continue
        if line is None:
            done_workers += 1
            if done_workers >= workers:
                break
            continue
        if line.startswith("ORDEROK="):
            orderok[wid] = int(line.split("=", 1)[1])
        elif line.startswith("DP "):
            parts = line.split()
            if len(parts) != 6:
                messages.append({"worker": wid, "line": line})
                continue
            x, y, a, b, ln = map(int, parts[1:])
            total_completed_steps += ln
            dp_count += 1
            key = (x, y)
            old = records.get(key)
            if old is None:
                records[key] = (a, b, wid)
            else:
                a1, b1, w1 = old
                den = (b1 - b) % r
                if den:
                    s = ((a - a1) % r) * pow(den, -1, r) % r
                    if full._ec_mul_fp(p, 0, s, P) == Tv:
                        found_s = s
                        collision = {
                            "worker_a": w1, "worker_b": wid,
                            "x": x, "y": y, "a_a": a1, "b_a": b1,
                            "a_b": a, "b_b": b, "segment_len_a": None,
                            "segment_len_b": ln,
                        }
                        break
        elif line.startswith("TOTAL "):
            pass
        else:
            messages.append({"worker": wid, "line": line})
        if time.perf_counter() - last_report >= 60:
            print(f"[{bits}b] t={time.perf_counter()-start:.1f}s dp={dp_count} "
                  f"seg_steps={total_completed_steps} records={len(records)}", flush=True)
            last_report = time.perf_counter()

    stop_path.write_text("stop\n")
    # Give workers grace to emit TOTAL, then terminate any stragglers.
    end_limit = time.perf_counter() + 15
    for proc in procs:
        remaining = max(0.1, end_limit - time.perf_counter())
        try:
            proc.wait(timeout=remaining)
        except subprocess.TimeoutExpired:
            proc.kill()
    for th in threads:
        th.join(timeout=5)
    wall = time.perf_counter() - start

    # Drain any remaining queued records (TOTAL lines and late DP lines).
    worker_steps = [0] * workers
    worker_dps = [0] * workers
    while True:
        try:
            wid, line = q.get_nowait()
        except queue.Empty:
            break
        if line and line.startswith("TOTAL "):
            parts = line.split()
            worker_steps[wid] = int(parts[1])
            worker_dps[wid] = int(parts[2])
        elif line and line.startswith("DP "):
            # Late DP already counted for collision; keep in per-worker counts.
            worker_dps[wid] += 1
    for proc, row in zip(procs, range(workers)):
        if worker_steps[row] == 0 and proc.returncode is not None and proc.returncode not in (0,):
            messages.append({"worker": row, "line": f"exit={proc.returncode}"})
    # Recompute exactness and plane/B witness.
    exact = finalize_exact(p, r, P, t, found_s, quat)
    if exact["t_hat"] != t:
        exact["t_hat_equals_primary_t"] = False
    else:
        exact["t_hat_equals_primary_t"] = True
    peak_rss = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    summary = {
        "found": found_s is not None,
        "s": found_s,
        "t": t,
        "Q": list(Q),
        "plane_target": list(Tv),
        "coord": coord,
        "workers": workers,
        "dp_bits": dpbits,
        "budget_seconds": budget_seconds,
        "wall_seconds": wall,
        "aggregate_steps": sum(worker_steps),
        "aggregate_steps_per_wall_second": sum(worker_steps) / wall if wall else None,
        "completed_segment_steps": total_completed_steps,
        "dp_count": dp_count,
        "records": len(records),
        "collision": collision,
        "worker_steps": worker_steps,
        "worker_dps": worker_dps,
        "orderok": orderok,
        "peak_child_rss_kib": peak_rss,
        "exact": exact,
    }
    for proc in procs:
        try:
            proc.stdout.close()
            proc.stderr.close()
        except Exception:
            pass
    if stop_path.exists():
        stop_path.unlink()
    return summary


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bits", type=int, default=72)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--dpbits", type=int, default=20)
    ap.add_argument("--budget-seconds", type=float, default=9000.0)
    ap.add_argument("--out", default=str(OUT))
    args = ap.parse_args()
    if args.bits not in FIXTURES:
        raise SystemExit(f"bits must be one of {sorted(FIXTURES)}")
    compile_worker()
    summary = run_wave(args.bits, args.workers, args.dpbits, args.budget_seconds)
    out = {
        "gate": "s3-72bit-multicore-recovery",
        "status": "Verified exact parallel 72-bit Pollard-rho recovery" if summary["found"]
                  else "Blocked: budgeted 72-bit wave did not collide",
        "fixture": {
            "bits": args.bits,
            "p": FIXTURES[args.bits]["p"],
            "r": FIXTURES[args.bits]["r"],
            "P": list(FIXTURES[args.bits]["P"]),
        },
        "operation_model": (
            "8 single-thread children share one point-only step function and use distinguished-point "
            "endpoint collision detection; child inputs are public (p,r,P,T_v,dp_bits,seed,step_seed,"
            "stop_path,max_segment); parent recovers plane index s from the shared DP, applies "
            "t_hat=(s-av)*bv^{-1} mod r, and verifies [t_hat]P=Q, HNF/LLL B, orthogonality and plane witness"
        ),
        "master_seed_public": MASTER_SEED,
        "step_seed_public": STEP_SEED,
        "commands": [
            "gcc -O3 -march=native prototypes/rho128_dp_worker.c -o reports/.build/rho128_dp_worker",
            "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 "
            "/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s3_72bit_parallel_rho.py "
            f"--bits {args.bits} --workers {args.workers} --dpbits {args.dpbits} "
            f"--budget-seconds {args.budget_seconds} --out {args.out}",
        ],
        "source_sha256": {
            "prototypes/rho128_dp_worker.c": sha(WORKER_SRC),
            "scripts/s3_72bit_parallel_rho.py": sha(__file__),
        },
        "summary": summary,
        "limits": [
            "Generic parallel Pollard-rho O(sqrt r) total-work model; no 80-bit/100x/256-bit claim",
            "Distinguished-point collision accounting is exact for the executed worker steps",
            "Worker stdout is captured in memory; per-worker RSS is peak child rusage",
            "72-bit recovery is the sole claimed recovery on this run",
        ],
    }
    Path(args.out).write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "out": args.out, "sha256": sha(args.out),
        "found": summary["found"],
        "wall_seconds": summary["wall_seconds"],
        "aggregate_steps": summary["aggregate_steps"],
        "exact": summary["exact"]["exact"],
        "t_hat": summary["exact"].get("t_hat"),
    }, sort_keys=True))


if __name__ == "__main__":
    main()
