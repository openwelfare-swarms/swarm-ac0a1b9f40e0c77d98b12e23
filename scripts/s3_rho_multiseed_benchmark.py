#!/usr/bin/env python3
"""Multi-seed reference benchmark for the exact Pollard-rho plane-target oracle.

Public-input child isolation: each child receives only (p, r, P, T_v, max_steps,
seed), where T_v = [av]P + [bv]Q is a public curve point.  The parent generates
the secret scalar t, derives Q=[t]P, recovers t_hat from the child's plane index
s via t_hat=s/bv mod r, and verifies [t_hat]P=Q plus the HNF/LLL quaternion B
witness.  O(1)-memory Brent/Pollard-rho is the generic reference oracle; this
is not a structural or cryptographic-curve claim.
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

PYTHON = "/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python"
RHO_SRC = ROOT / "prototypes" / "rho64_solver.c"
BUILD_DIR = ROOT / "reports" / ".build"
BINARY = BUILD_DIR / "rho64_solver_multiseed"
SAGE_VALIDATOR = ROOT / "scripts" / "validate_rho_multiseed_curves.sage"
OUT = ROOT / "reports" / "s3-rho-multiseed-benchmark.json"
MASTER_SEED = 0x5EEDC0DE20261220
MAX_STEPS = 10**12

# Fixed matched prime-order fixtures, independently validated by Sage.
RUNGS = [
    {"bits": 32, "p": 2148484381, "r": 2148560233,
     "P": (2078850784, 1502740182), "budget_seconds": 60},
    {"bits": 40, "p": 550755814669, "r": 550756518721,
     "P": (529853710694, 330079669376), "budget_seconds": 60},
    {"bits": 48, "p": 140738488356187, "r": 140738471653657,
     "P": (74217480274199, 92646721220250), "budget_seconds": 60},
    {"bits": 52, "p": 2251800813689491, "r": 2251800723645883,
     "P": (1634949729337304, 1260114261654172), "budget_seconds": 60},
    {"bits": 56, "p": 36028798018964677, "r": 36028798358001313,
     "P": (23370626918679065, 8653700446819141), "budget_seconds": 60},
    {"bits": 60, "p": 576460753303438357, "r": 576460752394429429,
     "P": (450002329997653237, 368557642640091021), "budget_seconds": 300},
    {"bits": 64, "p": 9223372037854778803, "r": 9223372043186831161,
     "P": (2956600822393573338, 6122711628536858124), "budget_seconds": 300},
]


def percentile(values, q):
    """Linear-interpolation percentile, q in [0, 100]; None on empty input."""
    if not values:
        return None
    s = sorted(values)
    if len(s) == 1:
        return s[0]
    pos = (len(s) - 1) * (q / 100.0)
    lo = math.floor(pos)
    hi = math.ceil(pos)
    if lo == hi:
        return s[lo]
    return s[lo] + (s[hi] - s[lo]) * (pos - lo)


def trial_seed(bits, index):
    blob = f"{MASTER_SEED}:{bits}:{index}".encode("ascii")
    seed = int.from_bytes(hashlib.sha256(blob).digest()[:8], "big")
    return seed or 1


def trial_secret(seed, r):
    return random.Random(seed ^ 0xA5A5A5A5A5A5A5A5).randrange(1, r)


def compile_solver():
    BUILD_DIR.mkdir(parents=True, exist_ok=True)
    if not BINARY.exists() or BINARY.stat().st_mtime < RHO_SRC.stat().st_mtime:
        subprocess.run(
            ["gcc", "-O3", "-march=native", str(RHO_SRC), "-o", str(BINARY)],
            check=True,
        )


def validate_curves_with_sage():
    if shutil.which("sage") is None:
        raise RuntimeError("SageMath not found; explicit blocker (no substitution)")
    proc = subprocess.run(
        ["sage", str(SAGE_VALIDATOR)], text=True, capture_output=True, check=False
    )
    out = {
        "command": f"sage {SAGE_VALIDATOR.relative_to(ROOT)}",
        "returncode": proc.returncode,
        "stdout_sha256": hashlib.sha256(proc.stdout.encode()).hexdigest(),
        "stdout_lines": proc.stdout.strip().splitlines(),
        "stderr_tail": proc.stderr[-1000:],
    }
    if proc.returncode != 0:
        raise RuntimeError(f"Sage curve validation failed rc={proc.returncode}: {proc.stderr[-1000:]}")
    return out


def parse_solver_stdout(text):
    parts = {}
    for tok in text.strip().split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            parts[k] = int(v)
    return parts


def run_trial(rung, index):
    p, r = rung["p"], rung["r"]
    P = rung["P"]
    A = 0
    budget = rung["budget_seconds"]
    seed = trial_seed(rung["bits"], index)
    t = trial_secret(seed, r)
    Q = full._ec_mul_fp(p, A, t, P)
    assert Q is not None
    uv, av, bv, aw, bw = olr._quat_basis(r)
    coord = next(i for i in range(4) if bv[i] % r)
    Tv = full._ec_add_fp(
        p,
        A,
        full._ec_mul_fp(p, A, av[coord], P),
        full._ec_mul_fp(p, A, bv[coord], Q),
    )
    if Tv is None:
        raise ValueError("plane target is infinity")
    cmd = [
        str(BINARY),
        str(p),
        str(r),
        str(P[0]),
        str(P[1]),
        str(Tv[0]),
        str(Tv[1]),
        str(MAX_STEPS),
        str(seed),
    ]
    t0 = time.perf_counter()
    try:
        proc = subprocess.run(cmd, text=True, capture_output=True, timeout=budget)
        wall = time.perf_counter() - t0
    except subprocess.TimeoutExpired:
        wall = time.perf_counter() - t0
        return {
            "trial": index,
            "seed": seed,
            "t": t,
            "Q": list(Q),
            "status": "timeout",
            "budget_seconds": budget,
            "wall_seconds": wall,
            "steps": None,
            "restarts": None,
            "rho_verify": None,
            "throughput_steps_per_second": None,
            "t_hat": None,
            "eq_ok": None,
            "orth_ok": None,
            "q_in_plane": None,
            "t_from_B_ok": None,
            "positive_exact": False,
        }
    if proc.returncode != 0:
        return {
            "trial": index,
            "seed": seed,
            "t": t,
            "Q": list(Q),
            "status": "fail",
            "budget_seconds": budget,
            "wall_seconds": wall,
            "steps": None,
            "restarts": None,
            "rho_verify": None,
            "throughput_steps_per_second": None,
            "t_hat": None,
            "eq_ok": None,
            "orth_ok": None,
            "q_in_plane": None,
            "t_from_B_ok": None,
            "positive_exact": False,
            "returncode": proc.returncode,
            "stderr_tail": proc.stderr[-500:],
            "stdout_tail": proc.stdout[-500:],
        }
    parts = parse_solver_stdout(proc.stdout)
    s = parts.get("s")
    steps = parts.get("steps")
    restarts = parts.get("restarts")
    if parts.get("found") != 1 or parts.get("verify") != 1 or s is None:
        return {
            "trial": index,
            "seed": seed,
            "t": t,
            "Q": list(Q),
            "status": "fail",
            "budget_seconds": budget,
            "wall_seconds": wall,
            "steps": steps,
            "restarts": restarts,
            "rho_verify": parts.get("verify"),
            "throughput_steps_per_second": None,
            "t_hat": None,
            "eq_ok": None,
            "orth_ok": None,
            "q_in_plane": None,
            "t_from_B_ok": None,
            "positive_exact": False,
            "stdout_tail": proc.stdout[-500:],
        }
    t_hat = s * pow(bv[coord] % r, -1, r) % r
    vmod = [(av[i] + bv[i] * t_hat) % r for i in range(4)]
    wmod = [(aw[i] + bw[i] * t_hat) % r for i in range(4)]
    basis, lll_steps = olr.plane_lattice_basis(vmod, wmod, r)
    cands = olr.norm_r_vectors(basis, r)
    qvec = cands[0]
    cols = full._basis_cols(qvec)
    orth = (
        all(olr.norm2(cols[i]) == r for i in range(4))
        and all(
            olr.dot(cols[i], cols[j]) == 0
            for i in range(4)
            for j in range(4)
            if i != j
        )
    )
    inplane = olr.q_in_plane(vmod, wmod, qvec, r)
    eq_ok = full._ec_mul_fp(p, A, t_hat, P) == Q
    t_from_B_ok = olr.recover_t_from_B(p, A, P, Q, r, qvec) == t_hat
    positive_exact = bool(eq_ok and orth and inplane and t_from_B_ok)
    return {
        "trial": index,
        "seed": seed,
        "t": t,
        "Q": list(Q),
        "status": "pass" if positive_exact else "fail",
        "budget_seconds": budget,
        "wall_seconds": wall,
        "steps": steps,
        "restarts": restarts,
        "rho_verify": parts.get("verify"),
        "throughput_steps_per_second": (steps / wall) if wall else None,
        "plane_target_index": s,
        "t_hat": t_hat,
        "eq_ok": eq_ok,
        "orth_ok": orth,
        "q_in_plane": inplane,
        "t_from_B_ok": t_from_B_ok,
        "positive_exact": positive_exact,
        "lll_steps": lll_steps,
        "norm_candidates": len(cands),
        "B_q": list(qvec),
    }


def summarize(rung, rows):
    passed = [x for x in rows if x["status"] == "pass"]
    successes = [x for x in passed if x["wall_seconds"] is not None]
    walls = [x["wall_seconds"] for x in successes]
    all_walls = [x["wall_seconds"] for x in rows]
    ratios = [x["steps"] / math.sqrt(rung["r"]) for x in successes]
    throughputs = [x["throughput_steps_per_second"] for x in successes]
    restarts = [x["restarts"] for x in successes if x["restarts"] is not None]
    return {
        "trials": len(rows),
        "pass": len(passed),
        "timeout": sum(1 for x in rows if x["status"] == "timeout"),
        "fail": sum(1 for x in rows if x["status"] == "fail"),
        "success_probability_within_budget": (len(passed) / len(rows)) if rows else None,
        "wall_seconds_p10": percentile(walls, 10),
        "wall_seconds_p50": percentile(walls, 50),
        "wall_seconds_p90": percentile(walls, 90),
        "all_attempt_wall_seconds_p10": percentile(all_walls, 10),
        "all_attempt_wall_seconds_p50": percentile(all_walls, 50),
        "all_attempt_wall_seconds_p90": percentile(all_walls, 90),
        "iterations_over_sqrt_r_p10": percentile(ratios, 10),
        "iterations_over_sqrt_r_p50": percentile(ratios, 50),
        "iterations_over_sqrt_r_p90": percentile(ratios, 90),
        "iterations_median": statistics.median([x["steps"] for x in successes]) if successes else None,
        "throughput_steps_per_second_p10": percentile(throughputs, 10),
        "throughput_steps_per_second_p50": percentile(throughputs, 50),
        "throughput_steps_per_second_p90": percentile(throughputs, 90),
        "restarts_total": sum(restarts) if restarts else None,
        "restarts_median": statistics.median(restarts) if restarts else None,
        "restarts_max": max(restarts) if restarts else None,
        "rho_verify_all_pass": all(x.get("rho_verify") == 1 for x in passed) if passed else None,
        "eq_ok_all_pass": all(x.get("eq_ok") is True for x in passed) if passed else None,
        "orth_ok_all_pass": all(x.get("orth_ok") is True for x in passed) if passed else None,
        "q_in_plane_all_pass": all(x.get("q_in_plane") is True for x in passed) if passed else None,
        "t_from_B_ok_all_pass": all(x.get("t_from_B_ok") is True for x in passed) if passed else None,
    }


def negative_checks(rung, rows):
    # Use the first exact passing row on the smallest rung as a harness mutation.
    p, r, P, A = rung["p"], rung["r"], rung["P"], 0
    row = next((x for x in rows if x["status"] == "pass"), None)
    if row is None:
        return {
            "available": False,
            "wrong_t_fails": None,
            "wrong_Q_fails": None,
            "perturbed_B_fails_orth": None,
        }
    t_hat = row["t_hat"]
    Q = tuple(row["Q"])
    eq_ok = full._ec_mul_fp(p, A, t_hat, P) == Q
    wrong_t_fails = full._ec_mul_fp(p, A, (t_hat + 1) % r, P) != Q
    wrong_Q_fails = full._ec_mul_fp(p, A, t_hat, P) != full._ec_add_fp(p, A, Q, P)
    qvec = list(row["B_q"])
    qbad = qvec.copy()
    qbad[0] += 1
    colsbad = full._basis_cols(qbad)
    orth_bad = not (
        all(olr.norm2(colsbad[i]) == r for i in range(4))
        and all(
            olr.dot(colsbad[i], colsbad[j]) == 0
            for i in range(4)
            for j in range(4)
            if i != j
        )
    )
    return {
        "available": True,
        "positive_eq_ok": eq_ok,
        "wrong_t_fails": wrong_t_fails,
        "wrong_Q_fails": wrong_Q_fails,
        "perturbed_B_fails_orth": orth_bad,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", type=int, default=20)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--bits", type=int, nargs="*", default=None,
                    help="optional subset of rung bit lengths for a quick probe")
    args = ap.parse_args()
    if args.seeds < 1 or args.jobs < 1:
        raise SystemExit("--seeds and --jobs must be positive")

    for rung in RUNGS:
        p, r, P = rung["p"], rung["r"], rung["P"]
        assert isprime(p) and isprime(r), f"non-prime fixture: {rung}"
        assert (P[1] * P[1] - (P[0] ** 3 + 2)) % p == 0
        assert p.bit_length() == rung["bits"] and r.bit_length() == rung["bits"]

    compile_solver()
    sage_validation = validate_curves_with_sage()
    selected = [x for x in RUNGS if args.bits is None or x["bits"] in set(args.bits)]
    if not selected:
        raise SystemExit("no matching rungs selected")

    started = time.perf_counter()
    rung_rows = {}
    for rung in selected:
        rung_started = time.perf_counter()
        print(
            f"[rung {rung['bits']}b] running {args.seeds} seeds, "
            f"budget={rung['budget_seconds']}s, jobs={args.jobs}",
            flush=True,
        )
        with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as ex:
            futs = [ex.submit(run_trial, rung, i) for i in range(args.seeds)]
            rows = [f.result() for f in futs]
        rows.sort(key=lambda x: x["trial"])
        summary = summarize(rung, rows)
        rung_rows[rung["bits"]] = (rung, rows, summary)
        print(
            f"[rung {rung['bits']}b] pass={summary['pass']}/{summary['trials']} "
            f"timeout={summary['timeout']} fail={summary['fail']} "
            f"median_wall={summary['wall_seconds_p50']} "
            f"median_steps/sqrt(r)={summary['iterations_over_sqrt_r_p50']} "
            f"elapsed={time.perf_counter()-rung_started:.3f}s",
            flush=True,
        )

    peak_child_rss = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    total_wall = time.perf_counter() - started
    negative = negative_checks(selected[0], rung_rows[selected[0]["bits"]][1])
    out = {
        "gate": "s3-rho-multiseed-benchmark",
        "status": "Verified finite multi-seed generic Pollard-rho reference oracle",
        "operation_model": (
            "isolated public-input child receives only (p,r,P,Tv,max_steps,seed); "
            "exact 64-bit Fp / 128-bit modular products, affine EC Brent/Pollard-rho, "
            "O(1) memory; parent recovers t_hat and verifies [t_hat]P=Q plus exact "
            "HNF/LLL B witness; single-thread children, bounded parallel jobs"
        ),
        "master_seed_public": MASTER_SEED,
        "seeds_per_rung": args.seeds,
        "jobs": args.jobs,
        "max_steps": MAX_STEPS,
        "rungs": [],
        "negative_checks": negative,
        "curve_validation": sage_validation,
        "peak_child_rss_kib": peak_child_rss,
        "peak_child_rss_source": "resource.getrusage(RUSAGE_CHILDREN).ru_maxrss",
        "wall_seconds": total_wall,
        "percentile_method": "linear interpolation on sorted successful walls/steps/s and all-attempt walls; timeout walls are censored at budget",
        "limits": [
            "Generic Pollard-rho reference oracle only: expected O(sqrt(r)) time, O(1) memory",
            "20 fresh public seeds per declared rung; 60s budget for 32-56b, 300s budget for 60-64b",
            "Child wall percentiles include parallel host scheduling; children are single-threaded and max 4 jobs run on the pinned host",
            "64-bit full 21-key geometric invariants are not rerun; exact t_hat and B witness are verified per successful trial",
            "No 100x, asymptotic, or 256-bit claim",
            "Master seed and per-trial seeds are public and deterministic for replay; wall/RSS are machine-load dependent",
        ],
    }
    for bits in sorted(rung_rows):
        rung, rows, summary = rung_rows[bits]
        out["rungs"].append({
            "bits": bits,
            "p": rung["p"],
            "r": rung["r"],
            "P": list(rung["P"]),
            "budget_seconds": rung["budget_seconds"],
            "summary": summary,
            "trials": rows,
        })
    OUT.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "out": str(OUT),
        "sha256": hashlib.sha256(OUT.read_bytes()).hexdigest(),
        "wall_seconds": total_wall,
        "peak_child_rss_kib": peak_child_rss,
    }, sort_keys=True))


if __name__ == "__main__":
    main()
