#!/usr/bin/env python3
"""Independent fresh-scalar replay for the s3-bit-baseline result card.

The parent chooses t and computes Q=[t]P outside the child.  Each child gets
only the public tuple (p,A,B,P,Q,r) on its command line and must emit exact
recovery and invariant checks.  No candidate runner is used.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import random
import resource
import subprocess
import sys
import time
from pathlib import Path

PYTHON_DEFAULT = "/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python"

# The two largest verified r/p instances in the accepted S1.2 matrix.
CURVES = [
    {"name": "p31_E3irr_r37", "p": 31, "A": 3, "B": 11, "P": (2, 5), "r": 37},
    {"name": "p37_E3irr_r31", "p": 37, "A": 5, "B": 11, "P": (0, 14), "r": 31},
]


def ec_add(p: int, A: int, X, Y):
    if X is None:
        return Y
    if Y is None:
        return X
    x, y = X
    u, v = Y
    if x == u:
        if (y + v) % p == 0:
            return None
        m = (3 * x * x + A) * pow(2 * y, -1, p) % p
    else:
        m = (v - y) * pow(u - x, -1, p) % p
    z = (m * m - x - u) % p
    return z, (m * (x - z) - y) % p


def ec_mul(p: int, A: int, k: int, X):
    out = None
    q = X
    while k:
        if k & 1:
            out = ec_add(p, A, out, q)
        q = ec_add(p, A, q, q)
        k >>= 1
    return out


def run_child(python: str, solver: Path, curve: dict, Q):
    cmd = [
        python, str(solver), "--p", str(curve["p"]), "--A", str(curve["A"]),
        "--B", str(curve["B"]), "--P", str(curve["P"][0]), str(curve["P"][1]),
        "--Q", str(Q[0]), str(Q[1]), "--r", str(curve["r"]),
    ]
    env = dict(
        os.environ,
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        RAYON_NUM_THREADS="1",
        LEAN_NUM_THREADS="1",
    )
    t0 = time.perf_counter()
    proc = subprocess.run(cmd, text=True, capture_output=True, env=env, timeout=60)
    wall = time.perf_counter() - t0
    return proc, wall, cmd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--python", default=PYTHON_DEFAULT)
    ap.add_argument("--solver", default="prototypes/geom_e2e_full.py")
    ap.add_argument("--trials-per-curve", type=int, default=5)
    ap.add_argument("--seed", type=int, default=None)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    solver = Path(args.solver).resolve()
    if not solver.exists():
        raise SystemExit(f"solver not found: {solver}")
    seed = args.seed
    if seed is None:
        seed = int.from_bytes(os.urandom(16), "big")
    rng = random.Random(seed)
    trials, failures = [], []
    for curve in CURVES:
        for i in range(args.trials_per_curve):
            t = rng.randrange(1, curve["r"])
            Q = ec_mul(curve["p"], curve["A"], t, curve["P"])
            proc, wall, cmd = run_child(args.python, solver, curve, Q)
            if proc.returncode != 0:
                rec = {
                    "curve": curve["name"], "trial": i, "t": t,
                    "returncode": proc.returncode, "stderr": proc.stderr,
                    "wall_s": wall, "cmd": cmd, "pass": False,
                }
                failures.append(rec)
                continue
            out = json.loads(proc.stdout)
            t_hat = out.get("t_hat")
            parent_eq = t_hat is not None and ec_mul(curve["p"], curve["A"], t_hat, curve["P"]) == Q
            rec = {
                "curve": curve["name"],
                "trial": i,
                "t": t,
                "Q": list(Q),
                "child_input": {
                    "p": curve["p"], "A": curve["A"], "B": curve["B"],
                    "P": list(curve["P"]), "Q": list(Q), "r": curve["r"],
                },
                "cmd": cmd,
                "t_hat": t_hat,
                "parent_eq": parent_eq,
                "eq_ok": out.get("eq_ok"),
                "ok": out.get("ok"),
                "rank_To": out.get("rank_To"),
                "K_bad_pairs": out.get("K_bad_pairs"),
                "derivative_bad_pairs": out.get("derivative_bad_pairs"),
                "derivative_pairs_checked": out.get("derivative_pairs_checked"),
                "zeros": out.get("zeros"),
                "simple": out.get("simple"),
                "multi": out.get("multi"),
                "ratio_groups": out.get("ratio_groups"),
                "shift_ok": out.get("shift_ok"),
                "etale_psi3_squarefree": out.get("etale_psi3_squarefree"),
                "etale_x_roots_Fp2": out.get("etale_x_roots_Fp2"),
                "etale_geometric_points": out.get("etale_geometric_points"),
                "wall_s": wall,
            }
            rec["pass"] = bool(
                out.get("ok") and out.get("eq_ok") and parent_eq and t_hat == t
                and rec["rank_To"] == 16 and rec["K_bad_pairs"] == 0
                and rec["derivative_bad_pairs"] == 0
            )
            trials.append(rec)
            if not rec["pass"]:
                failures.append(rec)
    result = {
        "gate": "s3-bit-baseline",
        "seed": seed,
        "solver": str(solver),
        "solver_sha256": hashlib.sha256(solver.read_bytes()).hexdigest(),
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "curves": CURVES,
        "trials_per_curve": args.trials_per_curve,
        "total": len(trials),
        "passed": sum(1 for x in trials if x["pass"]),
        "failures": failures,
        "trials": trials,
        "peak_child_rss_kib": resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
    }
    text = json.dumps(result, indent=2, sort_keys=True)
    if args.out:
        Path(args.out).write_text(text + "\n")
    print(text)
    if failures:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
