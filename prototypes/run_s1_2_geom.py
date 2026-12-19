"""Out-of-process zero-leakage runner for Gate S1.2 (small-prime exact gate)."""
from __future__ import annotations

import hashlib
import json
import os
import random
import resource
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PYTHON = "/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python"
SOLVER = ROOT / "prototypes" / "geom_e2e_full.py"
OUT = ROOT / "reports" / "s1_2_geom_receipt.json"

CURVES = [
    {"name": "p19_E3irr_r13", "p": 19, "A": 0, "B": 2, "P": (4, 3), "r": 13},
    {"name": "p31_E3irr_r37", "p": 31, "A": 3, "B": 11, "P": (2, 5), "r": 37},
    {"name": "p37_E3irr_r31", "p": 37, "A": 5, "B": 11, "P": (0, 14), "r": 31},
    {"name": "p61_E3rat_r7", "p": 61, "A": 0, "B": 5, "P": (14, 2), "r": 7},
    {"name": "p37_E3rat_r5", "p": 37, "A": 2, "B": 14, "P": (24, 14), "r": 5},
    {"name": "p43_E3rat_r5", "p": 43, "A": 3, "B": 13, "P": (15, 6), "r": 5},
    {"name": "p11_rdiv_pminus1_r5", "p": 11, "A": 1, "B": 7, "P": (7, 7), "r": 5},
]


def fp_add(p, A, X, Y):
    if X is None:
        return Y
    if Y is None:
        return X
    x, y = X
    x2, y2 = Y
    if x == x2:
        if (y + y2) % p == 0:
            return None
        m = (3 * x * x + A) * pow(2 * y, -1, p) % p
    else:
        m = (y2 - y) * pow(x2 - x, -1, p) % p
    z = (m * m - x - x2) % p
    return z, (m * (x - z) - y) % p


def fp_mul(p, A, k, P):
    out = None
    q = P
    while k:
        if k & 1:
            out = fp_add(p, A, out, q)
        q = fp_add(p, A, q, q)
        k >>= 1
    return out


def run_child(curve, Q, extra=()):
    cmd = [PYTHON, str(SOLVER), "--p", str(curve["p"]), "--A", str(curve["A"]),
           "--B", str(curve["B"]), "--P", str(curve["P"][0]), str(curve["P"][1]),
           "--Q", str(Q[0]), str(Q[1]), "--r", str(curve["r"]), *extra]
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               RAYON_NUM_THREADS="1", LEAN_NUM_THREADS="1")
    proc = subprocess.run(cmd, text=True, capture_output=True, env=env, timeout=60)
    if proc.returncode != 0:
        raise RuntimeError(f"child failed {proc.returncode}: {proc.stderr}")
    return json.loads(proc.stdout), cmd


def main():
    seed = int.from_bytes(os.urandom(16), "big")
    rng = random.Random(seed)
    trials = []
    started = time.perf_counter()
    max_child_rss = 0
    for curve in CURVES:
        for i in range(10):
            t = rng.randrange(1, curve["r"])
            Q = fp_mul(curve["p"], curve["A"], t, curve["P"])
            out, cmd = run_child(curve, Q)
            # Independent parent verification from public scalar and child result.
            parent_eq = fp_mul(curve["p"], curve["A"], out["t_hat"], curve["P"]) == Q if out.get("t_hat") is not None else False
            trial = {
                "curve": curve["name"], "trial": i, "p": curve["p"], "A": curve["A"],
                "B": curve["B"], "P": list(curve["P"]), "Q": list(Q), "r": curve["r"],
                "t": t, "parent_eq": parent_eq, **{k: out[k] for k in (
                    "zeros", "simple", "multi", "ratio_groups", "B_zero_ok", "norm_ok",
                    "shift_ok", "ratio_cols", "t_hat", "eq_ok", "ok", "ops", "wall_seconds",
                    "rank_To", "To_symmetric", "K_bad_pairs", "derivative_bad_pairs",
                    "derivative_pairs_checked", "etale_psi3_squarefree", "etale_x_roots_Fp2",
                    "etale_geometric_points", "etale_rational_points", "frame_y")},
            }
            trials.append(trial)
            if not (out["ok"] and out["eq_ok"]):
                print("TRIAL FAILURE", json.dumps(trial, sort_keys=True))
        # running peak RSS for children
        max_child_rss = max(max_child_rss, resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)

    # Negative mutation tests (deliberate errors must fail cleanly).
    c1 = CURVES[0]
    t1 = 7
    Q1 = fp_mul(c1["p"], c1["A"], t1, c1["P"])
    noniso_out, _ = run_child(c1, Q1, ("--negative-nonisotropic",))
    c2 = CURVES[2]
    t2 = 12
    Q2 = fp_mul(c2["p"], c2["A"], t2, c2["P"])
    mu_out, _ = run_child(c2, Q2, ("--negative-mu",))
    negative = {
        "nonisotropic": noniso_out,
        "corrupted_mu": mu_out,
        "both_fail_cleanly": (noniso_out["ok"] is False and mu_out["ok"] is False),
    }

    passed = sum(1 for x in trials if x["ok"] and x["eq_ok"] and x["parent_eq"] and x["B_zero_ok"] and x["norm_ok"]
                 and x["rank_To"] == 16 and x["To_symmetric"] and x["K_bad_pairs"] == 0
                 and x["derivative_bad_pairs"] == 0 and x["etale_psi3_squarefree"]
                 and x["etale_x_roots_Fp2"] == 4 and x["etale_geometric_points"] == 9)
    total = len(trials)
    receipt = {
        "gate": "S1.2",
        "status": "Verified" if passed == total and negative["both_fail_cleanly"] else "Supported, not verified",
        "solver": str(SOLVER.relative_to(ROOT)),
        "solver_sha256": hashlib.sha256(SOLVER.read_bytes()).hexdigest(),
        "runner_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "seed": seed,
        "python": sys.version,
        "operation_model": "exact Fp/Fp2 arithmetic; direct enumeration of 81 coordinate labels per trial",
        "parameters": {"curves": CURVES, "trials_per_curve": 10, "fresh_random_scalars": total},
        "passed": passed, "total": total,
        "negative_checks": negative,
        "peak_child_rss_kib": max_child_rss,
        "wall_seconds": time.perf_counter() - started,
        "trials": trials,
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(json.dumps({k: receipt[k] for k in ("status", "passed", "total", "seed", "peak_child_rss_kib", "wall_seconds")}, sort_keys=True))
    print("receipt_sha256", hashlib.sha256(OUT.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
