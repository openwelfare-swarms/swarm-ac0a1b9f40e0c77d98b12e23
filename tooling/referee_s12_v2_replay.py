#!/usr/bin/env python3
"""Independent clean-process replay against Gate S1.2 for ff696a1.

Parent generates fresh t outside the child.  The child receives only the public
tuple (p, A_E, B_E, P, Q, r) on its command line.  No candidate runner is used.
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

# Six candidate curves: 3 E[3]-irrational, 3 E[3]-rational.  None of the six
# satisfies r | (p-1); that missing Gate S1.2 matrix member is reported.
CURVES = [
    {"name": "p19_E3irr_r13", "p": 19, "A": 0, "B": 2, "P": (4, 3), "r": 13},
    {"name": "p31_E3irr_r37", "p": 31, "A": 3, "B": 11, "P": (2, 5), "r": 37},
    {"name": "p37_E3irr_r31", "p": 37, "A": 5, "B": 11, "P": (0, 14), "r": 31},
    {"name": "p61_E3rat_r7", "p": 61, "A": 0, "B": 5, "P": (14, 2), "r": 7},
    {"name": "p37_E3rat_r5", "p": 37, "A": 2, "B": 14, "P": (24, 14), "r": 5},
    {"name": "p43_E3rat_r5", "p": 43, "A": 3, "B": 13, "P": (15, 6), "r": 5},
    {"name": "p11_rdiv_pminus1_r5", "p": 11, "A": 1, "B": 7, "P": (7, 7), "r": 5},
]


def ec_add(P, Q, p, A):
    if P is None:
        return Q
    if Q is None:
        return P
    x, y = P
    u, v = Q
    if x == u:
        if (y + v) % p == 0:
            return None
        m = (3 * x * x + A) * pow(2 * y, -1, p) % p
    else:
        m = (v - y) * pow(u - x, -1, p) % p
    z = (m * m - x - u) % p
    return z, (m * (x - z) - y) % p


def ec_mul(k, P, p, A):
    out = None
    q = P
    while k:
        if k & 1:
            out = ec_add(out, q, p, A)
        q = ec_add(q, q, p, A)
        k >>= 1
    return out


def check_curve(c):
    p, A, B = c["p"], c["A"], c["B"]
    P, r = c["P"], c["r"]
    assert (4 * A**3 + 27 * B**2) % p != 0
    assert (P[1] ** 2 - (P[0] ** 3 + A * P[0] + B)) % p == 0
    assert ec_mul(r, P, p, A) is None
    assert all(ec_mul(k, P, p, A) is not None for k in range(1, r))


def run_child(python, solver, c, Q, extra=()):
    cmd = [python, str(solver),
           "--p", str(c["p"]), "--A", str(c["A"]), "--B", str(c["B"]),
           "--P", str(c["P"][0]), str(c["P"][1]),
           "--Q", str(Q[0]), str(Q[1]), "--r", str(c["r"]), *extra]
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               RAYON_NUM_THREADS="1", LEAN_NUM_THREADS="1")
    t0 = time.monotonic()
    proc = subprocess.run(cmd, text=True, capture_output=True, env=env, timeout=60)
    wall = time.monotonic() - t0
    if proc.returncode != 0:
        return {"returncode": proc.returncode, "stdout": proc.stdout,
                "stderr": proc.stderr, "wall_s": wall, "cmd": cmd}, wall
    return json.loads(proc.stdout), wall


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--python", default=PYTHON_DEFAULT)
    ap.add_argument("--solver", required=True)
    ap.add_argument("--seed", type=int, default=None)
    ap.add_argument("--trials", type=int, default=10)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    solver = Path(a.solver).resolve()
    for c in CURVES:
        check_curve(c)
    seed = a.seed
    if seed is None:
        seed = int.from_bytes(os.urandom(16), "big")
    rng = random.Random(seed)
    trials = []
    failures = []
    max_rss = 0
    started = time.monotonic()
    for curve in CURVES:
        for i in range(a.trials):
            t = rng.randrange(1, curve["r"])
            Q = ec_mul(t, curve["P"], curve["p"], curve["A"])
            out, child_wall = run_child(a.python, solver, curve, Q)
            if "returncode" in out:
                rec = {"curve": curve["name"], "trial": i, "t": t, "Q": list(Q),
                       "child_returncode": out["returncode"], "stderr": out["stderr"],
                       "cmd": out["cmd"], "child_wall_s": child_wall, "pass": False}
                failures.append(rec)
            else:
                t_hat = out.get("t_hat")
                parent_eq = (t_hat is not None and
                             ec_mul(t_hat, curve["P"], curve["p"], curve["A"]) == Q)
                checks = {
                    "ok": out.get("ok") is True,
                    "eq_ok": out.get("eq_ok") is True,
                    "parent_eq": parent_eq,
                    "t_hat_equals_t": t_hat == t,
                    "zeros_65": out.get("zeros") == 65,
                    "simple_32": out.get("simple") == 32,
                    "multi_33": out.get("multi") == 33,
                    "ratio_groups_4": out.get("ratio_groups") == 4,
                    "ratio_cols_4": out.get("ratio_cols") == 4,
                    "B_zero_ok": out.get("B_zero_ok") is True,
                    "norm_ok": out.get("norm_ok") is True,
                    "shift_ok_all": out.get("shift_ok") == [True, True, True],
                    "rank_To_16": out.get("rank_To") == 16,
                    "To_symmetric": out.get("To_symmetric") is True,
                    "K_bad_pairs_0": out.get("K_bad_pairs") == 0,
                    "derivative_bad_pairs_0": out.get("derivative_bad_pairs") == 0,
                    "derivative_pairs_checked_positive": (out.get("derivative_pairs_checked") or 0) > 0,
                    "etale_psi3_squarefree": out.get("etale_psi3_squarefree") is True,
                    "etale_x_roots_Fp2_4": out.get("etale_x_roots_Fp2") == 4,
                    "etale_geometric_points_9": out.get("etale_geometric_points") == 9,
                }
                rec = {"curve": curve["name"], "trial": i, "t": t,
                       "Q": list(Q), "child": out, "checks": checks,
                       "child_wall_s": child_wall, "pass": all(checks.values())}
                if not rec["pass"]:
                    failures.append(rec)
            trials.append(rec)
            max_rss = max(max_rss, resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)

    # Negative probes: ff696a1 returns forced ok=False for both deliberate flags.
    c0 = CURVES[0]
    t0 = 7
    q0 = ec_mul(t0, c0["P"], c0["p"], c0["A"])
    neg_noniso, _ = run_child(a.python, solver, c0, q0, ("--negative-nonisotropic",))
    c2 = CURVES[2]
    t2 = 12
    q2 = ec_mul(t2, c2["P"], c2["p"], c2["A"])
    neg_mu, _ = run_child(a.python, solver, c2, q2, ("--negative-mu",))
    total = len(trials)
    passed = sum(1 for x in trials if x["pass"])
    summary = {
        "seed": seed,
        "solver_path": str(solver),
        "solver_sha256": hashlib.sha256(solver.read_bytes()).hexdigest(),
        "trials": total,
        "passed": passed,
        "failed": total - passed,
        "failures_first": failures[:10],
        "negative_nonisotropic": neg_noniso,
        "negative_mu": neg_mu,
        "negative_both_fail_cleanly": (neg_noniso.get("ok") is False and
                                       neg_mu.get("ok") is False),
        "parent_peak_child_rss_kib": max_rss,
        "wall_s": time.monotonic() - started,
        "gate_invariants_checked": ["zeros/simple/multi/ratio groups", "B_zero_ok", "norm_ok", "shift_ok", "t_hat/parent_eq", "rank_To", "To_symmetric", "K_bad_pairs", "derivative_bad_pairs", "derivative_pairs_checked", "etale_psi3_squarefree", "etale_x_roots_Fp2", "etale_geometric_points"],
        "gate_invariants_missing_from_output": ["explicit periodic frame coherence c^\otimes / first derivative identity beyond K/derivative pair counts", "full geometric-factor constancy field beyond ratio_groups/ratio_cols"],
    }
    Path(a.out).write_text(json.dumps({"summary": summary, "trials": trials}, sort_keys=True) + "\n")
    print(json.dumps({k: summary[k] for k in ("seed", "trials", "passed", "failed",
                                             "parent_peak_child_rss_kib", "wall_s",
                                             "solver_sha256", "negative_both_fail_cleanly")}, sort_keys=True))


if __name__ == "__main__":
    main()
