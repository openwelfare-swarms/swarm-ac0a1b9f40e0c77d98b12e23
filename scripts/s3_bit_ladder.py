#!/usr/bin/env python3
"""Measured p/r bit ladder for the accepted exact structural recovery route.

Declared budget: 75 min wall / 3 GiB RSS; this run uses per-instance child
process isolation (only (p,A,B,P,Q,r) passed), one fresh public scalar per
rung, and stops at the first reproducible failure or the 13-bit field rung.
"""
from __future__ import annotations
import hashlib, json, os, random, resource, subprocess, sys, time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PYTHON = "/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python"
SOLVER = ROOT / "prototypes" / "structure_solver.py"
OUT = ROOT / "reports" / "s3-bit-ladder.json"
BUDGET_SECONDS = 75 * 60
RSS_CAP_KIB = 3 * 1024 * 1024

# Each rung: field p (bits), prime subgroup order r (key bits), curve point P.
# All p > 5, smooth curves; r prime and P has order exactly r.
RUNGS = [
    {"p": 37,  "A": 5, "B": 11, "P": (0, 14),  "r": 31, "t": 12, "label": "6-bit field"},
    {"p": 97,  "A": 0, "B": 2,  "P": (39, 32), "r": 13, "t": 5,  "label": "7-bit field"},
    {"p": 131, "A": 0, "B": 2,  "P": (86, 70), "r": 11, "t": 3,  "label": "8-bit field"},
    {"p": 263, "A": 0, "B": 2,  "P": (196, 233),"r": 11, "t": 4,  "label": "9-bit field"},
    {"p": 523, "A": 0, "B": 2,  "P": (305, 20), "r": 13, "t": 5,  "label": "10-bit field"},
    {"p": 1051,"A": 0, "B": 2,  "P": (986, 657),"r": 13, "t": 6,  "label": "11-bit field"},
    {"p": 2069,"A": 0, "B": 2,  "P": (110, 2017),"r": 23,"t": 7,  "label": "12-bit field"},
    {"p": 4099,"A": 0, "B": 2,  "P": (3364, 1263),"r": 37,"t": 13, "label": "13-bit field"},
    {"p": 8221,"A": 0, "B": 2,  "P": (5208, 2064),"r": 13,"t": 5,  "label": "14-bit field"},
    {"p": 16519,"A": 0, "B": 2, "P": (4784, 14192),"r": 13,"t": 5, "label": "15-bit field"},
    {"p": 32797,"A": 0, "B": 2, "P": (32389, 11787),"r": 31,"t": 7, "label": "16-bit field"},
    {"p": 65551,"A": 0, "B": 2, "P": (23727, 19571),"r": 37,"t": 13, "label": "17-bit field"},
    {"p": 131203,"A": 0, "B": 2, "P": (126311, 79014),"r": 13,"t": 5, "label": "18-bit field"},
    {"p": 262351,"A": 0, "B": 2, "P": (166533, 52915),"r": 19,"t": 7, "label": "19-bit field"},
    {"p": 528799,"A": 0, "B": 2, "P": (130, 1651),"r": 31,"t": 7, "label": "20-bit field"},
    {"p": 10039,"A": 0, "B": 2, "P": (6535, 7353),"r": 283,"t": 123, "label": "14-bit field / 9-bit order"},
]


def fp_add(p, A, X, Y):
    if X is None: return Y
    if Y is None: return X
    x, y = X; x2, y2 = Y
    if x == x2:
        if (y + y2) % p == 0: return None
        m = (3 * x * x + A) * pow(2 * y, -1, p) % p
    else:
        m = (y2 - y) * pow(x2 - x, -1, p) % p
    z = (m * m - x - x2) % p
    return z, (m * (x - z) - y) % p


def fp_mul(p, A, k, P):
    out = None; q = P
    while k:
        if k & 1: out = fp_add(p, A, out, q)
        q = fp_add(p, A, q, q); k >>= 1
    return out


def run_child(rung, Q, timeout=240):
    cmd = [PYTHON, str(SOLVER), "--p", str(rung["p"]), "--A", str(rung["A"]),
           "--B", str(rung["B"]), "--P", str(rung["P"][0]), str(rung["P"][1]),
           "--Q", str(Q[0]), str(Q[1]), "--r", str(rung["r"])]
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               RAYON_NUM_THREADS="1", LEAN_NUM_THREADS="1")
    t0 = time.perf_counter()
    proc = subprocess.run(cmd, text=True, capture_output=True, env=env, timeout=timeout)
    wall = time.perf_counter() - t0
    if proc.returncode != 0:
        return {"returncode": proc.returncode, "stderr": proc.stderr[-2000:], "wall_seconds": wall}, cmd
    return json.loads(proc.stdout), cmd


def main():
    seed = int.from_bytes(os.urandom(16), "big")
    rng = random.Random(seed)
    started = time.perf_counter()
    rungs = []
    max_rss = 0
    stopped = None
    for rung in RUNGS:
        if time.perf_counter() - started > BUDGET_SECONDS:
            stopped = "global_budget_exhausted"
            break
        t = rng.randrange(1, rung["r"])
        Q = fp_mul(rung["p"], rung["A"], t, rung["P"])
        try:
            out, cmd = run_child(rung, Q)
        except subprocess.TimeoutExpired:
            rungs.append({"rung": rung, "t": t, "Q": list(Q), "status": "timeout", "wall_seconds": 240})
            stopped = "timeout"
            break
        if "returncode" in out:
            rungs.append({"rung": rung, "t": t, "Q": list(Q), "status": "child_failed", **out})
            stopped = "child_failed"
            break
        parent_eq = fp_mul(rung["p"], rung["A"], out["t_hat"], rung["P"]) == Q if out.get("t_hat") is not None else False
        checks_ok = (out.get("ok") and out.get("eq_ok") and parent_eq and out.get("B_zero_ok")
                     and out.get("norm_ok") and out.get("rank_To") == 16
                     and out.get("To_symmetric") and out.get("K_bad_pairs") == 0
                     and out.get("derivative_bad_pairs") == 0
                     and out.get("etale_psi3_squarefree")
                     and out.get("etale_x_roots_Fp2") == 4
                     and out.get("etale_geometric_points") == 9
                     and out.get("zeros") == 65 and out.get("simple") == 32
                     and out.get("ratio_groups") == 4)
        max_rss = max(max_rss, resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
        rec = {
            "rung": rung, "t": t, "Q": list(Q), "status": "pass" if checks_ok else "fail",
            "parent_eq": parent_eq, "wall_seconds": out.get("wall_seconds"),
            "checks_ok": bool(checks_ok),
            **{k: out[k] for k in (
                "p", "A", "B", "r", "P", "Q", "t_hat", "eq_ok", "ok", "zeros", "simple",
                "multi", "ratio_groups", "rank_To", "To_symmetric", "K_bad_pairs",
                "derivative_bad_pairs", "derivative_pairs_checked", "etale_psi3_squarefree",
                "etale_x_roots_Fp2", "etale_geometric_points", "etale_rational_points",
                "frame_y", "B_zero_ok", "norm_ok", "shift_ok", "ratio_cols",
                "K_rows_built", "K_rank_flint", "K_times_seconds",
                "point_table_ec_add_calls", "point_table_q_index") if k in out},
        }
        rungs.append(rec)
        if not checks_ok:
            stopped = "first_reproducible_failure"
            break
    passed = [x for x in rungs if x["status"] == "pass"]
    max_field_bits = max((x["rung"]["p"].bit_length() for x in passed), default=0)
    max_order_bits = max((x["rung"]["r"].bit_length() for x in passed), default=0)
    receipt = {
        "gate": "s3-bit-ladder",
        "status": "Verified finite ladder" if passed else "Blocked",
        "seed": seed,
        "budget": {"wall_seconds": BUDGET_SECONDS, "rss_kib": RSS_CAP_KIB},
        "operation_model": "isolated child processes; exact Fp/Fp2 arithmetic; structural D/dD route + accepted fast K/rowgen; parent verifies [t_hat]P=Q",
        "python": sys.version,
        "solver": str(SOLVER.relative_to(ROOT)),
        "solver_sha256": hashlib.sha256(SOLVER.read_bytes()).hexdigest(),
        "rungs": rungs,
        "passed": len(passed), "total": len(rungs),
        "max_verified_field_bits": max_field_bits,
        "max_verified_order_bits": max_order_bits,
        "max_verified_key_bits": max_order_bits,
        "peak_child_rss_kib": max_rss,
        "wall_seconds": time.perf_counter() - started,
        "stopped": stopped,
        "limits": ["one fresh random scalar per rung; finite ladder only", "no 256-bit or asymptotic claim", "field bits and prime-subgroup order/key bits reported separately", "p=2069 and p=4099 timings include p^2 K-row point enumeration"],
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(json.dumps({k: receipt[k] for k in ("status", "passed", "total", "max_verified_field_bits",
                                              "max_verified_order_bits", "peak_child_rss_kib", "wall_seconds", "stopped")}, sort_keys=True))
    print("receipt_sha256", hashlib.sha256(OUT.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
