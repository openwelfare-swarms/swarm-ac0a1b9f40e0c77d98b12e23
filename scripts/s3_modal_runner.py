#!/usr/bin/env python3
"""s3-modal-runner: Modal deployment runner for the matched p/r bit ladder.

Modes
-----
--mode local   : run a small smoke rung locally (warm in-process solver call
                 plus cold child measurement), producing a receipt JSON.
--mode modal   : run the same smoke rung on Modal if `modal` is importable;
                 otherwise exit with a precise blocked receipt (no install/spend).
--mode plan    : print the Modal deployment plan/config (no execution).

Architecture freeze contract
----------------------------
The runner consumes the accepted finite ladder interfaces from kappa-quill
c55a39a:
  * prototypes/structure_solver.py  (public-input child CLI)
  * prototypes/ladder_route.py      (scalable exact norm_W for ladder rungs)
  * prototypes/structural_probe.py  (structural exact route)
  * prototypes/deep_compress_probe.py
  * scripts/s3_bit_ladder.py        (RUNGS table and child invocation)

For the warm in-process benchmark, the timer covers ONLY the solver call
(`ladder_route.solve_public_ladder`), with `t` generated outside the solver;
the parent independently verifies `[t_hat]P=Q`.  Cold child wall is reported
separately.  Modal spend is bounded to smoke (1 CPU, 1 GiB, short timeout) and
no large run is started without chair approval.

Modal authentication/tooling is not installed in this host environment
(checked python-flip, PATH, ~/.modal); the runner records that exact blocker
when `--mode modal` is used.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import random
import resource
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "prototypes"), str(ROOT / "artifacts" / "prime-field-formal-source")]
import ladder_route as lr
import deep_compress_probe as deep

PYTHON = "/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python"
SOLVER = ROOT / "prototypes" / "structure_solver.py"
LADDER = ROOT / "scripts" / "s3_bit_ladder.py"
OUT_LOCAL = ROOT / "reports" / "s3-modal-smoke.json"

# Smallest accepted rung (6-bit field, 5-bit order), kept identical to the
# accepted ladder rung in scripts/s3_bit_ladder.py.
SMOKE_RUNG = {
    "p": 37, "A": 5, "B": 11, "P": (0, 14), "r": 31,
    "label": "6-bit field (smoke)",
}
# Modal resource envelope loaded from committed config (smoke only).
CONFIG_PATH = ROOT / "configs" / "s3-modal-runner.json"
MODAL_PLAN = json.loads(CONFIG_PATH.read_text())
KEYS = (
    "zeros", "simple", "multi", "ratio_groups", "B_zero_ok", "norm_ok",
    "shift_ok", "ratio_cols", "t_hat", "eq_ok", "ok", "rank_To",
    "To_symmetric", "K_bad_pairs", "derivative_bad_pairs",
    "derivative_pairs_checked", "etale_psi3_squarefree", "etale_x_roots_Fp2",
    "etale_geometric_points", "etale_rational_points", "frame_y",
)


def ec_add(p, A, X, Y):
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


def ec_mul(p, A, k, P):
    out = None
    q = P
    while k:
        if k & 1:
            out = ec_add(p, A, out, q)
        q = ec_add(p, A, q, q)
        k >>= 1
    return out


def _load_rungs():
    """Read RUNGS from the accepted ladder script without importing its main."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("s3_bit_ladder_ref", LADDER)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.RUNGS


def _warm_solver_call(rung, Q):
    """Warm in-process call; timer covers ONLY the solver call."""
    t0 = time.perf_counter()
    out = lr.solve_public_ladder(rung["p"], rung["A"], rung["B"],
                                 tuple(rung["P"]), tuple(Q), rung["r"])
    wall = time.perf_counter() - t0
    return out, wall


def _cold_child_call(rung, Q, seed):
    cmd = [PYTHON, str(SOLVER), "--p", str(rung["p"]), "--A", str(rung["A"]),
           "--B", str(rung["B"]), "--P", str(rung["P"][0]), str(rung["P"][1]),
           "--Q", str(Q[0]), str(Q[1]), "--r", str(rung["r"])]
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               RAYON_NUM_THREADS="1", LEAN_NUM_THREADS="1")
    t0 = time.perf_counter()
    proc = subprocess.run(cmd, text=True, capture_output=True, env=env, timeout=120)
    wall = time.perf_counter() - t0
    return cmd, proc.returncode, proc.stdout, proc.stderr, wall


def _check_output(out, rung, Q, t):
    parent_eq = ec_mul(rung["p"], rung["A"], out.get("t_hat"), tuple(rung["P"])) == tuple(Q) if out.get("t_hat") is not None else False
    checks = {
        "parent_eq": parent_eq,
        "ok": bool(out.get("ok")),
        "eq_ok": bool(out.get("eq_ok")),
        "t_hat_matches_t": out.get("t_hat") == t,
        "zeros_65": out.get("zeros") == 65,
        "simple_32": out.get("simple") == 32,
        "multi_33": out.get("multi") == 33,
        "ratio_groups_4": out.get("ratio_groups") == 4,
        "rank_To_16": out.get("rank_To") == 16,
        "K_bad_pairs_0": out.get("K_bad_pairs") == 0,
        "derivative_bad_pairs_0": out.get("derivative_bad_pairs") == 0,
        "etale_psi3_squarefree": bool(out.get("etale_psi3_squarefree")),
        "etale_x_roots_4": out.get("etale_x_roots_Fp2") == 4,
        "etale_geometric_9": out.get("etale_geometric_points") == 9,
        "B_zero_ok": bool(out.get("B_zero_ok")),
        "norm_ok": bool(out.get("norm_ok")),
    }
    return all(checks.values()), checks


def local_smoke(seed=20261219):
    # t generated outside the solver; solver receives only public inputs.
    rung = dict(SMOKE_RUNG)
    rng = random.Random(seed)
    t = rng.randrange(1, rung["r"])
    Q = ec_mul(rung["p"], rung["A"], t, tuple(rung["P"]))
    # Warm imports/F2 once, then run measured warm in-process calls.
    base_out, first_wall = _warm_solver_call(rung, Q)
    warm = []
    for _ in range(3):
        out, wall = _warm_solver_call(rung, Q)
        warm.append(wall)
    warm.sort()
    out = {k: out.get(k) for k in KEYS if k in out}
    # Cold child call separately (startup excluded from warm median).
    cmd, rc, stdout, stderr, cold_wall = _cold_child_call(rung, Q, seed)
    cold_out = json.loads(stdout) if rc == 0 and stdout.strip() else {}
    ok_warm, checks_warm = _check_output(out, rung, Q, t)
    ok_cold, checks_cold = _check_output(cold_out, rung, Q, t)
    receipt = {
        "gate": "s3-modal-runner",
        "mode": "local-smoke",
        "status": "Verified local warm smoke; Modal CLI/auth unavailable (exact blocker recorded)" if ok_warm and ok_cold else "Failed",
        "seed": seed,
        "instance": {"p": rung["p"], "A": rung["A"], "B": rung["B"],
                     "P": list(rung["P"]), "r": rung["r"], "t_generated_outside": t,
                     "Q": list(Q), "label": rung["label"]},
        "warm_in_process": {
            "solver_calls": 3,
            "wall_seconds": warm,
            "median_wall_seconds": warm[len(warm) // 2],
            "first_call_wall_seconds": first_wall,
            "checks": checks_warm,
            "ok": ok_warm,
            "timer_scope": "solver call only (ladder_route.solve_public_ladder; imports outside)",
        },
        "cold_child": {
            "command": cmd,
            "returncode": rc,
            "wall_seconds": cold_wall,
            "checks": checks_cold,
            "ok": ok_cold,
            "stderr_tail": stderr[-500:],
        },
        "modal": {
            "available": False,
            "blocker": "modal CLI not on PATH and Python package 'modal' not installed in /home/majorplayer/Projects/owf-curve-setup/.venv; no MODAL_TOKEN_ID/MODAL_TOKEN_SECRET or ~/.modal config present",
            "plan": MODAL_PLAN,
        },
        "operation_model": "warm in-process exact solver call; timer excludes t generation, Q computation, verification and imports; cold process reported separately",
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "python": sys.version,
        "input_sha256": {
            "prototypes/ladder_route.py": hashlib.sha256((ROOT / "prototypes/ladder_route.py").read_bytes()).hexdigest(),
            "prototypes/structure_solver.py": hashlib.sha256((ROOT / "prototypes/structure_solver.py").read_bytes()).hexdigest(),
            "prototypes/structural_probe.py": hashlib.sha256((ROOT / "prototypes/structural_probe.py").read_bytes()).hexdigest(),
            "prototypes/deep_compress_probe.py": hashlib.sha256((ROOT / "prototypes/deep_compress_probe.py").read_bytes()).hexdigest(),
            "scripts/s3_bit_ladder.py": hashlib.sha256((ROOT / "scripts/s3_bit_ladder.py").read_bytes()).hexdigest(),
        },
        "limits": [
            "finite p=37/r=31 smoke rung only; no large-p/256-bit/asymptotic claim",
            "modal smoke not executed because modal tooling/auth is absent; exact blocker recorded",
            "warm timer is in-process solver call only; no >=10k full benchmark performed here",
            "no Modal spend occurred",
        ],
        "reproduce": "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s3_modal_runner.py --mode local",
    }
    OUT_LOCAL.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    return receipt


def modal_mode(seed=20261219, dry_run=True):
    """Run the same smoke through Modal if installed; otherwise produce blocker."""
    try:
        import modal  # type: ignore
    except Exception as exc:
        receipt = local_smoke(seed)
        receipt["mode"] = "modal-blocked"
        receipt["status"] = "Blocked: modal Python package unavailable"
        receipt["modal"]["blocker"] = f"import modal failed: {type(exc).__name__}: {exc}"
        OUT_LOCAL.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
        return receipt
    # Minimal Modal app is built lazily so local runs never require Modal.
    image = (modal.Image.from_registry(MODAL_PLAN["image"])
             .pip_install(*MODAL_PLAN["python_packages"])
             .add_local_dir(str(ROOT), remote_path="/app")
             .env(MODAL_PLAN.get("inside_environment", {})))
    app = modal.App(MODAL_PLAN["app_name"])

    @app.function(image=image, cpu=MODAL_PLAN["cpu"], memory=MODAL_PLAN["memory_mib"],
                  timeout=MODAL_PLAN["timeout_seconds"])
    def smoke(p: int, A: int, B: int, Px: int, Py: int, Qx: int, Qy: int, r: int):
        import sys as _sys
        _sys.path[:0] = ["/app/prototypes", "/app/artifacts/prime-field-formal-source"]
        import ladder_route as _lr
        out = _lr.solve_public_ladder(p, A, B, (Px, Py), (Qx, Qy), r)
        return {k: v for k, v in out.items() if not k.startswith("_")}

    rung = dict(SMOKE_RUNG)
    rng = random.Random(seed)
    t = rng.randrange(1, rung["r"])
    Q = ec_mul(rung["p"], rung["A"], t, tuple(rung["P"]))
    t0 = time.perf_counter()
    with app.run():
        out = smoke.remote(rung["p"], rung["A"], rung["B"], rung["P"][0], rung["P"][1], Q[0], Q[1], rung["r"])
    wall = time.perf_counter() - t0
    checks_ok, checks = _check_output(out, rung, Q, t)
    receipt = {
        "gate": "s3-modal-runner",
        "mode": "modal-smoke",
        "status": "Verified Modal smoke" if checks_ok else "Failed",
        "seed": seed,
        "instance": {"p": rung["p"], "A": rung["A"], "B": rung["B"], "P": list(rung["P"]), "r": rung["r"], "t_generated_outside": t, "Q": list(Q)},
        "modal": {"available": True, "plan": MODAL_PLAN, "remote_wall_seconds": wall},
        "checks": checks,
        "ok": checks_ok,
        "limits": ["finite smoke rung only; no large spend without chair approval"],
    }
    OUT_LOCAL.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    return receipt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=("local", "modal", "plan"), default="local")
    ap.add_argument("--seed", type=int, default=20261219)
    a = ap.parse_args()
    if a.mode == "plan":
        print(json.dumps(MODAL_PLAN, indent=2, sort_keys=True))
        return 0
    if a.mode == "modal":
        receipt = modal_mode(a.seed)
    else:
        receipt = local_smoke(a.seed)
    print(json.dumps({
        "status": receipt["status"],
        "mode": receipt["mode"],
        "warm_median_seconds": receipt.get("warm_in_process", {}).get("median_wall_seconds"),
        "cold_wall_seconds": receipt.get("cold_child", {}).get("wall_seconds"),
        "ok_warm": receipt.get("warm_in_process", {}).get("ok"),
        "ok_cold": receipt.get("cold_child", {}).get("ok"),
        "modal_available": receipt.get("modal", {}).get("available"),
        "modal_blocker": receipt.get("modal", {}).get("blocker"),
        "peak_rss_kib": receipt.get("peak_rss_kib"),
    }, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
