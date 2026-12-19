#!/usr/bin/env python3
"""64-bit exact matched-order recovery using plane-target Pollard-rho.

Public inputs only.  One plane target T_v = [av1]P+[bv1]Q is located by the
exact C Brent/Pollard-rho solver (O(1) memory), its P-index s is converted to
the secret scalar via t = s / bv1 mod r, then the plane vectors, HNF/LLL
norm-r lattice vector q, orthogonal quaternion B and [t]P=Q are verified.
This replaces BSGS's O(sqrt r) memory with O(1) memory and ~sqrt(r) steps.
"""
from __future__ import annotations
import json, os, resource, subprocess, sys, time
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "prototypes"), str(ROOT / "artifacts" / "prime-field-formal-source")]
import geom_e2e_full as full
import order_ladder_route as olr

# Compile into a repo-local build directory (no /tmp dependency).
BUILD_DIR = ROOT / "reports" / ".build"
SOLVER = BUILD_DIR / "rho64_solver"
SOLVER_SRC = ROOT / "prototypes" / "rho64_solver.c"


def recover_via_rho64(p, A, P, Q, r, seed=22, max_steps=3_000_000_000, timeout=600):
    uv, av, bv, aw, bw = olr._quat_basis(r)
    # Choose a coordinate with nonzero bv coefficient; plane relation is public.
    coord = next(i for i in range(4) if bv[i] % r)
    Tv = full._ec_add_fp(p, A, full._ec_mul_fp(p, A, av[coord], tuple(P)),
                         full._ec_mul_fp(p, A, bv[coord], tuple(Q)))
    if Tv is None:
        raise ValueError("plane target is infinity")
    BUILD_DIR.mkdir(parents=True, exist_ok=True)
    if not SOLVER.exists() or SOLVER.stat().st_mtime < SOLVER_SRC.stat().st_mtime:
        subprocess.run(["gcc", "-O3", "-march=native", str(SOLVER_SRC), "-o", str(SOLVER)], check=True)
    cmd = [str(SOLVER), str(p), str(r), str(P[0]), str(P[1]),
           str(Tv[0]), str(Tv[1]), str(max_steps), str(seed)]
    t0 = time.perf_counter()
    proc = subprocess.run(cmd, text=True, capture_output=True, timeout=timeout)
    wall = time.perf_counter() - t0
    child_rss_kib = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    if proc.returncode != 0:
        raise RuntimeError(f"rho64 failed rc={proc.returncode}: {proc.stderr[-500:]}")
    parts = {}
    for tok in proc.stdout.strip().split():
        if "=" in tok:
            k, v = tok.split("=", 1); parts[k] = int(v)
    if parts.get("found") != 1 or parts.get("verify") != 1:
        raise ValueError(f"rho64 did not verify: {proc.stdout}")
    s = parts["s"]
    t_hat = s * pow(bv[coord] % r, -1, r) % r
    # Full plane/HNF/LLL/B witness from recovered t.
    vmod = [(av[i] + bv[i] * t_hat) % r for i in range(4)]
    wmod = [(aw[i] + bw[i] * t_hat) % r for i in range(4)]
    basis, lll_steps = olr.plane_lattice_basis(vmod, wmod, r)
    cands = olr.norm_r_vectors(basis, r)
    q = cands[0]
    cols = full._basis_cols(q)
    orth = (all(olr.norm2(cols[i]) == r for i in range(4)) and
            all(olr.dot(cols[i], cols[j]) == 0 for i in range(4) for j in range(4) if i != j))
    in_plane = olr.q_in_plane(vmod, wmod, q, r)
    t_check = olr.recover_t_from_B(p, A, P, Q, r, q)
    return {
        "p": p, "A": A, "r": r, "P": list(P), "Q": list(Q),
        "plane_coord": coord, "plane_target": list(Tv), "plane_target_index": s,
        "t_hat": t_hat, "eq_ok": full._ec_mul_fp(p, A, t_hat, tuple(P)) == tuple(Q),
        "orth_ok": orth, "q_in_plane": in_plane, "B_q": list(q),
        "B_cols": cols, "lll_steps": lll_steps,
        "norm_candidates": len(cands), "bsgs_memory_replaced": "O(1) Brent/Pollard-rho",
        "rho_steps": parts.get("steps"), "rho_verify": parts.get("verify"),
        "rho_wall_seconds": wall, "rho_seed": seed, "max_steps": max_steps,
        "rho_throughput_steps_per_second": (parts.get("steps", 0) / wall) if wall else None,
        "rho_child_rss_kib": child_rss_kib,
        "rho_child_rss_source": "resource.getrusage(RUSAGE_CHILDREN).ru_maxrss",
        "t_from_B_ok": t_check == t_hat,
    }


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--p", type=int, required=True); ap.add_argument("--A", type=int, required=True)
    ap.add_argument("--P", type=int, nargs=2, required=True); ap.add_argument("--Q", type=int, nargs=2, required=True)
    ap.add_argument("--r", type=int, required=True)
    a = ap.parse_args()
    out = recover_via_rho64(a.p, a.A, tuple(a.P), tuple(a.Q), a.r)
    print(json.dumps(out, sort_keys=True))

if __name__ == "__main__":
    main()
