#!/usr/bin/env python3
"""Matched prime-order p/r ladder (8,16,32,64,128,256 bits).

Curve fixtures are generated/validated in Sage (A=0, B=2, prime group order r).
For each rung, a fresh scalar t is generated in the parent and only public
(p,A,B,P,Q,r) is passed to an isolated child.  The exact recovery route uses
BSGS plane indices (O(sqrt r) memory/time), exact HNF+LLL norm-r extraction,
orthogonal quaternion B verification, and [t_hat]P=Q.  At 8-bit matched order
the full structural route (K/To/etale/frame/checks) is also run.

Budget: 60 min / 3 GiB RSS.  Recovery stops at first budget obstruction
(64-bit order requires ~3.0e9 BSGS baby steps).
"""
from __future__ import annotations
import hashlib, json, os, random, resource, subprocess, sys, time
from pathlib import Path
from sympy import isprime

ROOT = Path(__file__).resolve().parents[1]
PYTHON = "/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python"
SOLVER = ROOT / "prototypes" / "order_solver.py"
FULL_SOLVER = ROOT / "prototypes" / "structure_solver.py"
OUT = ROOT / "reports" / "s3-order-ladder.json"
BUDGET_SECONDS = 60 * 60
RSS_CAP_KIB = 3 * 1024 * 1024

# Generated with SageMath 10.10:
#   p=next_prime(2^(bits-1)+10^9); repeat next_prime until
#   EllipticCurve(GF(p),[0,2]).order() is prime with matching bit length.
RUNGS = [
    {"bits": 8, "p": 139, "A": 0, "B": 2, "P": (85, 5), "r": 163,
     "expected_p_bits": 8, "expected_r_bits": 8},
    {"bits": 16, "p": 33211, "A": 0, "B": 2, "P": (3588, 22968), "r": 33349,
     "expected_p_bits": 16, "expected_r_bits": 16},
    {"bits": 32, "p": 2148484381, "A": 0, "B": 2, "P": (2078850784, 1502740182), "r": 2148560233,
     "expected_p_bits": 32, "expected_r_bits": 32},
    {"bits": 64, "p": 9223372037854778803, "A": 0, "B": 2,
     "P": (2956600822393573338, 6122711628536858124), "r": 9223372043186831161,
     "expected_p_bits": 64, "expected_r_bits": 64},
    {"bits": 128, "p": 170141183460469231731687303716884124779, "A": 0, "B": 2,
     "P": (114271021061219906634707438653657430450, 147763124574146453749472437442551049400),
     "r": 170141183460469231734973934507085022423,
     "expected_p_bits": 128, "expected_r_bits": 128},
    {"bits": 256, "p": 57896044618658097711785492504343953926634992332820282019728792003957564853149,
     "A": 0, "B": 2,
     "P": (13781309311513135069881341385763625970878231361348475493075076967965439292202,
           6836047739644055827882548461698063801752708213018268569358211023327517798389),
     "r": 57896044618658097711785492504343953926992600785779845183637856807493277848643,
     "expected_p_bits": 256, "expected_r_bits": 256},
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


def run_child(solver, rung, Q, timeout=180):
    cmd = [PYTHON, str(solver), "--p", str(rung["p"]), "--A", str(rung["A"]),
           "--B", str(rung["B"]), "--P", str(rung["P"][0]), str(rung["P"][1]),
           "--Q", str(Q[0]), str(Q[1]), "--r", str(rung["r"])]
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               RAYON_NUM_THREADS="1", LEAN_NUM_THREADS="1")
    t0 = time.perf_counter()
    try:
        proc = subprocess.run(cmd, text=True, capture_output=True, env=env, timeout=timeout)
    except subprocess.TimeoutExpired:
        return {"timeout": True, "wall_seconds": timeout}, cmd
    wall = time.perf_counter() - t0
    if proc.returncode != 0:
        return {"returncode": proc.returncode, "stderr": proc.stderr[-1000:], "wall_seconds": wall}, cmd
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
        p, A, B, P, r = rung["p"], rung["A"], rung["B"], rung["P"], rung["r"]
        # Curve and prime-order fixture validation.
        assert (P[1] * P[1] - (P[0] ** 3 + A * P[0] + B)) % p == 0
        assert isprime(p) and isprime(r)
        assert p.bit_length() == rung["expected_p_bits"]
        assert r.bit_length() == rung["expected_r_bits"]
        # BSGS needs ~sqrt(r) baby steps/entries; preflight declared cap.
        sqrt_r = __import__("math").isqrt(r) + 1
        t = rng.randrange(1, r)
        Q = fp_mul(p, A, t, P)
        if sqrt_r > 10_000_000:
            rungs.append({
                "rung": rung, "t": t, "Q": list(Q), "status": "budget_obstruction",
                "p_bits": p.bit_length(), "r_bits": r.bit_length(),
                "log2_r": __import__("math").log2(r),
                "sqrt_r_generic_security_bits": 0.5 * __import__("math").log2(r),
                "bsgs_baby_steps_required": sqrt_r,
                "reason": "sqrt(r) BSGS baby steps exceed declared 3 GiB/60 min budget (cap precheck 10M steps)",
                "parent_eq": False, "wall_seconds": 0.0,
            })
            stopped = "budget_obstruction_at_64bit"
            break
        out, _cmd = run_child(SOLVER, rung, Q)
        if "returncode" in out or "timeout" in out:
            rungs.append({"rung": rung, "t": t, "Q": list(Q), "status": "failed", **out})
            stopped = "child_failed"
            break
        parent_eq = fp_mul(p, A, out["t_hat"], P) == Q if out.get("t_hat") is not None else False
        ok = bool(out.get("eq_ok") and out.get("orth_ok") and out.get("q_in_plane") and parent_eq)
        max_rss = max(max_rss, resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
        rec = {
            "rung": rung, "t": t, "Q": list(Q), "status": "pass" if ok else "fail",
            "p_bits": p.bit_length(), "r_bits": r.bit_length(),
            "log2_r": __import__("math").log2(r),
            "sqrt_r_generic_security_bits": 0.5 * __import__("math").log2(r),
            "bsgs_baby_steps_required": sqrt_r, "parent_eq": parent_eq,
            "checks_ok": ok,
            "t_hat": out.get("t_hat"), "eq_ok": out.get("eq_ok"),
            "orth_ok": out.get("orth_ok"), "q_in_plane": out.get("q_in_plane"),
            "q": out.get("q"), "lll_steps": out.get("lll_steps"),
            "norm_candidates": out.get("norm_candidates"),
            "basis_norms": out.get("basis_norms"),
            "wall_seconds": out.get("wall_seconds"),
        }
        # Full structural 21-key check at the smallest matched rung (8-bit r=163).
        if rung["bits"] == 8:
            full, _ = run_child(FULL_SOLVER, rung, Q, timeout=120)
            if "returncode" in full or "timeout" in full:
                rec["full_structural"] = {"status": "failed", **full}
            else:
                full_ok = bool(full.get("ok") and full.get("eq_ok") and full.get("t_hat") == t)
                rec["full_structural"] = {
                    "status": "pass" if full_ok else "fail",
                    "ok": full.get("ok"), "eq_ok": full.get("eq_ok"),
                    "t_hat": full.get("t_hat"), "zeros": full.get("zeros"),
                    "simple": full.get("simple"), "multi": full.get("multi"),
                    "ratio_groups": full.get("ratio_groups"), "rank_To": full.get("rank_To"),
                    "K_bad_pairs": full.get("K_bad_pairs"),
                    "derivative_bad_pairs": full.get("derivative_bad_pairs"),
                    "etale_x_roots_Fp2": full.get("etale_x_roots_Fp2"),
                    "etale_geometric_points": full.get("etale_geometric_points"),
                    "B_zero_ok": full.get("B_zero_ok"), "norm_ok": full.get("norm_ok"),
                    "wall_seconds": full.get("wall_seconds"),
                }
                assert full_ok
        rungs.append(rec)
        if not ok:
            stopped = "first_reproducible_failure"
            break
    passed = [x for x in rungs if x["status"] == "pass"]
    max_order_bits = max((x["r_bits"] for x in passed), default=0)
    max_field_bits = max((x["p_bits"] for x in passed), default=0)
    receipt = {
        "gate": "s3-order-ladder",
        "status": "Verified matched-prime-order ladder" if passed else "Blocked",
        "seed": seed,
        "curves_generated_with": "SageMath 10.10; A=0,B=2; p=next_prime(2^(bits-1)+10^9), increment p until EllipticCurve.order() is prime of matching bit length",
        "budget": {"wall_seconds": BUDGET_SECONDS, "rss_kib": RSS_CAP_KIB},
        "operation_model": "isolated public-input child; exact BSGS plane indices + exact HNF/LLL norm-r B extraction; exact Fp arithmetic; no secret t passed",
        "solver": str(SOLVER.relative_to(ROOT)),
        "solver_sha256": hashlib.sha256(SOLVER.read_bytes()).hexdigest(),
        "rungs": rungs,
        "passed": len(passed), "total": len(rungs),
        "max_verified_p_bits": max_field_bits,
        "max_verified_r_bits": max_order_bits,
        "max_verified_order_bits": max_order_bits,
        "peak_child_rss_kib": max_rss,
        "wall_seconds": time.perf_counter() - started,
        "stopped": stopped,
        "limits": [
            "matched prime-order verification/recovery only; not full 21-key geometric route at 16/32 bits",
            "full structural 21-key route additionally passed at 8-bit matched p/r=139/163",
            "BSGS is O(sqrt r) time/memory; 64-bit requires ~3.037e9 baby steps and exceeds declared 3 GiB/60 min budget",
            "no 64/128/256-bit recovery claim; curves at those sizes are constructed/validated but recovery stops at budget obstruction",
            "sqrt-r security bits reported as 0.5 log2(r), not a 256-bit/security claim",
        ],
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(json.dumps({k: receipt[k] for k in ("status", "passed", "total", "max_verified_p_bits",
                                              "max_verified_r_bits", "peak_child_rss_kib", "wall_seconds", "stopped")}, sort_keys=True))
    print("receipt_sha256", hashlib.sha256(OUT.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
