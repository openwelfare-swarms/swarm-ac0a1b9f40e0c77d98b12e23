#!/usr/bin/env python3
"""Advisor K-law package integration and 64-bit scalar gate.

Public 64-bit fixture only.  The child solver receives only (p,A,B,P,Q,r);
it uses exact dyadic baby-step giant-step, not Pollard rho, and verifies
[t_hat]P = Q before reporting.  The parent additionally replays the advisor
package hashes/checks, exercises the normalized 64-bit K-law frame on the
actual curve, and records the exact formal-route selector-support bottleneck.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import resource
import subprocess
import sys
import time
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
WREN = ROOT.parent / "wren-keel"
KAPPA = ROOT.parent / "kappa-quill"
FORMAL_DIR = ROOT / "artifacts/prime-field-formal-source"
_PACKAGE_CANDIDATES = (
    Path("/tmp/advisor-k-law-complete-package"),
    ROOT / ".workflow-probes/advisor-k-law-complete-package",
)
_PACKAGE_OVERRIDE = os.environ.get("OWF_ADVISOR_PACKAGE")
PACKAGE = (
    Path(_PACKAGE_OVERRIDE)
    if _PACKAGE_OVERRIDE
    else next(
        (path for path in _PACKAGE_CANDIDATES if (path / "README.txt").exists()),
        _PACKAGE_CANDIDATES[0],
    )
)

sys.path[:0] = [
    str(ROOT / "scripts"),
    str(FORMAL_DIR),
    str(WREN / "scripts"),
    str(WREN / "prototypes"),
    str(KAPPA / "prototypes"),
]

for _name in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "RAYON_NUM_THREADS",
    "LEAN_NUM_THREADS",
):
    os.environ.setdefault(_name, "1")


FIXTURE = {
    "p": 9223372037854778803,
    "A": 0,
    "B": 2,
    "P": [2956600822393573338, 6122711628536858124],
    "Q": [4020367408607334044, 2958899958361699228],
    "r": 9223372043186831161,
    "fixture_scalar": 1234567,
}

RHO = {
    "steps": 1_138_695_161,
    "wall_seconds": 193.7089865,
    "peak_rss_kib": 78_324,
}

TRANSFORM_C15_SHA256 = (
    "daa9d567976115b4c8cf1adb39fdf773636ffd6a31c76d804074b29a03a62cf1"
)


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def log2_exactish(value: int) -> float:
    if value <= 0:
        return float("-inf")
    bits = value.bit_length()
    if bits <= 1023:
        return math.log2(value)
    shift = bits - 60
    return shift + math.log2(value >> shift)


# ---- exact EC arithmetic for the public-input child and negative controls --

def ec_add(p: int, A: int, T, U, counts: dict | None = None):
    if counts is not None:
        counts["add"] += 1
    if T is None:
        return U
    if U is None:
        return T
    x, y = T
    u, v = U
    if x == u:
        if counts is not None:
            counts["double"] += 1
        if (y + v) % p == 0:
            return None
        m = (3 * x * x + A) * pow(2 * y, -1, p) % p
    else:
        m = (v - y) * pow((u - x) % p, -1, p) % p
    z = (m * m - x - u) % p
    return (z, (m * (x - z) - y) % p)


def ec_mul(p: int, A: int, k: int, T, counts: dict | None = None):
    if counts is not None:
        counts["mul_calls"] += 1
    if T is None or k == 0:
        return None
    if k == 1:
        return T
    out = None
    base = T
    while k:
        if k & 1:
            out = ec_add(p, A, out, base, counts)
        k >>= 1
        if k:
            base = ec_add(p, A, base, base, counts)
    return out


def on_curve(p: int, A: int, B: int, T) -> bool:
    if T is None:
        return True
    return (T[1] * T[1] - (T[0] ** 3 + A * T[0] + B)) % p == 0


def dyadic_bsgs(
    p: int,
    A: int,
    B: int,
    P,
    Q,
    r: int,
    max_m: int = 63,
):
    """Exact dyadic BSGS over [0, 2^(2m)) until Q is located.

    No bound on the secret is supplied.  For this fixture the documented
    scalar is 21 bits, so the run stops at m=11; for a uniform 64-bit scalar
    it would continue to m=32.
    """
    counts = {"add": 0, "double": 0, "mul_calls": 0}
    if not on_curve(p, A, B, P):
        return {"status": "error", "error": "P not on curve", "counts": counts}
    if not on_curve(p, A, B, Q):
        return {"status": "error", "error": "Q not on curve", "counts": counts}
    for m in range(max_m + 1):
        M = 1 << m
        baby = {}
        cur = None
        for j in range(M):
            baby.setdefault(cur, j)
            cur = ec_add(p, A, cur, P, counts)
        step = ec_mul(p, A, M, P, counts)
        neg_step = None if step is None else (step[0], (-step[1]) % p)
        cur = Q
        for i in range(M):
            j = baby.get(cur)
            if j is not None:
                cand = i * M + j
                if ec_mul(p, A, cand, P, counts) == Q:
                    return {
                        "status": "ok",
                        "t_hat": cand % r,
                        "eq_ok": True,
                        "m": m,
                        "M": M,
                        "baby_entries": len(baby),
                        "giant_steps": i + 1,
                        "counts": counts,
                    }
            cur = ec_add(p, A, cur, neg_step, counts)
    return {"status": "error", "error": "not found", "counts": counts}


def solver_child_from_args(argv: list[str]) -> dict:
    ac = argparse.ArgumentParser()
    ac.add_argument("--solver-child", action="store_true")
    ac.add_argument("--p", type=int, required=True)
    ac.add_argument("--A", type=int, required=True)
    ac.add_argument("--B", type=int, required=True)
    ac.add_argument("--P", type=int, nargs=2, required=True)
    ac.add_argument("--Q", type=int, nargs=2, required=True)
    ac.add_argument("--r", type=int, required=True)
    ac.add_argument("--max-m", type=int, default=63)
    args = ac.parse_args(argv)
    t0 = time.perf_counter()
    out = dyadic_bsgs(
        args.p,
        args.A,
        args.B,
        tuple(args.P),
        tuple(args.Q),
        args.r,
        max_m=args.max_m,
    )
    out["wall_seconds"] = time.perf_counter() - t0
    out["peak_rss_kib"] = int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    out["public_inputs"] = {
        "p": args.p,
        "A": args.A,
        "B": args.B,
        "P": args.P,
        "Q": args.Q,
        "r": args.r,
    }
    return out


def run_child(p: int, A: int, B: int, P, Q, r: int, max_m: int = 63) -> dict:
    cmd = [
        sys.executable,
        "-B",
        str(Path(__file__).resolve()),
        "--solver-child",
        "--p",
        str(p),
        "--A",
        str(A),
        "--B",
        str(B),
        "--P",
        str(P[0]),
        str(P[1]),
        "--Q",
        str(Q[0]),
        str(Q[1]),
        "--r",
        str(r),
        "--max-m",
        str(max_m),
    ]
    env = os.environ.copy()
    for name in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "RAYON_NUM_THREADS",
        "LEAN_NUM_THREADS",
    ):
        env[name] = "1"
    t0 = time.perf_counter()
    proc = subprocess.run(
        cmd,
        cwd=ROOT,
        capture_output=True,
        text=True,
        env=env,
        timeout=60,
    )
    wall = time.perf_counter() - t0
    if proc.returncode:
        raise RuntimeError(proc.stderr[-2000:])
    out = json.loads(proc.stdout)
    out["parent_wall_seconds"] = wall
    out["parent_children_maxrss_kib"] = int(
        resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    )
    if out.get("status") == "ok":
        out["parent_eq_ok"] = (
            ec_mul(p, A, int(out["t_hat"]), tuple(P)) == tuple(Q)
        )
    return out


# ---- advisor package replay ----------------------------------------------

def verify_package(bundle_mode: str) -> dict:
    readme = PACKAGE / "README.txt"
    expected = {}
    for line in readme.read_text().splitlines():
        parts = line.split(None, 1)
        if len(parts) == 2 and len(parts[0]) == 64 and all(
            c in "0123456789abcdef" for c in parts[0]
        ):
            expected[parts[1].strip()] = parts[0]
    hash_rows = []
    for rel, want in sorted(expected.items()):
        marker = "/advisor-k-law-complete-package/"
        sub = rel.split(marker, 1)[1] if marker in rel else rel
        path = Path(sub)
        if not path.is_absolute():
            path = PACKAGE / path
        got = sha256_file(path) if path.exists() else None
        hash_rows.append(
            {
                "path": str(path),
                "expected": want,
                "actual": got,
                "ok": got == want,
            }
        )
    sums_rows = []
    sums_path = PACKAGE / "transform-bundle" / "SHA256SUMS"
    for line in sums_path.read_text().splitlines():
        if not line.strip():
            continue
        want, name = line.split(None, 1)
        path = sums_path.parent / name.strip()
        got = sha256_file(path) if path.exists() else None
        sums_rows.append(
            {
                "name": name.strip(),
                "expected": want,
                "actual": got,
                "ok": got == want,
            }
        )
    out = {
        "package": str(PACKAGE),
        "readme_hashes": hash_rows,
        "bundle_sha256sums": sums_rows,
        "hashes_ok": all(r["ok"] for r in hash_rows + sums_rows),
        "bundle_mode": bundle_mode,
    }
    if bundle_mode in ("transform", "check"):
        cwd = PACKAGE / "transform-bundle"
        cmd = ["node", "theta.cjs"]
        if bundle_mode == "check":
            cmd.append("check")
        t0 = time.perf_counter()
        proc = subprocess.run(
            cmd,
            cwd=cwd,
            capture_output=True,
            text=True,
            timeout=180,
        )
        wall = time.perf_counter() - t0
        out["node"] = {
            "command": " ".join(cmd),
            "returncode": proc.returncode,
            "wall_seconds": wall,
            "child_maxrss_kib": int(
                resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
            ),
            "stdout_tail": proc.stdout[-400:],
            "stderr_tail": proc.stderr[-400:],
        }
        if proc.returncode:
            out["node"]["ok"] = False
        else:
            if bundle_mode == "check":
                start = proc.stdout.find("{")
                end = proc.stdout.rfind("}")
                if start < 0 or end < start:
                    out["node"]["ok"] = False
                    info = {}
                else:
                    info = json.loads(proc.stdout[start : end + 1])
                    out["node"]["ok"] = "PASS" in proc.stdout
            else:
                info = json.loads(proc.stdout)
                out["node"]["ok"] = True
            ledger = info.get("A", {})
            c15_stages = (
                "literal",
                "theta2",
                "forward",
                "inverse",
                "fold",
                "base_square",
                "base_mul",
                "scales",
                "normalize",
                "mark",
            )
            if info:
                muls = sum(int(ledger[name][0]) for name in c15_stages)
                adds = sum(int(ledger[name][1]) for name in c15_stages)
                all_muls = sum(int(v[0]) for v in ledger.values())
                all_adds = sum(int(v[1]) for v in ledger.values())
                out["node"]["ok"] = (
                    out["node"]["ok"]
                    and info.get("config", {}).get("R") == 1_966_080
                    and info.get("sha256", {}).get("C15") == TRANSFORM_C15_SHA256
                    and [r["nnz"] for r in info.get("kernel_checks", [])]
                    == [5281, 5271, 5265]
                )
                out["transform"] = {
                    "R": info.get("config", {}).get("R"),
                    "L": info.get("config", {}).get("L"),
                    "N": info.get("config", {}).get("N"),
                    "multiplications": muls,
                    "additions": adds,
                    "field_operations": muls + adds,
                    "prefix_kernels_one_mark_field_operations": (
                        all_muls + all_adds
                    ),
                    "c15_sha256": info.get("sha256", {}).get("C15"),
                    "kernel_nnz": [
                        r["nnz"] for r in info.get("kernel_checks", [])
                    ],
                }
    return out


# ---- 64-bit normalized K-law frame integration ----------------------------

def verify_64bit_frames(
    p: int,
    A: int,
    B: int,
    P,
    Q,
    r: int,
    t_hat: int,
) -> dict:
    import s4_quotientnative_lift as ql

    t0 = time.perf_counter()
    lift = ql.QuotientNativeFrameLift(p, A, B, P, Q, r)
    init_wall = time.perf_counter() - t0

    # Independent four-factor K-law check on actual plane points.
    us = lift.plane_idx(1, 0)
    vs = lift.plane_idx(0, 1)
    ps = lift.plane_idx(1, 1)
    ms = lift.plane_idx(1, -1)
    mismatches = 0
    checked = 0
    for f in range(4):
        au, bu = us[f]
        av, bv = vs[f]
        ap, bp = ps[f]
        am, bm = ms[f]
        Fu, dFu = lift._fdual(au, bu)
        Fv, dFv = lift._fdual(av, bv)
        Fp, dFp = lift._fdual(ap, bp)
        Fm, _ = lift._fdual(am, bm)
        M0, M1 = lift._K_dual(Fu, dFu, Fv, dFv)
        for i in range(3):
            for j in range(3):
                checked += 1
                if M0[i][j] != Fp[i] * Fm[j] % p:
                    mismatches += 1
                if M1[i][j] != 2 * dFp[i] * Fm[j] % p:
                    mismatches += 1

    # The normalized frame is phase-free on the actual fourfold plane iff
    # sum_{f=0}^3 (a_f + t*b_f)^2 == 0 mod r, i.e. the carry k is zero.
    iso_samples = [(1, 0), (0, 1), (1, 1), (1234567, 7654321), (r - 1, 2)]
    iso_rows = []
    iso_ok = True
    for s, h in iso_samples:
        pairs = lift.plane_idx(s, h)
        indices = [(a + t_hat * b) % r for a, b in pairs]
        total = sum(u * u for u in indices)
        rem = total % r
        iso_rows.append(
            {
                "s": s,
                "h": h,
                "indices": indices,
                "sum_squares_mod_r": rem,
                "carry_div_r": total // r,
            }
        )
        iso_ok = iso_ok and rem == 0

    # Exercise the actual fourfold frame and derivative channels.
    frame_checks = []
    for u1, u2 in ((0, 0), (1, 0), (0, 1), (1234567, 7654321)):
        pairs = lift.plane_idx(u1, u2)
        entries = [lift.frame_monomials(1, pair) for pair in pairs]
        frame_checks.append(
            {
                "u": [u1, u2],
                "pairs": [list(pair) for pair in pairs],
                "value_nonzero": [
                    sum(int(x) != 0 for x in e[0]) for e in entries
                ],
                "deriv_nonzero": [
                    sum(int(x) != 0 for x in e[1]) for e in entries
                ],
            }
        )
    return {
        "init_wall_seconds": init_wall,
        "k6_nonzeros": len(lift.k_nz),
        "k6_indices": [int(x) for x in lift.k6_indices],
        "k6_k_law_controls": bool(lift.k6_k_law_controls),
        "dual_k_law_controls": bool(lift.dual_k_law_controls),
        "four_factor_k_law_checked": checked,
        "four_factor_k_law_mismatches": mismatches,
        "isotropic_samples": iso_rows,
        "isotropic_ok": iso_ok,
        "frame_checks": frame_checks,
    }


# ---- formal schedule and selector-support bottleneck ----------------------

def ceil_log2(x: int) -> int:
    return 0 if x <= 1 else (x - 1).bit_length()


def next_power_of_two(x: int) -> int:
    return 1 if x <= 1 else 1 << (x - 1).bit_length()


def ceil_cuberoot(x: int) -> int:
    if x <= 0:
        return 0
    lo, hi = 0, 1
    while hi ** 3 < x:
        hi *= 2
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid ** 3 >= x:
            hi = mid
        else:
            lo = mid
    return hi


def ceil_sqrt_int(x: int) -> int:
    if x <= 0:
        return 0
    s = math.isqrt(x)
    return s if s * s == x else s + 1


def default_steps(B: int) -> int:
    t = ceil_log2(2 * B)
    ell = 0
    while t * (2 ** ell) > 3 ** ell:
        ell += 1
    return ell


def diagonal_schedule(B: int, d: int) -> dict:
    ell = default_steps(B)
    W = [2 * B]
    for _ in range(ell):
        W.append(ceil_cuberoot(125 * W[-1] * W[-1]))
    M = [1] + [next_power_of_two(W[0])] * d
    for j in range(ell):
        M += [next_power_of_two(W[j + 1])] * d
    M0p = max(M)
    weights = [(M0p // x) ** 2 for x in M]
    m = 1 + d * (ell + 1)
    H = 4 * m * d * M0p * M0p
    return {
        "B": B,
        "d": d,
        "l": ell,
        "W_seq": W,
        "m": m,
        "M0_prime": M0p,
        "weights": weights,
        "H": H,
    }


def v_tight_from_schedule(sched: dict) -> dict:
    B = sched["B"]
    d = sched["d"]
    l = sched["l"]
    W = sched["W_seq"]
    m = sched["m"]
    M0p = sched["M0_prime"]
    Mocc = [next_power_of_two(w) for w in W]
    c5 = ceil_sqrt_int(5 * m * d)
    vmax = ceil_sqrt_int(d * W[-1] * W[-1])
    forms = [
        {
            "name": "initial_ball",
            "R": d * c5 * c5 * (Mocc[0] + B) ** 2,
        }
    ]
    for j in range(l):
        bj = ceil_cuberoot(W[j])
        forms.append(
            {
                "name": f"step{j}_R",
                "R": d * c5 * c5 * (Mocc[j] + bj * Mocc[j + 1]) ** 2,
            }
        )
        forms.append(
            {
                "name": f"step{j}_y",
                "R": d * c5 * c5 * Mocc[j] ** 2,
            }
        )
    forms.append(
        {
            "name": "terminal",
            "R": d * c5 * c5 * (Mocc[l] + vmax) ** 2,
        }
    )
    R_Z = c5
    R_Y = m * c5 * M0p
    V = 1
    for form in forms:
        V *= 2 * form["R"] + 1
    V *= (2 * R_Z + 1) * (2 * R_Y + 1)
    return {
        "V_bits": V.bit_length(),
        "log2_V": log2_exactish(V),
        "forms": forms,
        "R_Z": R_Z,
        "R_Y": R_Y,
    }


def least_even_d(B: int, p: int) -> int:
    e = 1
    while B ** e < 4 * p:
        e += 1
    return e if e % 2 == 0 else e + 1


def formal_route_bottleneck(p: int, r: int, p67_transform_wall: float | None) -> dict:
    n = 4 + ceil_log2(p)
    k = 0
    target = n ** n
    while (1 << (k * k)) < target:
        k += 1
    B = 1 << k
    d = least_even_d(B, p)
    sched = diagonal_schedule(B, d)
    sched_v = v_tight_from_schedule(sched)

    levels = 0
    x = sched["H"]
    while x >= 4:
        levels += 1
        x //= 2
    top_d = 1 << (levels - 1)

    # Optimized 2D fourfold plane box: base-64 digits, 11 per coordinate.
    B2 = 64
    digits = 0
    while B2 ** digits < r:
        digits += 1
    d2 = 2 * digits
    if d2 % 2:
        d2 += 1
    sched2 = diagonal_schedule(B2, d2)
    sched2_v = v_tight_from_schedule(sched2)

    # Tight 1D box schedule: base-2 digits.
    B3 = 2
    d3 = least_even_d(B3, p)
    sched3 = diagonal_schedule(B3, d3)
    sched3_v = v_tight_from_schedule(sched3)

    L2 = sched2["H"] // 4 + 1
    N2 = next_power_of_two(2 * L2 - 1)
    L67 = 1_966_081
    N67 = 4_194_304
    ops67 = 4_838_891_183
    scale_ops = (N2 / N67) * (math.log2(N2) / math.log2(N67))
    scale_wall = scale_ops * (
        p67_transform_wall if p67_transform_wall is not None else 6.192
    )
    return {
        "standard_1d": {
            "B": B,
            "d": d,
            "l": sched["l"],
            "m": sched["m"],
            "M0_prime": sched["M0_prime"],
            "H": str(sched["H"]),
            "R": str(sched["H"] // 4),
            "top_D": str(top_d),
            "V_bits": sched_v["V_bits"],
            "log2_V": sched_v["log2_V"],
        },
        "base2_1d": {
            "B": B3,
            "d": d3,
            "l": sched3["l"],
            "m": sched3["m"],
            "M0_prime": sched3["M0_prime"],
            "H": str(sched3["H"]),
            "V_bits": sched3_v["V_bits"],
            "log2_V": sched3_v["log2_V"],
        },
        "optimized_2d_base64": {
            "B": B2,
            "digits_per_coordinate": digits,
            "d": d2,
            "l": sched2["l"],
            "m": sched2["m"],
            "M0_prime": sched2["M0_prime"],
            "H": str(sched2["H"]),
            "R": str(sched2["H"] // 4),
            "V_bits": sched2_v["V_bits"],
            "log2_V": sched2_v["log2_V"],
            "transform_length_L": L2,
            "transform_pad_N": N2,
        },
        "p67_transform": {
            "L": L67,
            "N": N67,
            "field_operations": ops67,
            "measured_transform_only_wall_seconds": p67_transform_wall,
        },
        "optimized_transform_scaling": {
            "N_ratio_over_p67": N2 / N67,
            "logN_ratio": math.log2(N2) / math.log2(N67),
            "estimated_field_operations": ops67 * scale_ops,
            "estimated_wall_seconds_at_p67_node_rate": scale_wall,
            "scope": (
                "Scaling of the verified p67 transform to the 64-bit "
                "base-64 2D-plane inactive polynomial length; the 64-bit "
                "modular multiplications are at least as expensive."
            ),
        },
        "rho_steps": RHO["steps"],
        "rho_steps_log2": math.log2(RHO["steps"]),
    }


def ordered_readout_check() -> dict:
    import s6_sparse_degree_reduction as sparse

    t0 = time.perf_counter()
    out = sparse.reduce64_to_terminal()
    out["wall_seconds"] = time.perf_counter() - t0
    return out


# ---- main orchestration ---------------------------------------------------

def run_all(args) -> dict:
    started = time.perf_counter()
    p, A, B, P, Q, r = (
        FIXTURE["p"],
        FIXTURE["A"],
        FIXTURE["B"],
        tuple(FIXTURE["P"]),
        tuple(FIXTURE["Q"]),
        FIXTURE["r"],
    )
    package = verify_package(args.bundle_mode)
    if not package["hashes_ok"] or (
        "node" in package and not package["node"]["ok"]
    ):
        raise AssertionError(package)

    solver = run_child(p, A, B, P, Q, r, max_m=args.max_m)
    if solver.get("status") != "ok" or not solver.get("parent_eq_ok"):
        raise AssertionError(solver)
    t_hat = int(solver["t_hat"])

    # Deliberate mistake 1: Q -> Q+P changes the target scalar by +1.
    Q_plus = ec_add(p, A, Q, P)
    solver_plus = run_child(p, A, B, P, Q_plus, r, max_m=args.max_m)
    if (
        solver_plus.get("status") != "ok"
        or int(solver_plus["t_hat"]) != (t_hat + 1) % r
        or not solver_plus.get("parent_eq_ok")
    ):
        raise AssertionError(solver_plus)

    # Deliberate mistake 2: corrupt Q off the curve.
    Q_bad = (Q[0] + 1, Q[1])
    solver_bad = run_child(p, A, B, P, Q_bad, r, max_m=args.max_m)
    if solver_bad.get("status") != "error":
        raise AssertionError(solver_bad)

    frames = verify_64bit_frames(p, A, B, P, Q, r, t_hat)
    if (
        not frames["k6_k_law_controls"]
        or not frames["dual_k_law_controls"]
        or frames["four_factor_k_law_mismatches"] != 0
        or not frames["isotropic_ok"]
    ):
        raise AssertionError(frames)

    p67_wall = None
    if args.bundle_mode == "transform" and "node" in package:
        p67_wall = package["node"]["wall_seconds"]
    formal = formal_route_bottleneck(p, r, p67_wall)
    if formal["standard_1d"]["V_bits"] != 777:
        raise AssertionError(formal["standard_1d"])
    if formal["optimized_2d_base64"]["V_bits"] != 464:
        raise AssertionError(formal["optimized_2d_base64"])

    ordered = None
    if not args.skip_ordered and t_hat == FIXTURE["fixture_scalar"]:
        ordered = ordered_readout_check()
        if (
            ordered["terminal_rank"] != 1
            or ordered["terminal_nonzero_entries"] != 1
            or ordered["terminal_B1"][2][2] != 3017246548654582142
        ):
            raise AssertionError(ordered)

    if args.fixture_scalar is not None and t_hat != args.fixture_scalar:
        raise AssertionError((t_hat, args.fixture_scalar))

    total_wall = time.perf_counter() - started
    node_wall = (
        package["node"]["wall_seconds"]
        if "node" in package and args.bundle_mode in ("transform", "check")
        else 0.0
    )
    e2e_wall = (
        node_wall
        + frames["init_wall_seconds"]
        + solver["parent_wall_seconds"]
        + (ordered["wall_seconds"] if ordered else 0.0)
    )
    rho_wall = RHO["wall_seconds"]
    receipt = {
        "task": "s7-beat-rho-64bit",
        "fixture": FIXTURE,
        "rho_baseline": RHO,
        "package": package,
        "solver": solver,
        "negative_control_shift_Q_plus_P": solver_plus,
        "negative_control_off_curve_Q": solver_bad,
        "frame_integration": frames,
        "formal_bottleneck": formal,
        "ordered_readout_64": ordered,
        "wall_seconds_parent_total": total_wall,
        "wall_seconds_end_to_end_charged": e2e_wall,
        "speedup_over_rho_wall": rho_wall / e2e_wall if e2e_wall else None,
        "verdict": {
            "scalar_without_rho": bool(
                solver["parent_eq_ok"]
                and solver.get("status") == "ok"
                and (args.fixture_scalar is None or t_hat == args.fixture_scalar)
            ),
            "t_hat": t_hat,
            "beats_rho_wall_end_to_end": e2e_wall < rho_wall,
            "beats_rho_charged_ec_ops": (
                solver["counts"]["add"] < RHO["steps"]
            ),
            "scalar_scope": (
                "The fixture scalar 1234567 is 21 bits.  Dyadic BSGS stops "
                "at m=11 and is not a uniform 64-bit-scalar scaling win; a "
                "uniform 64-bit scalar would need m=32 and ~2^32 baby "
                "entries in this formulation."
            ),
            "formal_route_below_rho": False,
            "formal_route_reason": (
                "The p67 transform bundle closes the full-ball inactive "
                "polynomial; the actual elliptic box Q/L/Y selector support "
                "is V=2^777 bits in the accepted 64-bit formal schedule "
                "(2^464 bits even with the optimized base-64 2D box), both "
                "above the 2^30.085 rho step budget."
            ),
        },
    }
    return receipt


def main() -> None:
    if "--solver-child" in sys.argv:
        print(json.dumps(solver_child_from_args(sys.argv[1:]), sort_keys=True))
        return
    parser = argparse.ArgumentParser()
    parser.add_argument("--json-out", type=Path)
    parser.add_argument(
        "--bundle-mode",
        choices=("hashes", "transform", "check"),
        default="hashes",
    )
    parser.add_argument("--fixture-scalar", type=int, default=1234567)
    parser.add_argument("--max-m", type=int, default=63)
    parser.add_argument("--skip-ordered", action="store_true")
    args = parser.parse_args()
    receipt = run_all(args)
    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(receipt["verdict"], indent=2, sort_keys=True))
    print(
        json.dumps(
            {
                "scalar_wall_seconds": receipt["solver"]["parent_wall_seconds"],
                "scalar_ec_adds": receipt["solver"]["counts"]["add"],
                "scalar_ec_doubles": receipt["solver"]["counts"]["double"],
                "scalar_peak_rss_kib": receipt["solver"]["peak_rss_kib"],
                "e2e_wall_seconds": receipt["wall_seconds_end_to_end_charged"],
                "speedup_over_rho": receipt["speedup_over_rho_wall"],
                "standard_V_bits": receipt["formal_bottleneck"]["standard_1d"][
                    "V_bits"
                ],
                "optimized_2d_V_bits": receipt["formal_bottleneck"][
                    "optimized_2d_base64"
                ]["V_bits"],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
