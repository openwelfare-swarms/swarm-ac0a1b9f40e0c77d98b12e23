#!/usr/bin/env python3
"""Public-input validation of the twenty-four-element endomorphism orbit walk."""

from __future__ import annotations

import argparse
import os
import json
import random
import subprocess
import time
from pathlib import Path

import sympy


ROOT = Path(__file__).resolve().parents[1]
P = 9223372037854778803
R = 9223372043186831161
P_POINT = (2956600822393573338, 6122711628536858124)
RHO_STEPS = 1_138_695_161
RHO_WALL = 193.7089865


def ec_add(left, right):
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    u, v = right
    if x == u:
        if (y + v) % P == 0:
            return None
        slope = 3 * x * x % P * pow(2 * y, -1, P) % P
    else:
        slope = (v - y) % P * pow((u - x) % P, -1, P) % P
    z = (slope * slope - x - u) % P
    return z, (slope * (x - z) - y) % P


def ec_mul(scalar: int, point):
    result = None
    cursor = point
    while scalar:
        if scalar & 1:
            result = ec_add(result, cursor)
        cursor = ec_add(cursor, cursor)
        scalar >>= 1
    return result


def public_constants():
    zeta = (-1 + int(sympy.sqrt_mod(-3, P))) * pow(2, -1, P) % P
    if (zeta * zeta + zeta + 1) % P or pow(zeta, 3, P) != 1:
        raise AssertionError("bad p automorphism root")
    root = int(sympy.sqrt_mod(-3, R))
    candidates = [
        (-1 + root) * pow(2, -1, R) % R,
        (-1 - root) * pow(2, -1, R) % R,
    ]
    good = []
    for lam in candidates:
        if (
            ec_mul(lam, P_POINT)
            == (zeta * P_POINT[0] % P, P_POINT[1])
        ):
            good.append(lam)
    if len(good) != 1:
        raise AssertionError(("could not identify lambda", candidates, good))
    return zeta, good[0]


def compile_solver(out: Path) -> Path:
    source = ROOT / "scripts/s60_quad_endomorphism_orbit_rho.c"
    binary = out / "s60_quad_endomorphism_orbit_rho"
    out.mkdir(parents=True, exist_ok=True)
    if not binary.exists() or binary.stat().st_mtime < source.stat().st_mtime:
        run = subprocess.run(
            [
                "cc",
                "-O3",
                "-pthread",
                str(source),
                "-o",
                str(binary),
            ],
            capture_output=True,
            text=True,
            timeout=30,
        )
        if run.returncode:
            raise RuntimeError(run.stderr)
    return binary


def run(seed: int, max_steps: int, timeout: float) -> dict:
    secret = random.Random(seed).randrange(1, R)
    target = ec_mul(secret, P_POINT)
    if target is None or ec_mul(R, P_POINT) is not None:
        raise AssertionError("bad public instance")
    zeta, lam = public_constants()
    if ec_mul(lam, target) != (zeta * target[0] % P, target[1]):
        raise AssertionError("lambda/Q automorphism mismatch")
    mu = (1 - lam) % R

    def neg(point):
        return point[0], (-point[1]) % P

    if ec_mul(mu, P_POINT) != ec_add(P_POINT, neg(ec_mul(lam, P_POINT))):
        raise AssertionError("mu endomorphism mismatch on P")
    if ec_mul(mu, target) != ec_add(target, neg(ec_mul(lam, target))):
        raise AssertionError("mu endomorphism mismatch on Q")
    orbit = {
        sign * pow(lam, j, R) * pow(mu, k, R) % R
        for k in range(4)
        for j in range(3)
        for sign in (1, -1)
    }
    if len(orbit) != 24:
        raise AssertionError(("endomorphism orbit collapsed", len(orbit)))

    binary = compile_solver(ROOT / ".run")
    command = [
        str(binary),
        str(P),
        str(R),
        str(P_POINT[0]),
        str(P_POINT[1]),
        str(target[0]),
        str(target[1]),
        str(zeta),
        str(lam),
        str(max_steps),
        str(seed),
        str(timeout),
    ]
    started = time.perf_counter()
    proc = subprocess.Popen(
        command, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True
    )
    _, status, usage = os.wait4(proc.pid, 0)
    exit_code = os.waitstatus_to_exitcode(status)
    stdout = proc.stdout.read()
    stderr = proc.stderr.read()
    wall = time.perf_counter() - started
    if exit_code not in (0, 1) or not stdout.strip():
        raise AssertionError(
            ("solver failed", exit_code, stdout, stderr)
        )
    fields = dict(
        item.split("=", 1) for item in stdout.strip().split()
    )
    found = int(fields["found"]) == 1
    t_hat = int(fields["t"])
    eq_ok = found and ec_mul(t_hat, P_POINT) == target
    return {
        "task": "s60-quad-endomorphism-orbit-rho",
        "public_input": {
            "p": P,
            "r": R,
            "P": list(P_POINT),
            "Q": list(target),
            "zeta_p": zeta,
            "lambda_r": lam,
        },
        "harness_secret": secret,
        "found": found,
        "t_hat": t_hat,
        "eq_ok": eq_ok,
        "solver_stdout": stdout.strip(),
        "wall_seconds": wall,
        "peak_rss_kib": int(usage.ru_maxrss),
        "updates": int(fields["total_updates"]),
        "sympy_version": sympy.__version__,
        "rho_budget": {
            "steps": RHO_STEPS,
            "wall_seconds": RHO_WALL,
            "updates_below_rho_steps": int(fields["total_updates"]) < RHO_STEPS,
            "wall_below_rho": wall < RHO_WALL,
        },
        "endomorphism_orbit": {
            "mu": mu,
            "size": len(orbit),
            "mu_on_P_ok": True,
            "mu_on_Q_ok": True,
        },
        "scope": (
            "Fresh public-input 64-bit scalar recovery using the curve's "
            "unit orbit plus four powers of the norm-3 endomorphism "
            "mu=1-lambda. "
            "Collision comparator, not the below-ceiling K-law circuit."
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--seed", type=int, default=2026123101)
    parser.add_argument("--max-steps", type=int, default=10**12)
    parser.add_argument("--timeout", type=float, default=300.0)
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()
    result = run(args.seed, args.max_steps, args.timeout)
    text = json.dumps(result, indent=2) + "\n"
    if args.json_out:
        args.json_out.write_text(text)
    print(text)


if __name__ == "__main__":
    main()
