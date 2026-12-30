#!/usr/bin/env python3
"""Public-input Puzzle #70 interval gate.

The C solver receives only secp256k1 parameters, G, and the exposed Q.
The known scalar is applied only after the solver returns.
"""

from __future__ import annotations

import argparse
import json
import subprocess
import tempfile
import time
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "scripts/s24_puzzle70_interval.c"
P = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
G = (
    0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798,
    0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8,
)
Q = (
    0x90E6900A58D33393BC1097B5AED31F2E4E7CBD3E5466AF958665BC0121248483,
    0xD7319F127105F492FD15E009B103B4A83295722F28F07C95F9A5443EF8E77CE0,
)
KNOWN = 0x349B84B6431A6C4EF1
RANGE = (1 << 69, 1 << 70)


def ec_add(a, b):
    if a is None:
        return b
    if b is None:
        return a
    x1, y1 = a
    x2, y2 = b
    if x1 == x2:
        if (y1 + y2) % P == 0:
            return None
        slope = 3 * x1 * x1 * pow(2 * y1, P - 2, P) % P
    else:
        slope = (y2 - y1) * pow((x2 - x1) % P, P - 2, P) % P
    x3 = (slope * slope - x1 - x2) % P
    return x3, (slope * (x1 - x3) - y1) % P


def ec_mul(point, scalar):
    result = None
    cursor = point
    while scalar:
        if scalar & 1:
            result = ec_add(result, cursor)
        cursor = ec_add(cursor, cursor)
        scalar >>= 1
    return result


def compile_solver(directory: Path) -> Path:
    binary = directory / "s24_puzzle70_interval"
    subprocess.run(
        [
            "gcc",
            "-O3",
            "-march=native",
            "-pthread",
            str(SOURCE),
            "-o",
            str(binary),
        ],
        check=True,
    )
    return binary


def run(timeout: float) -> dict:
    with tempfile.TemporaryDirectory() as temp:
        binary = compile_solver(Path(temp))
        start = time.perf_counter()
        proc = subprocess.run(
            [str(binary), str(timeout)],
            capture_output=True,
            text=True,
            timeout=timeout + 30,
        )
        wall = time.perf_counter() - start
        if proc.returncode:
            raise RuntimeError(proc.stdout + proc.stderr)
        fields = {}
        for token in proc.stdout.split():
            if "=" in token:
                key, value = token.split("=", 1)
                fields[key] = value
        if fields.get("found") != "1":
            return {
                "found": False,
                "solver_inputs": {"p": hex(P), "G": list(map(hex, G)), "Q": list(map(hex, Q)), "range": list(map(hex, RANGE))},
                "wall_seconds": wall,
                "updates": int(fields.get("updates", "0")),
                "known_scalar_in_solver": False,
            }
        t_hat = int(fields["hex"], 16)
        public_ok = ec_mul(G, t_hat) == Q
        in_range = RANGE[0] <= t_hat < RANGE[1]
        known_ok = t_hat == KNOWN
        if not (public_ok and in_range and known_ok):
            raise AssertionError(
                ("Puzzle #70 verification failed", hex(t_hat), public_ok, in_range, known_ok)
            )
        return {
            "found": True,
            "solver_inputs": {
                "p": hex(P),
                "G": list(map(hex, G)),
                "Q": list(map(hex, Q)),
                "range": list(map(hex, RANGE)),
            },
            "known_scalar_in_solver": False,
            "t_hat_hex": hex(t_hat),
            "eq_G": public_ok,
            "in_range": in_range,
            "known_scalar_match": known_ok,
            "wall_seconds": wall,
            "updates": int(fields.get("updates", "0")),
        }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--timeout", type=float, default=14400.0)
    parser.add_argument("--check-known-ec", action="store_true")
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()
    result = {"task": "s24-puzzle70-interval"}
    if args.check_known_ec:
        result["known_ec_control"] = {
            "eq_G": ec_mul(G, KNOWN) == Q,
            "in_range": RANGE[0] <= KNOWN < RANGE[1],
            "known_scalar": hex(KNOWN),
        }
    result["gate"] = run(args.timeout)
    text = json.dumps(result, indent=2) + "\n"
    if args.json_out:
        args.json_out.write_text(text)
    print(text)


if __name__ == "__main__":
    main()
