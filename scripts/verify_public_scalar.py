#!/usr/bin/env python3
"""Independent clean-process verifier for a recovered scalar.

The verifier receives only public curve data, an interval and the candidate
scalar.  It reconstructs the point equation itself and does not need the
original secret or the producer process.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path


def parse_int(value: str) -> int:
    return int(value, 0)


def on_curve(point, p: int, a: int, b: int) -> bool:
    if point is None:
        return True
    x, y = point
    return (y * y - (x * x * x + a * x + b)) % p == 0


def ec_add(left, right, p: int, a: int):
    if left is None:
        return right
    if right is None:
        return left
    x1, y1 = left
    x2, y2 = right
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        slope = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        slope = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (slope * slope - x1 - x2) % p
    return x3, (slope * (x1 - x3) - y1) % p


def ec_mul(scalar: int, point, p: int, a: int):
    if scalar < 0:
        if point is None:
            return None
        point = (point[0], (-point[1]) % p)
        scalar = -scalar
    result = None
    cursor = point
    while scalar:
        if scalar & 1:
            result = ec_add(result, cursor, p, a)
        cursor = ec_add(cursor, cursor, p, a)
        scalar >>= 1
    return result


def verify(public: dict, candidate: int) -> dict:
    p = int(public["p"])
    a = int(public["a"])
    b = int(public["b"])
    g = (int(public["gx"]), int(public["gy"]))
    q = (int(public["qx"]), int(public["qy"]))
    lo = int(public["lo"])
    hi = int(public["hi"])
    r = int(public["r"]) if public.get("r") is not None else None

    g_on_curve = on_curve(g, p, a, b)
    q_on_curve = on_curve(q, p, a, b)
    reconstructed = ec_mul(candidate, g, p, a)
    range_ok = lo <= candidate < hi
    equation_ok = reconstructed == q
    plus_one_ok = ec_mul(candidate + 1, g, p, a) != q
    order_ok = None if r is None else ec_mul(r, g, p, a) is None
    corrupted = (q[0] + 1) % p, q[1]
    corrupted_rejected = not on_curve(corrupted, p, a, b)
    payload = {
        "p": str(p),
        "a": str(a),
        "b": str(b),
        "gx": str(g[0]),
        "gy": str(g[1]),
        "qx": str(q[0]),
        "qy": str(q[1]),
        "lo": str(lo),
        "hi": str(hi),
        "r": None if r is None else str(r),
        "candidate": str(candidate),
    }
    digest = hashlib.sha256(
        json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()
    return {
        "task": "verify-public-scalar",
        "input_sha256": digest,
        "g_on_curve": g_on_curve,
        "q_on_curve": q_on_curve,
        "range_ok": range_ok,
        "equation_[t]G=Q": equation_ok,
        "negative_[t+1]G!=Q": plus_one_ok,
        "order_[r]G=O": order_ok,
        "negative_corrupt_Q_off_curve": corrupted_rejected,
        "passed": bool(
            g_on_curve
            and q_on_curve
            and range_ok
            and equation_ok
            and plus_one_ok
            and (order_ok is not False)
            and corrupted_rejected
        ),
        "scope": (
            "Clean verifier input contains only public curve parameters, "
            "public interval, public target and the candidate scalar."
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--public-json", type=Path)
    parser.add_argument("--t", type=parse_int)
    parser.add_argument("--p", type=parse_int)
    parser.add_argument("--a", type=parse_int, default=0)
    parser.add_argument("--b", type=parse_int)
    parser.add_argument("--gx", type=parse_int)
    parser.add_argument("--gy", type=parse_int)
    parser.add_argument("--qx", type=parse_int)
    parser.add_argument("--qy", type=parse_int)
    parser.add_argument("--lo", type=parse_int)
    parser.add_argument("--hi", type=parse_int)
    parser.add_argument("--r", type=parse_int)
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()

    if args.public_json:
        public = json.loads(args.public_json.read_text())
    else:
        public = {
            "p": args.p,
            "a": args.a,
            "b": args.b,
            "gx": args.gx,
            "gy": args.gy,
            "qx": args.qx,
            "qy": args.qy,
            "lo": args.lo,
            "hi": args.hi,
            "r": args.r,
        }
    result = verify(public, args.t)
    text = json.dumps(result, indent=2) + "\n"
    if args.json_out:
        args.json_out.write_text(text)
    print(text)
    raise SystemExit(0 if result["passed"] else 1)


if __name__ == "__main__":
    main()
