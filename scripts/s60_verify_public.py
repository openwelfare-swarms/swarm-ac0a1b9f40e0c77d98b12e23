#!/usr/bin/env python3
"""Independent public-data verification of the s60 scalar recovery."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def ec_add(p: int, left, right):
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    u, v = right
    if x == u:
        if (y + v) % p == 0:
            return None
        slope = 3 * x * x * pow(2 * y, -1, p) % p
    else:
        slope = (v - y) * pow((u - x) % p, -1, p) % p
    z = (slope * slope - x - u) % p
    return z, (slope * (x - z) - y) % p


def ec_mul(p: int, scalar: int, point):
    result = None
    cursor = point
    while scalar:
        if scalar & 1:
            result = ec_add(p, result, cursor)
        cursor = ec_add(p, cursor, cursor)
        scalar >>= 1
    return result


def on_curve(p: int, point) -> bool:
    x, y = point
    return (y * y - x * x * x - 2) % p == 0


def verify(report_path: Path) -> dict:
    report = json.loads(report_path.read_text())
    public = report["public_input"]
    p = int(public["p"])
    r = int(public["r"])
    base = tuple(map(int, public["P"]))
    target = tuple(map(int, public["Q"]))
    lam = int(public["lambda_r"])
    zeta = int(public["zeta_p"])
    t_hat = int(report["t_hat"])
    mu = (1 - lam) % r
    if not on_curve(p, base) or not on_curve(p, target):
        raise AssertionError("public point off curve")
    if ec_mul(p, t_hat, base) != target:
        raise AssertionError("[t_hat]P != Q")
    if ec_mul(p, t_hat + 1, base) == target:
        raise AssertionError("positive scalar control failed")
    if on_curve(p, (target[0] + 1, target[1])):
        raise AssertionError("off-curve negative control failed")
    lam_base = (zeta * base[0] % p, base[1])
    if ec_mul(p, lam, base) != lam_base:
        raise AssertionError("lambda action on P failed")
    neg_lam_base = (lam_base[0], (-lam_base[1]) % p)
    if ec_mul(p, mu, base) != ec_add(p, base, neg_lam_base):
        raise AssertionError("mu action on P failed")
    orbit = {
        sign * pow(lam, j, r) * pow(mu, k, r) % r
        for k in range(4)
        for j in range(3)
        for sign in (1, -1)
    }
    if len(orbit) != 24:
        raise AssertionError("endomorphism orbit size changed")
    return {
        "task": "s60-verify-public",
        "public_report": str(report_path),
        "p": p,
        "r": r,
        "t_hat": t_hat,
        "point_equation_ok": True,
        "scalar_plus_one_fails": True,
        "off_curve_target_fails": True,
        "mu": mu,
        "mu_on_P_ok": True,
        "orbit_size": len(orbit),
        "harness_secret_read": False,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--report",
        type=Path,
        default=ROOT / "reports/s60-quad-endomorphism-orbit-rho.json",
    )
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()
    result = verify(args.report)
    text = json.dumps(result, indent=2) + "\n"
    if args.json_out:
        args.json_out.write_text(text)
    print(text)


ROOT = Path(__file__).resolve().parents[1]


if __name__ == "__main__":
    main()
