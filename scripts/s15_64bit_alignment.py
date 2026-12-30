#!/usr/bin/env python3
"""Generalized alignment for the actual 64-bit normalized four-form frame."""

from __future__ import annotations

import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
P = 9223372037854778803
R = 9223372043186831161
L_RAW = (
    (6917529032390123371, 2305843010797016432),
    (6917529032389814729, 6917529032390123371),
    (8316572245822315116, 9100319073661129979),
    (9100319073661129979, 906799797364516045),
)


def normalize_forms(L):
    a, b = L[0]
    c, d = L[1]
    det = (a * d - b * c) % R
    inv = pow(det, -1, R)
    N = ((d * inv % R, -b * inv % R), (-c * inv % R, a * inv % R))
    return [
        ((u * N[0][0] + v * N[1][0]) % R,
         (u * N[0][1] + v * N[1][1]) % R)
        for u, v in L
    ]


def primitive_cube_root(n: int) -> tuple[int, int]:
    for a in range(2, 100):
        root = pow(a, (n - 1) // 3, n)
        if root != 1 and pow(root, 3, n) == 1:
            return root, root * root % n
    raise AssertionError("no primitive cube root found")


def main() -> None:
    Ln = normalize_forms(L_RAW)
    c, d = Ln[2]
    assert Ln[0] == (1, 0) and Ln[1] == (0, 1)
    assert Ln[3] == (d, (-c) % R)
    assert (c * c + d * d) % R == R - 1

    # Universal choice: lambda=1, mu solves
    # 1 + lambda*mu + (lambda - mu)*d = 0.
    lam = 1
    mu = (-(1 + lam * d) * pow((lam - d) % R, -1, R)) % R
    inv2 = pow(2, -1, R)

    def half(x, y):
        return (x * inv2 % R, y * inv2 % R)

    u = half((1 + lam * d) % R, (-lam * c) % R)
    v = half((1 - lam * d) % R, (lam * c) % R)
    w = half(mu * c % R, (1 + mu * d) % R)
    z = half((-mu * c) % R, (1 - mu * d) % R)
    assert (1 + lam * mu + (lam - mu) * d) % R == 0
    det = (v[0] * w[1] - v[1] * w[0]) % R
    assert det != 0 and det == (1 + mu) * inv2 % R

    A = (-lam * c) * pow((1 - mu * d) % R, -1, R) % R
    assert (u[0], u[1]) == (A * z[0] % R, A * z[1] % R)

    B = (z[0] * w[1] - z[1] * w[0]) * pow(det, -1, R) % R
    C = (v[0] * z[1] - v[1] * z[0]) * pow(det, -1, R) % R
    assert (z[0], z[1]) == (
        (B * v[0] + C * w[0]) % R,
        (B * v[1] + C * w[1]) % R,
    )

    # The normalized forms retain the 24-element signed/scalar stabilizer.
    omega, omega2 = primitive_cube_root(R)
    allowed = []
    for j in range(4):
        for sg in (1, -1):
            for scale in (1, omega, omega2):
                allowed.append(
                    (sg * scale * Ln[j][0] % R,
                     sg * scale * Ln[j][1] % R)
                )
    allowed = list(dict.fromkeys(allowed))
    matrices = []
    for a, b in allowed:
        for cc, dd in allowed:
            if (a * dd - b * cc) % R == 0:
                continue
            if all(
                ((x * a + y * cc) % R, (x * b + y * dd) % R) in allowed
                for x, y in Ln
            ):
                matrices.append((a, b, cc, dd))
    matrices = sorted(set(matrices))
    assert len(matrices) == 24

    # The original p67 special case is recovered by (lambda,mu)=(8,64).
    p67_c, p67_d = 7, 60
    assert (p67_c * p67_c + p67_d * p67_d) % 73 == 72
    assert (8 * 8) % 73 == 64
    assert (1 + 8 * 64 + (8 - 64) * p67_d) % 73 == 0

    result = {
        "p": P,
        "r": R,
        "normalized_forms": Ln,
        "c": c,
        "d": d,
        "conic_identity": (c * c + d * d) % R == R - 1,
        "general_alignment": {
            "lambda": lam,
            "mu": mu,
            "equation": "1 + lambda*mu + (lambda-mu)*d = 0",
            "u": u,
            "v": v,
            "w": w,
            "z": z,
            "A": A,
            "B": B,
            "C": C,
            "det_v_w": det,
            "u_is_A_z": True,
            "z_is_B_v_plus_C_w": True,
            "all_nonzero": all(value != 0 for value in (mu, A, B, C, det)),
        },
        "signed_scalar_stabilizer_order": len(matrices),
        "p67_special_case": {
            "lambda": 8,
            "mu": 64,
            "condition_matches": True,
        },
    }
    text = json.dumps(result, indent=2) + "\n"
    out = ROOT / "reports/s15-64bit-alignment.json"
    out.write_text(text)
    print(text)


if __name__ == "__main__":
    main()
