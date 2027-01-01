#!/usr/bin/env python3
"""Execute p64 value/tangent character actions used by the 19-orbit reduction."""

from __future__ import annotations

import json
from pathlib import Path

import sympy


ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
    data = json.loads(
        (
            ROOT
            / "artifacts/advisor-context/s15-fused-accumulator-rank"
            / "s15-p64-K-seed.json"
        ).read_text()
    )
    p, r = data["p"], data["r"]
    K = data["K"]
    F1 = list(map(lambda x: int(x) % p, data["F_seed"]))
    dF1 = list(map(lambda x: int(x) % p, data["dF_seed"]))
    F0 = [0, 0, 1]
    dF0 = [0, 1, 0]
    pairs = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]

    def v2(x):
        return [x[i] * x[j] % p for i, j in pairs]

    def dv2(x, dx):
        out = []
        for i, j in pairs:
            if i == j:
                out.append(2 * x[i] * dx[i] % p)
            else:
                out.append((dx[i] * x[j] + x[i] * dx[j]) % p)
        return out

    def kcol2(a, b):
        out = []
        for i in range(3):
            total = 0
            for m in range(6):
                for n in range(6):
                    coefficient = K[i][2][m][n]
                    if coefficient:
                        total += coefficient * a[m] * b[n]
            out.append(total % p)
        return out

    inv_f1_2 = pow(F1[2], -1, p)

    def extract_adjacent(tensor_col, tensor_dot_col):
        frame = [x * inv_f1_2 % p for x in tensor_col]
        derivative = [
            x * inv_f1_2 % p for x in tensor_dot_col
        ]
        return frame, derivative

    def frame_tangent(index):
        f0, df0, f1, df1 = F0[:], dF0[:], F1[:], dF1[:]
        for bit in bin(index % r)[2:]:
            def double(frame, tangent):
                value = kcol2(v2(frame), v2(frame))
                # Half-sum of K(dV,V) and K(V,dV).  In column 2 the
                # reflection symmetry makes the two terms equal, so the
                # ordered sum-factor variation is one K slice.
                derivative = kcol2(v2(frame), dv2(frame, tangent))
                return value, derivative

            values_double = [
                double(f0, df0),
                double(f1, df1),
            ]
            tensor = kcol2(v2(f1), v2(f0))
            tensor_dot = [
                (x + y) * half % p
                for x, y in zip(
                    kcol2(dv2(f1, df1), v2(f0)),
                    kcol2(v2(f1), dv2(f0, df0)),
                )
            ]
            middle = extract_adjacent(tensor, tensor_dot)
            if bit == "0":
                (f0, df0), (f1, df1) = values_double[0], middle
            else:
                (f0, df0), (f1, df1) = middle, values_double[1]
        return f0, df0

    root = int(sympy.sqrt_mod(-3, r))
    omega = (-1 + root) * pow(2, -1, r) % r
    rho = 2041472731235713554
    half = pow(2, -1, p)

    def mul(vector, diagonal):
        return [x * y % p for x, y in zip(vector, diagonal)]

    checked = 0
    for index in (1, 12345, r // 7, r - 9):
        value, tangent = frame_tangent(index)

        omega_value, omega_tangent = frame_tangent(omega * index % r)
        assert omega_value == mul(value, [1, rho, 1])
        assert omega_tangent == mul(
            tangent,
            [pow(rho, -1, p), 1, pow(rho, -1, p)],
        )
        checked += 1

        neg_value, neg_tangent = frame_tangent((-index) % r)
        assert neg_value == mul(value, [-1 % p, -1 % p, 1])
        assert neg_tangent == mul(tangent, [1, 1, -1 % p])
        checked += 1

    result = {
        "task": "s65-p64-final-coefficients",
        "p": p,
        "r": r,
        "rho": rho,
        "identity_checks": checked,
        "failures": 0,
        "omega_value_character": [1, "rho", 1],
        "omega_tangent_character": ["rho^-1", 1, "rho^-1"],
        "reflection_value": [-1, -1, 1],
        "reflection_tangent": [1, 1, -1],
        "scope": (
            "Executed the p64 K-law Lucas ladder with value and tangent "
            "states. Both the omega and reflection characters used in "
            "the 19-independent-scalar complete-period reduction pass."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
