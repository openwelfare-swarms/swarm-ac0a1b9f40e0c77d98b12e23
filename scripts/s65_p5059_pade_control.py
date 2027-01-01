#!/usr/bin/env python3
"""Rational-telescope Padé obstruction on the exact p5059 cyclic row."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "scripts")]

import s65_p5059_h0_rank_control as base  # noqa: E402
import s65_universal_K_small_family as universal  # noqa: E402


P = 5059
R = 5179
START = 4096
DEGREES = [1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 20]


def monomial_values(
    affine: list[tuple[int, int]], degree: int
) -> list[np.ndarray]:
    columns = []
    for power_u in range(degree + 1):
        for power_v in range(degree + 1 - power_u):
            columns.append(
                np.asarray(
                    [
                        pow(u, power_u, P)
                        * pow(v, power_v, P)
                        % P
                        for u, v in affine
                    ],
                    dtype=np.int64,
                )
            )
    return columns


def main() -> None:
    tensor = universal.signed_k_tensor()
    r, frame = universal.build_frame_map(P, tensor)
    assert r == R
    frames = [[0, 0, 1], frame(1)]
    inverse_seed = pow(frames[1][2], -1, P)
    for index in range(2, R):
        left, right = index // 2, (index + 1) // 2
        product = universal.act(
            universal.v2(frames[left], P),
            universal.v2(frames[right], P),
            tensor,
            P,
        )
        value = [product[column * 3 + 2] for column in range(3)]
        if index & 1:
            value = [entry * inverse_seed % P for entry in value]
        frames.append(value)

    def square_root(value: int) -> int | None:
        for root in range(R):
            if root * root % R == value % R:
                return root
        return None

    forms = None
    for c in range(R):
        d = square_root(-1 - c * c)
        if d is not None:
            forms = [[1, 0], [0, 1], [c, d], [d, (-c) % R]]
            break
    assert forms is not None

    row = np.asarray(
        [
            np.prod(
                [
                    frames[(a * START + b * h) % R][2]
                    for a, b in forms
                ]
            )
            % P
            for h in range(R)
        ],
        dtype=np.int64,
    )
    mean = int(row.sum() % P) * pow(R, -1, P) % P
    prefix = np.zeros(R, dtype=np.int64)
    for index in range(1, R):
        prefix[index] = (
            prefix[index - 1] + row[index - 1] - mean
        ) % P
    assert (prefix[-1] + row[-1] - mean) % P == 0

    affine = []
    for frame_value in frames:
        inverse = pow(int(frame_value[2]), -1, P)
        affine.append(
            (
                int(frame_value[0]) * inverse % P,
                int(frame_value[1]) * inverse % P,
            )
        )

    results = {}
    for degree in DEGREES:
        numerator = monomial_values(affine, degree)
        denominator = monomial_values(affine, degree)
        # Normalize the denominator constant coefficient to 1.
        columns = numerator + [
            (-prefix * column) % P for column in denominator[1:]
        ]
        matrix = np.column_stack(columns)
        coefficient_rank = base.rank_mod_p(matrix)
        augmented_rank = base.rank_mod_p(
            np.column_stack([matrix, prefix])
        )
        assert coefficient_rank == 6 * degree - 1
        assert augmented_rank == 6 * degree
        results[str(degree)] = {
            "unknowns": len(columns),
            "coefficient_rank": coefficient_rank,
            "augmented_rank": augmented_rank,
            "consistent": False,
            "rank_law": "coefficient=6d-1, augmented=6d",
        }

    result = {
        "task": "s65-p64-final-coefficients",
        "p": P,
        "r": R,
        "fixed_s": START,
        "cyclic_mean": mean,
        "tested_degrees": DEGREES,
        "rank_rows": results,
        "scope": (
            "Padé test for H(h)=P(u_h,v_h)/Q(u_h,v_h), equivalently "
            "E(h)=C+G(h+1)-G(h) for a rational G=P/Q on the curve. "
            "Through degree20 coefficient rank is 6d-1 and augmented "
            "rank is 6d, always inconsistent. This is a control, not an "
            "unrestricted lower bound."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
