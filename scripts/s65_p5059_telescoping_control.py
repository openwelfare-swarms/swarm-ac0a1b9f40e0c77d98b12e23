#!/usr/bin/env python3
"""High-degree rational telescoping control on the exact p5059 row."""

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
DEGREES = [2, 4, 6, 8, 10, 12, 16, 20, 24]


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
    affine = []
    for frame_value in frames:
        inverse = pow(int(frame_value[2]), -1, P)
        affine.append(
            (
                int(frame_value[0]) * inverse % P,
                int(frame_value[1]) * inverse % P,
            )
        )

    rows = {}
    for degree in DEGREES:
        columns = []
        for power_u in range(degree + 1):
            for power_v in range(degree + 1 - power_u):
                values = np.asarray(
                    [
                        pow(u, power_u, P) * pow(v, power_v, P) % P
                        for u, v in affine
                    ],
                    dtype=np.int64,
                )
                columns.append((np.roll(values, -1) - values) % P)
        columns.append(np.ones(R, dtype=np.int64))
        coefficient_matrix = np.column_stack(columns)
        coefficient_rank = base.rank_mod_p(coefficient_matrix)
        augmented_rank = base.rank_mod_p(
            np.column_stack([coefficient_matrix, row])
        )
        assert coefficient_rank == 3 * degree
        assert augmented_rank == 3 * degree + 1
        rows[str(degree)] = {
            "basis_columns": len(columns),
            "coefficient_rank": coefficient_rank,
            "augmented_rank": augmented_rank,
            "consistent": False,
        }

    result = {
        "task": "s65-p64-final-coefficients",
        "p": P,
        "r": R,
        "fixed_s": START,
        "cyclic_row_length": R,
        "tested_affine_degree_limits": DEGREES,
        "rank_rows": rows,
        "scope": (
            "Test E(h)=C+G(h+1)-G(h) for affine polynomials "
            "G(u,v) of total degree at most d. Through d=24, the "
            "difference space has rank 3d and the augmented E column "
            "raises the rank to 3d+1, so no supported rational telescope "
            "exists. This is a control, not an unrestricted lower bound."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
