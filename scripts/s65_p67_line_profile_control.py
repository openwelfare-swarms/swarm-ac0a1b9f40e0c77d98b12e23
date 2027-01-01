#!/usr/bin/env python3
"""Verify the advisor's root-free line-profile contraction for all 405 outputs."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
TABLE = (
    ROOT.parent
    / "majorplayer-chair/artifacts/finite-ring-tables-67-313-16693"
    / "table_67_73.json"
)
WEIGHT = ROOT / "reports/s23-actual-s133-weight-matrix.json"
P = 67
R = 73


def pair_square_zero(values, derivatives):
    return np.concatenate(
        [
            np.outer(values[0], values[1]).reshape(9),
            np.outer(derivatives[0], values[1]).reshape(9),
            np.outer(values[0], derivatives[1]).reshape(9),
        ]
    ) % P


def main() -> None:
    table = json.loads(TABLE.read_text())
    frames = np.asarray(table["F"], dtype=np.int64) % P
    derivatives = np.asarray(table["dF"], dtype=np.int64) % P
    forms = table["L_normalized"]
    weight = np.asarray(
        json.loads(WEIGHT.read_text())["s23_actual_s133_weight"]["weight"],
        dtype=np.int64,
    ) % P
    assert weight.shape == (R, R)

    profile_p = np.zeros((R + 1, R, 27), dtype=np.int64)
    profile_q = np.zeros((R + 1, R, 27), dtype=np.int64)
    total_p = np.zeros(27, dtype=np.int64)
    total_q = np.zeros(27, dtype=np.int64)
    direct = np.zeros((27, 27), dtype=np.int64)
    directions = np.arange(R, dtype=np.int64)

    for vertical in range(R):
        for horizontal in range(R):
            addresses = [
                (a * vertical + b * horizontal) % R for a, b in forms
            ]
            selected_frames = [frames[address] for address in addresses]
            selected_derivatives = [
                derivatives[address] for address in addresses
            ]
            p_vector = pair_square_zero(
                selected_frames[:2], selected_derivatives[:2]
            )
            q_vector = pair_square_zero(
                selected_frames[2:], selected_derivatives[2:]
            )
            coefficient = int(weight[vertical, horizontal])
            total_p = (total_p + p_vector) % P
            total_q = (total_q + coefficient * q_vector) % P
            direct = (
                direct + coefficient * np.outer(p_vector, q_vector)
            ) % P
            if horizontal == 0:
                profile_p[:R, vertical] = (
                    profile_p[:R, vertical] + p_vector
                ) % P
                profile_q[:R, vertical] = (
                    profile_q[:R, vertical] + coefficient * q_vector
                ) % P
            else:
                line_values = (
                    vertical + directions * horizontal
                ) % R
                profile_p[directions, line_values] = (
                    profile_p[directions, line_values] + p_vector
                ) % P
                profile_q[directions, line_values] = (
                    profile_q[directions, line_values]
                    + coefficient * q_vector
                ) % P
            profile_p[R, horizontal] = (
                profile_p[R, horizontal] + p_vector
            ) % P
            profile_q[R, horizontal] = (
                profile_q[R, horizontal] + coefficient * q_vector
            ) % P

    flat_p = profile_p.reshape((R + 1) * R, 27)
    flat_q = profile_q.reshape((R + 1) * R, 27)
    profile_matrix = flat_p.T @ flat_q % P
    line_result = (
        profile_matrix - np.outer(total_p, total_q)
    ) * pow(R, -1, P) % P

    selected = [
        (0, 0),
        (1, 0),
        (2, 0),
        (0, 1),
        (0, 2),
    ]
    mismatches = 0
    for left_block, right_block in selected:
        left_slice = slice(9 * left_block, 9 * (left_block + 1))
        right_slice = slice(9 * right_block, 9 * (right_block + 1))
        mismatches += int(
            np.count_nonzero(
                line_result[left_slice, right_slice]
                != direct[left_slice, right_slice]
            )
        )
    assert mismatches == 0
    print(json.dumps({
        "task": "s65-p64-final-coefficients",
        "p": P,
        "r": R,
        "projective_directions": R + 1,
        "selected_outputs": 5 * 81,
        "mismatches": mismatches,
        "scope": (
            "Advisor root-free line-profile identity executed on the "
            "actual p67 S133 selector for value and all four variations."
        ),
    }, indent=2))


if __name__ == "__main__":
    main()
