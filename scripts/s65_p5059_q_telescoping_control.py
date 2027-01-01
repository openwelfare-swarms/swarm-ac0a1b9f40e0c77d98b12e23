#!/usr/bin/env python3
"""Scan multiplicative telescopes E=C+G(h+1)-qG(h) on p5059."""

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
DEGREES = [2, 4, 6]


def monomial_columns(
    affine: np.ndarray, rows: np.ndarray, degree: int
) -> list[np.ndarray]:
    columns = []
    for power_u in range(degree + 1):
        for power_v in range(degree + 1 - power_u):
            if power_u == 0 and power_v == 0:
                continue
            columns.append(
                np.asarray(
                    [
                        pow(int(affine[index, 0]), power_u, P)
                        * pow(int(affine[index, 1]), power_v, P)
                        % P
                        for index in rows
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
    affine = np.empty((R, 2), dtype=np.int64)
    for index, frame_value in enumerate(frames):
        inverse = pow(int(frame_value[2]), -1, P)
        affine[index, 0] = int(frame_value[0]) * inverse % P
        affine[index, 1] = int(frame_value[1]) * inverse % P

    results = {}
    for degree in DEGREES:
        nonconstant = (degree + 2) * (degree + 1) // 2 - 1
        columns_count = 2 * nonconstant + 2
        # Any full-row solution must satisfy this smaller subsystem.
        sample = np.linspace(
            0, R - 1, columns_count + 3, dtype=np.int64
        )
        current = monomial_columns(affine, sample, degree)
        following = monomial_columns(
            affine, (sample + 1) % R, degree
        )
        ones = np.ones(len(sample), dtype=np.int64)
        target = row[sample]
        candidates = []
        for q in range(P):
            matrix = np.column_stack(
                following
                + [(-q * column) % P for column in current]
                + [ones]
            )
            coefficient_rank = base.rank_mod_p(matrix)
            augmented_rank = base.rank_mod_p(
                np.column_stack([matrix, target])
            )
            if coefficient_rank == augmented_rank:
                candidates.append(q)
        assert not candidates
        results[str(degree)] = {
            "nonconstant_monomials": nonconstant,
            "sample_rows": len(sample),
            "q_values_scanned": P,
            "sample_candidates": candidates,
        }

    result = {
        "task": "s65-p64-final-coefficients",
        "p": P,
        "r": R,
        "fixed_s": START,
        "tested_degrees": DEGREES,
        "degree_results": results,
        "scope": (
            "Necessary-subsystem scan for "
            "E(h)=C+G(h+1)-qG(h) with affine polynomial G. "
            "Every q in F_p was scanned. No candidate exists at "
            "degree2,4,6, so no full-row multiplicative telescope "
            "exists in those tested classes."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
