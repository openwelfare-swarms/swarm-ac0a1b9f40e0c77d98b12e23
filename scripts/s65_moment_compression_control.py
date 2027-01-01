#!/usr/bin/env python3
"""Symmetry support and unfolding ranks of the full-period moment tensor."""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [
    str(ROOT / "scripts"),
    str(ROOT / "artifacts/prime-field-formal-source"),
]

import s27_s7_generic_interface as s27  # noqa: E402


PAIRS = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]


def rank_mod(matrix: np.ndarray, p: int) -> int:
    matrix = np.asarray(matrix, dtype=np.int64) % p
    rows, columns = matrix.shape
    rank = 0
    for column in range(columns):
        nz = np.nonzero(matrix[rank:, column])[0]
        if not len(nz):
            continue
        pivot = rank + int(nz[0])
        matrix[[rank, pivot]] = matrix[[pivot, rank]]
        inv = pow(int(matrix[rank, column]), -1, p)
        matrix[rank] = matrix[rank] * inv % p
        below = np.nonzero(matrix[rank + 1:, column])[0] + rank + 1
        if len(below):
            matrix[below] = (
                matrix[below] - matrix[below, column][:, None] * matrix[rank]
            ) % p
        rank += 1
        if rank == rows:
            break
    return rank


def grade(index: int) -> tuple[int, int]:
    return (
        int(index % 3 < 2) ^ int(index >= 3),
        (int(index % 3 == 1) - int(index >= 3)) % 3,
    )


def main() -> None:
    p, r, frames, derivs, forms = s27.p67_fixture()
    frames = np.asarray(frames, dtype=np.int64) % p
    moment = np.zeros((6,) * 4, dtype=np.int64)
    for s in range(r):
        for h in range(r):
            addresses = [(a * s + b * h) % r for a, b in forms]
            features = []
            for address in addresses:
                x = frames[address]
                features.append(
                    np.array(
                        [x[i] * x[j] % p for i, j in PAIRS],
                        dtype=np.int64,
                    )
                )
            moment = (
                moment
                + np.einsum(
                    "i,j,k,l->ijkl", *features, dtype=np.int64
                )
            ) % p

    nonzero = [
        list(map(int, index))
        for index in np.argwhere(moment)
    ]
    support_hash = hashlib.sha256(
        json.dumps(nonzero, separators=(",", ":")).encode()
    ).hexdigest()

    # Quadratic component grade is the sum of the two frame grades.
    quadratic_grades = []
    for i, j in PAIRS:
        gi, gj = grade(i), grade(j)
        quadratic_grades.append(
            ((gi[0] + gj[0]) % 2, (gi[1] + gj[1]) % 3)
        )
    grade_support = []
    for a in range(6):
        for b in range(6):
            for c in range(6):
                for d in range(6):
                    even = (
                        quadratic_grades[a][0]
                        + quadratic_grades[b][0]
                        + quadratic_grades[c][0]
                        + quadratic_grades[d][0]
                    ) % 2
                    third = (
                        quadratic_grades[a][1]
                        + quadratic_grades[b][1]
                        + quadratic_grades[c][1]
                        + quadratic_grades[d][1]
                    ) % 3
                    if (even, third) == (0, 0):
                        grade_support.append((a, b, c, d))
    assert len(grade_support) == 217
    assert len(nonzero) == 193
    assert all(tuple(index) in set(grade_support) for index in nonzero)

    unfolding_ranks = {}
    for permutation in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
        rank = rank_mod(
            moment.transpose(permutation).reshape(36, 36), p
        )
        unfolding_ranks[str(permutation)] = rank

    result = {
        "task": "s65-p64-final-coefficients",
        "control": "p67-r73-full-plane",
        "moment_entries": 1296,
        "symmetry_grade_support_upper_bound": len(grade_support),
        "actual_nonzero_support": len(nonzero),
        "support_sha256": support_hash,
        "pair_unfolding_ranks_36x36": unfolding_ranks,
        "scope": (
            "The equal-character scalar symmetry cuts the 1296-entry "
            "quadratic moment tensor to at most 217 coordinates (193 in "
            "the p67 control). Pair unfoldings have rank 25. This is a "
            "structural compression of the full-period moment, not a "
            "field-gate construction."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
