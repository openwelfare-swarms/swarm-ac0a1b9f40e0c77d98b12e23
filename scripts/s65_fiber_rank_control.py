#!/usr/bin/env python3
"""Rank of complete one-coordinate fiber sums for the actual p67/p313 frames."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
TABLE_DIR = (
    ROOT.parent
    / "majorplayer-chair/artifacts/finite-ring-tables-67-313-16693"
)


def rank_mod_prime(matrix: np.ndarray, p: int) -> int:
    work = matrix.copy() % p
    rank = 0
    for column in range(work.shape[1]):
        pivot = next(
            (
                row
                for row in range(rank, work.shape[0])
                if work[row, column]
            ),
            None,
        )
        if pivot is None:
            continue
        work[[rank, pivot]] = work[[pivot, rank]]
        work[rank] = (
            work[rank] * pow(int(work[rank, column]), -1, p)
        ) % p
        for row in range(work.shape[0]):
            if row != rank and work[row, column]:
                work[row] = (
                    work[row] - work[row, column] * work[rank]
                ) % p
        rank += 1
    return rank


def fiber_rank(name: str, p: int, r: int) -> dict:
    data = json.loads((TABLE_DIR / name).read_text())
    frames = np.asarray(data["F"], dtype=np.int64) % p
    forms = data["L_normalized"]
    horizontal = np.arange(r, dtype=np.int64)
    fibers = np.zeros((r, 81), dtype=np.int64)
    for vertical in range(r):
        addresses = [
            (a * vertical + b * horizontal) % r for a, b in forms
        ]
        tensor = np.einsum(
            "ni,nj,nk,nl->nijkl",
            frames[addresses[0]],
            frames[addresses[1]],
            frames[addresses[2]],
            frames[addresses[3]],
            optimize=True,
            dtype=np.int64,
        ).reshape(r, 81) % p
        fibers[vertical] = tensor.sum(axis=0) % p
    return {
        "p": p,
        "r": r,
        "distinct_fibers": len({tuple(row) for row in fibers}),
        "rank": rank_mod_prime(fibers, p),
    }


def main() -> None:
    result = {
        "task": "s65-p64-final-coefficients",
        "controls": [
            fiber_rank("table_67_73.json", 67, 73),
            fiber_rank("table_313_349.json", 313, 349),
        ],
        "scope": (
            "The complete one-coordinate fiber sum is neither constant nor "
            "bounded below the 81-coordinate output dimension at p313."
        ),
    }
    assert result["controls"][0]["rank"] == 48
    assert result["controls"][1]["rank"] == 81
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
