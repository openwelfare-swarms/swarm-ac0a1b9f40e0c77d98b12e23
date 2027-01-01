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


def berlekamp_massey(sequence, p: int) -> int:
    connection = [1]
    previous = [1]
    length = 0
    shift = 1
    last_discrepancy = 1
    for position in range(len(sequence)):
        discrepancy = sequence[position]
        for index in range(1, length + 1):
            discrepancy = (
                discrepancy
                + connection[index] * sequence[position - index]
            ) % p
        if discrepancy == 0:
            shift += 1
            continue
        saved = connection[:]
        factor = discrepancy * pow(last_discrepancy, -1, p) % p
        if len(connection) < len(previous) + shift:
            connection += [0] * (len(previous) + shift - len(connection))
        for index in range(len(previous)):
            connection[index + shift] = (
                connection[index + shift] - factor * previous[index]
            ) % p
        if 2 * length <= position:
            length = position + 1 - length
            previous = saved
            last_discrepancy = discrepancy
            shift = 1
        else:
            shift += 1
    return length


def fiber_rank(name: str, p: int, r: int) -> dict:
    data = json.loads((TABLE_DIR / name).read_text())
    frames = np.asarray(data["F"], dtype=np.int64) % p
    derivatives = np.asarray(data["dF"], dtype=np.int64) % p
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
    recurrence_orders = [
        berlekamp_massey(
            [int(value) for value in fibers[:, column]], p
        )
        for column in range(81)
    ]
    derivative_ranks = []
    derivative_orders = []
    for channel in range(4):
        derived_fibers = np.zeros((r, 81), dtype=np.int64)
        for vertical in range(r):
            addresses = [
                (a * vertical + b * horizontal) % r for a, b in forms
            ]
            factors = [
                derivatives[addresses[index]]
                if index == channel
                else frames[addresses[index]]
                for index in range(4)
            ]
            tensor = np.einsum(
                "ni,nj,nk,nl->nijkl",
                *factors,
                optimize=True,
                dtype=np.int64,
            ).reshape(r, 81) % p
            derived_fibers[vertical] = tensor.sum(axis=0) % p
        derivative_ranks.append(
            rank_mod_prime(derived_fibers, p)
        )
        orders = [
            berlekamp_massey(
                [int(value) for value in derived_fibers[:, column]],
                p,
            )
            for column in range(81)
        ]
        derivative_orders.append([min(orders), max(orders)])
    return {
        "p": p,
        "r": r,
        "distinct_fibers": len({tuple(row) for row in fibers}),
        "rank": rank_mod_prime(fibers, p),
        "recurrence_order_min": min(recurrence_orders),
        "recurrence_order_max": max(recurrence_orders),
        "derivative_fiber_ranks": derivative_ranks,
        "derivative_recurrence_orders": derivative_orders,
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
    assert result["controls"][0]["recurrence_order_min"] == 36
    assert result["controls"][0]["recurrence_order_max"] == 37
    assert result["controls"][1]["recurrence_order_min"] == 175
    assert result["controls"][1]["recurrence_order_max"] == 175
    assert result["controls"][0]["derivative_fiber_ranks"] == [48, 71, 72, 72]
    assert result["controls"][1]["derivative_fiber_ranks"] == [81, 81, 81, 81]
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
