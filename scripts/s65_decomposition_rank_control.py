#!/usr/bin/env python3
"""p67 rank control for the interval decomposition used by s65.

For normalized p67 forms, compute the exact 405-coordinate contribution of
every plane point.  Then test whether varying the endpoint of a short
interval admits a fixed low-dimensional output-channel compression.
"""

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


def rank_mod(matrix: np.ndarray, p: int) -> int:
    matrix = np.asarray(matrix, dtype=np.int64) % p
    rows, columns = matrix.shape
    rank = 0
    for column in range(columns):
        nonzero = np.nonzero(matrix[rank:, column])[0]
        if not len(nonzero):
            continue
        pivot = rank + int(nonzero[0])
        matrix[[rank, pivot]] = matrix[[pivot, rank]]
        inverse = pow(int(matrix[rank, column]), -1, p)
        matrix[rank] = matrix[rank] * inverse % p
        below = np.nonzero(matrix[rank + 1:, column])[0] + rank + 1
        if len(below):
            factors = matrix[below, column][:, None]
            matrix[below] = (
                matrix[below] - factors * matrix[rank]
            ) % p
        rank += 1
        if rank == rows:
            break
    return rank


def main() -> None:
    p, r = 67, 73
    data = json.loads(TABLE.read_text())
    frames = np.asarray(data["F"], dtype=np.int64) % p
    derivs = np.asarray(data["dF"], dtype=np.int64) % p
    forms = data["L_normalized"]

    points = np.asarray(
        [(s, h) for s in range(r) for h in range(r)],
        dtype=np.int64,
    )
    addresses = np.stack(
        [
            (a * points[:, 0] + b * points[:, 1]) % r
            for a, b in forms
        ],
        axis=1,
    )
    channels = []
    for channel in range(5):
        selected = []
        for factor in range(4):
            source = derivs if channel and factor == channel - 1 else frames
            selected.append(source[addresses[:, factor]])
        values = np.empty((len(points), 81), dtype=np.int64)
        for j0 in range(3):
            for j1 in range(3):
                for j2 in range(3):
                    for j3 in range(3):
                        index = j0 + 3 * j1 + 9 * j2 + 27 * j3
                        values[:, index] = (
                            selected[0][:, j0]
                            * selected[1][:, j1]
                            % p
                            * selected[2][:, j2]
                            % p
                            * selected[3][:, j3]
                            % p
                        )
        channels.append(values)
    contribution = np.concatenate(channels, axis=1).reshape(r, r, 405) % p

    period = contribution.sum(axis=(0, 1)) % p
    suffix_s = np.cumsum(
        contribution[::-1].sum(axis=1), axis=0
    )[::-1] % p
    suffix_h = np.cumsum(
        contribution[:, ::-1].sum(axis=0), axis=1
    )[:, ::-1] % p
    suffix_corner = np.cumsum(
        np.cumsum(contribution[::-1, ::-1], axis=0), axis=1
    )[::-1, ::-1] % p

    result = {
        "task": "s65-p64-final-coefficients",
        "control": "p67-r73-normalized-forms",
        "period_nonzero_coordinates": int(np.count_nonzero(period)),
        "suffix_strip_s_rank": rank_mod(suffix_s, p),
        "suffix_strip_h_rank": rank_mod(suffix_h, p),
        "suffix_corner_rank": rank_mod(
            suffix_corner.reshape(-1, 405), p
        ),
        "scope": (
            "The 405 output channels are already full rank as interval "
            "endpoints vary. The selector must be contracted before the "
            "final output is exposed; interval correction cannot be "
            "compressed by choosing a smaller fixed output-channel span."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
