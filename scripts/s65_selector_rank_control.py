#!/usr/bin/env python3
"""Rank and active-row control for the collapsed p64 selector.

The c_R-collapsed selector is the outer product n(s)n(h), which has rank
one but a dense factor vector: every row has weight 7 or 8.  Thus rank
compression does not reduce the number of active frame rows.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]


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


def main() -> None:
    p67, r67, cutoff = 67, 73, 55
    n67 = np.array([1 + int(t < cutoff) for t in range(r67)], dtype=np.int64)
    collapsed67 = np.outer(n67, n67) % p67
    actual = json.loads(
        (ROOT / "reports/s23-actual-s133-weight-matrix.json").read_text()
    )["s23_actual_s133_weight"]
    actual67 = np.asarray(actual["weight"], dtype=np.int64) % p67

    p64, r64 = 9223372037854778803, 9223372043186831161
    cutoff64 = 9223371992530388337
    # Dense factor vector is piecewise constant: 8 on [0,B), 7 on [B,r).
    active_rows64 = r64
    distinct_weights64 = [7, 8]

    result = {
        "task": "s65-p64-final-coefficients",
        "p67_control": {
            "collapsed_n_outer_product_rank": rank_mod(collapsed67, p67),
            "actual_signed_s133_rank": rank_mod(actual67, p67),
            "collapsed_active_rows": int(np.count_nonzero(n67)),
            "r": r67,
        },
        "p64": {
            "collapsed_selector": "n(s)n(h), rank 1",
            "r": r64,
            "B": cutoff64,
            "active_rows": active_rows64,
            "active_row_fraction": active_rows64 / r64,
            "weight_values": distinct_weights64,
        },
        "consequence": (
            "Rank-one factorization of the collapsed selector still has a "
            "dense factor vector with r active rows. Independent row-frame "
            "evaluation cannot cover all r rows; the direct graph must "
            "aggregate frame values algebraically or in blocks."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
