#!/usr/bin/env python3
"""Scaling boundary for the p67 rank-10 and 20-cross-ratio observations."""

from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
WREN = ROOT.parent / "wren-keel"
sys.path[:0] = [
    str(ROOT / "scripts"),
    str(ROOT / "artifacts/prime-field-formal-source"),
    str(WREN / "scripts"),
    str(WREN / "prototypes"),
]

import s4_quotientnative_lift as qlift  # noqa: E402
import s27_s7_generic_interface as s27  # noqa: E402


def cross_ratio_for_r(r: int) -> dict:
    _, av, bv, aw, bw = qlift.fast_quat_basis(r)

    def cross_ratio(t: int):
        forms = [
            (
                (int(av[i]) + t * int(bv[i])) % r,
                (int(aw[i]) + t * int(bw[i])) % r,
            )
            for i in range(4)
        ]

        def det(i: int, j: int) -> int:
            return (
                forms[i][0] * forms[j][1]
                - forms[i][1] * forms[j][0]
            ) % r

        denominator = det(0, 3) * det(1, 2) % r
        if denominator == 0:
            return None
        return det(0, 2) * det(1, 3) % r * pow(denominator, -1, r) % r

    counts = Counter(cross_ratio(t) for t in range(r))
    return {
        "r": r,
        "distinct_cross_ratios": len(counts),
        "fiber_size_histogram": dict(
            sorted(Counter(counts.values()).items())
        ),
        "equals_r_plus_7_over_4": len(counts) == (r + 7) // 4,
    }


def rank_mod(matrix: np.ndarray, p: int) -> int:
    A = np.asarray(matrix, dtype=object) % p
    rows, cols = A.shape
    rank = 0
    for column in range(cols):
        pivot = next(
            (i for i in range(rank, rows) if A[i, column]),
            None,
        )
        if pivot is None:
            continue
        A[[rank, pivot]] = A[[pivot, rank]]
        inverse = pow(int(A[rank, column]), -1, p)
        A[rank] = A[rank] * inverse % p
        for i in range(rows):
            if i != rank and A[i, column]:
                A[i] = (A[i] - A[i, column] * A[rank]) % p
        rank += 1
        if rank == rows:
            break
    return rank


def p313_rank_sample() -> dict:
    p = 313
    r = 349
    data = json.loads(
        (
            ROOT.parent
            / "majorplayer-chair/artifacts/finite-ring-tables-67-313-16693"
            / "table_313_349.json"
        ).read_text()
    )
    frames = np.asarray(data["F"], dtype=np.int64) % p
    derivs = np.asarray(data["dF"], dtype=np.int64) % p
    _, av, bv, aw, bw = qlift.fast_quat_basis(r)
    ss = np.arange(r, dtype=np.int64)[:, None]
    hh = np.arange(r, dtype=np.int64)[None, :]
    targets = list(range(r))
    vectors = np.empty((len(targets), 405), dtype=np.int64)
    for row, target in enumerate(targets):
        forms = [
            (
                (int(av[i]) + target * int(bv[i])) % r,
                (int(aw[i]) + target * int(bw[i])) % r,
            )
            for i in range(4)
        ]
        addrs = [
            (forms[i][0] * ss + forms[i][1] * hh) % r
            for i in range(4)
        ]
        for variation in range(5):
            selected = [
                derivs[addrs[i]]
                if variation and i == variation - 1
                else frames[addrs[i]]
                for i in range(4)
            ]
            tensor = (
                np.einsum(
                    "ijp,ijq,ijr,ijs->pqrs",
                    selected[0],
                    selected[1],
                    selected[2],
                    selected[3],
                    dtype=np.int64,
                )
                .transpose(3, 2, 1, 0)
                .reshape(81)
                % p
            )
            vectors[row, 81 * variation : 81 * (variation + 1)] = (
                s27.k_order_to_product([int(x) for x in tensor])
            )
    return {
        "p": p,
        "r": r,
        "sample_targets": len(targets),
        "sample_rank": rank_mod(vectors, p),
    }


def run() -> dict:
    crosses = [cross_ratio_for_r(r) for r in (13, 73, 349, 409)]
    if not all(row["equals_r_plus_7_over_4"] for row in crosses):
        raise AssertionError("cross-ratio count formula changed")
    p313 = p313_rank_sample()
    field_probe = s27.k_order_to_product([312] * 81)
    if field_probe != [312] * 81:
        raise AssertionError("k_order_to_product reduced a p313 field value")
    if p313["sample_rank"] != 10:
        raise AssertionError("p313 full output rank changed from 10")
    return {
        "task": "s46-rank-scale-boundary",
        "cross_ratio_scaling": crosses,
        "p313_rank_sample": p313,
        "k_order_field_preservation_312": True,
        "scope": (
            "The cross-ratio count scales as (r+7)/4, while the complete "
            "uniform 405 family retains exact rank 10 over all p313/r349 "
            "targets after fixing the hard-coded mod-67 reorder."
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()
    result = run()
    text = json.dumps(result, indent=2) + "\n"
    if args.json_out:
        args.json_out.write_text(text)
    print(text)


if __name__ == "__main__":
    main()
