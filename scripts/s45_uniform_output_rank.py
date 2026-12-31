#!/usr/bin/env python3
"""Rank of the complete-period uniform 405-output family on p67."""

from __future__ import annotations

import argparse
import json
import sys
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


P = 67
R = 73
P_POINT = (2, 12)
Q_POINT = (25, 4)


def rank_mod(matrix: np.ndarray) -> int:
    A = np.asarray(matrix, dtype=object) % P
    if A.ndim == 1:
        A = A[:, None]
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
        inverse = pow(int(A[rank, column]), -1, P)
        A[rank] = A[rank] * inverse % P
        for i in range(rows):
            if i != rank and A[i, column]:
                A[i] = (A[i] - A[i, column] * A[rank]) % P
        rank += 1
        if rank == rows:
            break
    return rank


def run() -> dict:
    lift = qlift.QuotientNativeFrameLift(
        P, 0, 2, P_POINT, Q_POINT, R
    )
    frames = np.asarray(
        [lift._fdual(index, 0)[0] for index in range(R)],
        dtype=object,
    ) % P
    derivs = np.asarray(
        [lift._fdual(index, 0)[1] for index in range(R)],
        dtype=object,
    ) % P
    _, av, bv, aw, bw = qlift.fast_quat_basis(R)
    ss = np.arange(R, dtype=np.int64)[:, None]
    hh = np.arange(R, dtype=np.int64)[None, :]

    vectors = np.empty((R, 405), dtype=np.int64)
    for target in range(R):
        forms = [
            (
                (int(av[i]) + target * int(bv[i])) % R,
                (int(aw[i]) + target * int(bw[i])) % R,
            )
            for i in range(4)
        ]
        addrs = [
            (forms[i][0] * ss + forms[i][1] * hh) % R
            for i in range(4)
        ]
        for variation in range(5):
            rows = [
                derivs[addrs[i]] if variation and i == variation - 1
                else frames[addrs[i]]
                for i in range(4)
            ]
            tensor = (
                np.einsum(
                    "ijp,ijq,ijr,ijs->pqrs",
                    rows[0],
                    rows[1],
                    rows[2],
                    rows[3],
                    dtype=object,
                )
                .transpose(3, 2, 1, 0)
                .reshape(81)
                % P
            )
            channel = s27.k_order_to_product(
                [int(x) for x in tensor]
            )
            vectors[target, 81 * variation : 81 * (variation + 1)] = channel

    full_rank = rank_mod(vectors)
    derivative_rank = rank_mod(vectors[:, 81:])
    value_rank = rank_mod(vectors[:, :81])

    basis_indices = []
    current = []
    current_rank = 0
    for target in range(R):
        candidate = current + [vectors[target]]
        candidate_rank = rank_mod(np.asarray(candidate, dtype=object))
        if candidate_rank > current_rank:
            current = candidate
            current_rank = candidate_rank
            basis_indices.append(target)
            if current_rank == full_rank:
                break
    if current_rank != full_rank:
        raise AssertionError("failed to extract row basis")

    return {
        "task": "s45-uniform-output-rank",
        "p": P,
        "r": R,
        "target_rows": R,
        "full_405_rank": full_rank,
        "derivative_only_rank": derivative_rank,
        "value_only_rank": value_rank,
        "basis_target_indices": basis_indices,
        "scope": (
            "Exact F_67 rank of the complete-period uniform p67 target "
            "family; the p64 basis values still need to be computed."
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
