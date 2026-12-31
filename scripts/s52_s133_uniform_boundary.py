#!/usr/bin/env python3
"""Separate the capped S133 selector from the complete-period target."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from flint import fmpz_mod_ctx, fmpz_mod_mat


ROOT = Path(__file__).resolve().parents[1]
CHAIR = ROOT.parent / "majorplayer-chair"
WREN = ROOT.parent / "wren-keel"
sys.path[:0] = [
    str(ROOT / "scripts"),
    str(ROOT / "artifacts/prime-field-formal-source"),
    str(WREN / "scripts"),
    str(WREN / "prototypes"),
]

import s4_p37_padded_prototype as proto  # noqa: E402
import s4_quotientnative_lift as qlift  # noqa: E402
import s27_s7_generic_interface as s27  # noqa: E402
import s51_uniform_ten_scalar_interface as s51  # noqa: E402


P = 67
R = 73


def capped_vector(
    target: int,
    frames: np.ndarray,
    derivs: np.ndarray,
    weight: np.ndarray,
) -> list[int]:
    _, av, bv, aw, bw = qlift.fast_quat_basis(R)
    ss = np.arange(R, dtype=np.int64)[:, None]
    hh = np.arange(R, dtype=np.int64)[None, :]
    forms = [
        (
            (int(av[i]) + target * int(bv[i])) % R,
            (int(aw[i]) + target * int(bw[i])) % R,
        )
        for i in range(4)
    ]
    addresses = [
        (forms[i][0] * ss + forms[i][1] * hh) % R
        for i in range(4)
    ]
    out: list[int] = []
    for variation in range(5):
        selected = [
            derivs[addresses[i]]
            if variation and i == variation - 1
            else frames[addresses[i]]
            for i in range(4)
        ]
        tensor = (
            np.einsum(
                "ij,ijp,ijq,ijr,ijs->pqrs",
                weight,
                selected[0],
                selected[1],
                selected[2],
                selected[3],
                dtype=np.int64,
            )
            .transpose(3, 2, 1, 0)
            .reshape(81)
            % P
        )
        out.extend(
            s27.k_order_to_product([int(x) for x in tensor])
        )
    return out


def flint_rank(matrix: np.ndarray) -> int:
    return int(
        fmpz_mod_mat(
            [[int(x) for x in row] for row in matrix],
            fmpz_mod_ctx(P),
        ).rank()
    )


def run() -> dict:
    data = json.loads(
        (
            CHAIR
            / "artifacts/finite-ring-tables-67-313-16693"
            / "table_67_73.json"
        ).read_text()
    )
    frames = np.asarray(data["F"], dtype=np.int64) % P
    derivs = np.asarray(data["dF"], dtype=np.int64) % P
    weight = np.asarray(
        json.loads(
            (ROOT / "reports/s23-actual-s133-weight-matrix.json").read_text()
        )["s23_actual_s133_weight"]["weight"],
        dtype=np.int64,
    ) % P
    _, _, hsv, _, _ = proto.stream._setup_hs_fast(P, 0, 2)
    hs = np.asarray(hsv, dtype=np.int64) % P

    capped = []
    uniform = []
    capped_zeros: set[int] = set()
    uniform_zeros: set[int] = set()
    for target in range(R):
        capped_row = capped_vector(target, frames, derivs, weight)
        uniform_row = s51.uniform_vector(
            target, frames, derivs, P, R
        )
        capped.append(capped_row)
        uniform.append(uniform_row)
        for row, destination in (
            (capped_row, capped_zeros),
            (uniform_row, uniform_zeros),
        ):
            F2, _labels, D, _dD = proto.contract_405_to_DdD(
                np.asarray(row, dtype=np.int64), P, hs
            )
            destination.add(
                sum(value == F2.zero() for value in D)
            )

    capped_matrix = np.asarray(capped, dtype=np.int64) % P
    uniform_matrix = np.asarray(uniform, dtype=np.int64) % P
    capped_support = int(
        np.count_nonzero(np.any(capped_matrix != 0, axis=0))
    )
    uniform_support = int(
        np.count_nonzero(np.any(uniform_matrix != 0, axis=0))
    )
    capped_rank = flint_rank(capped_matrix)
    uniform_rank = flint_rank(uniform_matrix)
    joined_rank = flint_rank(
        np.concatenate([capped_matrix, uniform_matrix], axis=1)
    )
    if (
        capped_rank,
        uniform_rank,
        joined_rank,
        capped_support,
        uniform_support,
        capped_zeros,
        uniform_zeros,
    ) != (
        73,
        10,
        73,
        405,
        70,
        {0, 1},
        {65},
    ):
        raise AssertionError(
            (
                "selector separation changed",
                capped_rank,
                uniform_rank,
                joined_rank,
                capped_support,
                uniform_support,
                sorted(capped_zeros),
                sorted(uniform_zeros),
            )
        )
    return {
        "task": "s52-s133-uniform-boundary",
        "p": P,
        "r": R,
        "targets": R,
        "capped_s133": {
            "rank": capped_rank,
            "support_union": capped_support,
            "D_zero_counts": sorted(capped_zeros),
        },
        "complete_period_uniform": {
            "rank": uniform_rank,
            "support_union": uniform_support,
            "D_zero_counts": sorted(uniform_zeros),
        },
        "joined_rank": joined_rank,
        "scope": (
            "The complete-period uniform family is a 10-dimensional "
            "subspace inside the rank-73 capped S133 family. The capped "
            "selector has full 405-coordinate support and is not covered "
            "by the ten-scalar uniform interface."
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
