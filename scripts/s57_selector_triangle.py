#!/usr/bin/env python3
"""Compare the three p67 selector conventions on exact 405 outputs."""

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


def weighted_vector(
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
        rows = [
            derivs[addresses[i]]
            if variation and i == variation - 1
            else frames[addresses[i]]
            for i in range(4)
        ]
        tensor = (
            np.einsum(
                "ij,ijp,ijq,ijr,ijs->pqrs",
                weight,
                rows[0],
                rows[1],
                rows[2],
                rows[3],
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


def summarize(
    vectors: np.ndarray,
    hs: np.ndarray,
) -> dict:
    matrix = np.asarray(vectors, dtype=np.int64) % P
    rank = int(
        fmpz_mod_mat(
            matrix.tolist(), fmpz_mod_ctx(P)
        ).rank()
    )
    support = int(
        np.count_nonzero(np.any(matrix != 0, axis=0))
    )
    zero_counts: set[int] = set()
    for row in matrix:
        F2, _labels, D, _dD = proto.contract_405_to_DdD(
            row, P, hs
        )
        zero_counts.add(
            sum(value == F2.zero() for value in D)
        )
    return {
        "rank": rank,
        "support_union": support,
        "D_zero_counts": sorted(zero_counts),
    }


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
    _, _, hsv, _, _ = proto.stream._setup_hs_fast(P, 0, 2)
    hs = np.asarray(hsv, dtype=np.int64) % P
    capped = np.asarray(
        json.loads(
            (ROOT / "reports/s23-actual-s133-weight-matrix.json").read_text()
        )["s23_actual_s133_weight"]["weight"],
        dtype=np.int64,
    ) % P

    quotient, remainder = divmod(64**11, R)
    low = np.asarray(
        [quotient + int(index < remainder) for index in range(R)],
        dtype=np.int64,
    ) % P
    literal = np.outer(low, low) % P

    families = {
        "uniform": [
            s51.uniform_vector(
                target, frames, derivs, P, R
            )
            for target in range(R)
        ],
        "literal_box": [
            weighted_vector(
                target, frames, derivs, literal
            )
            for target in range(R)
        ],
        "signed_s133": [
            weighted_vector(
                target, frames, derivs, capped
            )
            for target in range(R)
        ],
    }
    summaries = {
        name: summarize(vectors, hs)
        for name, vectors in families.items()
    }
    if summaries != {
        "uniform": {
            "rank": 10,
            "support_union": 70,
            "D_zero_counts": [65],
        },
        "literal_box": {
            "rank": 73,
            "support_union": 405,
            "D_zero_counts": [0, 2],
        },
        "signed_s133": {
            "rank": 73,
            "support_union": 405,
            "D_zero_counts": [0, 1],
        },
    }:
        raise AssertionError(("selector summaries changed", summaries))
    return {
        "task": "s57-selector-triangle",
        "p": P,
        "r": R,
        "selectors": summaries,
        "literal_half_weight": {
            "quotient": quotient,
            "remainder": remainder,
        },
        "scope": (
            "Only the constant complete-period selector is rank 10 and "
            "decoder-compatible. Both the literal box n(s)n(h) and the "
            "signed S133 selector have full rank 73 and full 405 support."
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
