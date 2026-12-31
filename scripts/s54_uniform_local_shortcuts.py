#!/usr/bin/env python3
"""Refute cheap target-local evaluations of the ten uniform scalars."""

from __future__ import annotations

import argparse
import json
import sys
from itertools import combinations_with_replacement, product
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

import s4_quotientnative_lift as qlift  # noqa: E402
import s27_s7_generic_interface as s27  # noqa: E402


REPS = (0, 80, 86, 88, 100, 134, 136, 152, 158, 160)


def load_frames(stem: str) -> tuple[int, int, np.ndarray, np.ndarray]:
    data = json.loads(
        (
            CHAIR
            / "artifacts/finite-ring-tables-67-313-16693"
            / f"table_{stem}.json"
        ).read_text()
    )
    p = int(data["p"])
    return (
        p,
        int(data["r"]),
        np.asarray(data["F"], dtype=np.int64) % p,
        np.asarray(data["dF"], dtype=np.int64) % p,
    )


def scalar_rows(
    count: int,
    frames: np.ndarray,
    derivs: np.ndarray,
    p: int,
    r: int,
) -> np.ndarray:
    _, av, bv, aw, bw = qlift.fast_quat_basis(r)
    ss = np.arange(r, dtype=np.int64)[:, None]
    hh = np.arange(r, dtype=np.int64)[None, :]
    rows = np.empty((count, len(REPS)), dtype=np.int64)
    for target in range(count):
        forms = [
            (
                (int(av[i]) + target * int(bv[i])) % r,
                (int(aw[i]) + target * int(bw[i])) % r,
            )
            for i in range(4)
        ]
        addresses = [
            (forms[i][0] * ss + forms[i][1] * hh) % r
            for i in range(4)
        ]
        channels: list[list[int]] = []
        for variation in range(5):
            selected = [
                derivs[addresses[i]]
                if variation and i == variation - 1
                else frames[addresses[i]]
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
            channels.append(
                s27.k_order_to_product([int(x) for x in tensor])
            )
        full = [value for channel in channels for value in channel]
        rows[target] = [full[rep] for rep in REPS]
    return rows % p


def flint_rank(matrix: np.ndarray, p: int) -> int:
    return int(
        fmpz_mod_mat(
            [[int(x) for x in row] for row in matrix],
            fmpz_mod_ctx(p),
        ).rank()
    )


def monomial_features(
    variables: np.ndarray,
    degree: int,
    p: int,
) -> np.ndarray:
    cols = []
    for powers in product(range(degree + 1), repeat=variables.shape[1]):
        if sum(powers) == 0 or sum(powers) > degree:
            continue
        values = np.ones(variables.shape[0], dtype=np.int64)
        for column, exponent in enumerate(powers):
            for _ in range(exponent):
                values = values * variables[:, column] % p
        cols.append(values)
    return np.stack(cols, axis=1) % p


def constant_recurrence_fits(rows: np.ndarray, p: int) -> list[dict]:
    output = []
    for order in range(1, 11):
        count = len(rows) - order
        A = np.asarray(
            [
                [
                    rows[t + offset, column]
                    for offset in range(order)
                ]
                for t in range(count)
                for column in range(rows.shape[1])
            ],
            dtype=np.int64,
        ) % p
        b = np.asarray(
            [rows[t + order, column] for t in range(count)
             for column in range(rows.shape[1])],
            dtype=np.int64,
        )
        rank_a = flint_rank(A, p)
        rank_ab = flint_rank(
            np.concatenate([A, b[:, None]], axis=1), p
        )
        output.append(
            {
                "order": order,
                "rank_A": rank_a,
                "rank_Ab": rank_ab,
                "fits": rank_a == rank_ab,
            }
        )
    return output


def run() -> dict:
    p67, r67, F67, D67 = load_frames("67_73")
    rows67 = scalar_rows(r67, F67, D67, p67, r67)
    p313, r313, F313, D313 = load_frames("313_349")
    rows313 = scalar_rows(100, F313, D313, p313, r313)

    frame67 = np.concatenate([F67, D67], axis=1) % p67
    frame313 = np.concatenate([F313, D313], axis=1) % p313
    degree2 = []
    for p, rows, frame in (
        (p67, rows67, frame67),
        (p313, rows313, frame313[:100]),
    ):
        X = monomial_features(frame, 2, p)
        degree2.append(
            {
                "p": p,
                "feature_rank": flint_rank(X, p),
                "joined_rank": flint_rank(
                    np.concatenate([X, rows], axis=1), p
                ),
                "output_rank": flint_rank(rows, p),
            }
        )

    recurrences = constant_recurrence_fits(rows67, p67)
    if any(
        row["feature_rank"] == row["joined_rank"]
        for row in degree2
    ):
        raise AssertionError(("degree-two frame span changed", degree2))
    if any(row["fits"] for row in recurrences):
        raise AssertionError(("constant recurrence appeared", recurrences))
    return {
        "task": "s54-uniform-local-shortcuts",
        "degree_two_frame_features": degree2,
        "p67_constant_recurrences": recurrences,
        "scope": (
            "The ten complete-period scalars are not in degree-two "
            "target-frame features and have no constant recurrence of "
            "order at most ten on p67."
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
