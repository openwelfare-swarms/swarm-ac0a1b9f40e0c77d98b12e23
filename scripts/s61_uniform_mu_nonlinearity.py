#!/usr/bin/env python3
"""Check whether multiplication by the curve endomorphism acts linearly."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from flint import fmpz_mod_ctx, fmpz_mod_mat


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import s51_uniform_ten_scalar_interface as s51  # noqa: E402


def run() -> dict:
    p, r, frames, derivs = s51.load_frames("67_73")
    rows = np.asarray(
        [
            [
                s51.uniform_vector(
                    target, frames, derivs, p, r
                )[rep]
                for rep, _positive, _negative in s51.TEN_GROUPS
            ]
            for target in range(1, r)
        ],
        dtype=np.int64,
    ) % p
    # On p67, lambda=64 maps P to (zeta*x,y) and mu=1-lambda has order 8.
    mu = (1 - 64) % r
    permuted = np.asarray(
        [rows[(mu * target - 1) % r] for target in range(1, r)],
        dtype=np.int64,
    ) % p
    context = fmpz_mod_ctx(p)

    def rank(matrix: np.ndarray) -> int:
        return int(
            fmpz_mod_mat(
                [[int(x) for x in row] for row in matrix],
                context,
            ).rank()
        )

    base_rank = rank(rows)
    joined_ranks = [
        rank(np.column_stack([rows, permuted[:, column]]))
        for column in range(rows.shape[1])
    ]
    if base_rank != 10 or any(value != 11 for value in joined_ranks):
        raise AssertionError(
            ("mu action unexpectedly linear", base_rank, joined_ranks)
        )
    return {
        "task": "s61-uniform-mu-nonlinearity",
        "p": p,
        "r": r,
        "mu": mu,
        "mu_order": 8,
        "uniform_rank": base_rank,
        "joined_ranks_by_output_column": joined_ranks,
        "linear_operator_exists": False,
        "scope": (
            "Multiplying targets by the curve endomorphism mu=1-lambda "
            "does not extend to a linear operator on the ten-dimensional "
            "p67 uniform output span."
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
