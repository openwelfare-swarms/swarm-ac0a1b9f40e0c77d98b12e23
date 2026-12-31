#!/usr/bin/env python3
"""Check that the uniform complete-plane tensor depends only on K, not seed.

For fixed p67 K and fixed four linear forms, enumerate every admissible
value seed F(1) in F_p^3 and form the full 81-coordinate uniform plane sum

    S_seed = sum_{s,h in Z_r^2} tensor_i F(L_i(s,h)).

This distinguishes a K-invariant auxiliary uniform sum from the
target-bearing capped S133 signed weight.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [
    str(ROOT / "scripts"),
    str(ROOT / "artifacts/prime-field-formal-source"),
]

import s22_degree_five_single_terminal as s22  # noqa: E402
import s5_fourpoint_matrix_circuit as fp  # noqa: E402


P = 67
R = 73


def run() -> dict:
    k = np.asarray(fp.load_fixture("p67")["K"], dtype=np.int64) % P
    seeds, frames, _ = s22._p67_value_seeds(k)
    if len(seeds) != 1152:
        raise AssertionError(("unexpected admissible seed count", len(seeds)))

    forms = np.asarray(
        [
            [37, 38],
            [35, 37],
            [23, 4],
            [4, 50],
        ],
        dtype=np.int64,
    ) % R
    ss = np.arange(R, dtype=np.int64)[:, None]
    hh = np.arange(R, dtype=np.int64)[None, :]
    addresses = np.stack(
        [
            ((forms[i, 0] * ss + forms[i, 1] * hh) % R).reshape(-1)
            for i in range(4)
        ],
        axis=1,
    )
    nseeds = frames.shape[1]
    sums = np.empty((nseeds, 81), dtype=np.int64)
    monomial_order = [
        (j0 + 3 * j1 + 9 * j2 + 27 * j3, j0, j1, j2, j3)
        for j3 in range(3)
        for j2 in range(3)
        for j1 in range(3)
        for j0 in range(3)
    ]
    for index, j0, j1, j2, j3 in monomial_order:
        column = addresses[:, 0]
        product = frames[column, :, j0].copy()
        product = product * frames[addresses[:, 1], :, j1] % P
        product = product * frames[addresses[:, 2], :, j2] % P
        product = product * frames[addresses[:, 3], :, j3] % P
        sums[:, index] = product.sum(axis=0) % P

    unique = np.unique(sums, axis=0)
    if len(unique) != 1:
        raise AssertionError(("uniform sum depends on seed", len(unique)))
    expected = np.zeros(81, dtype=np.int64)
    nonzero_indices = [0, 13, 31, 37, 39, 80]
    expected_values = [27, 13, 13, 13, 13, 33]
    for index, value in zip(nonzero_indices, expected_values):
        expected[index] = value
    if not np.array_equal(unique[0], expected):
        raise AssertionError(("unexpected uniform tensor", unique[0].tolist()))

    return {
        "task": "s37-uniform-seed-invariance",
        "p": P,
        "r": R,
        "admissible_value_seeds": len(seeds),
        "distinct_uniform_81_vectors": len(unique),
        "nonzero_indices": nonzero_indices,
        "nonzero_values": expected_values,
        "scope": (
            "Fixed-K fixed-forms p67 invariance over all admissible "
            "value seeds; the uniform sum is an auxiliary K invariant."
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
