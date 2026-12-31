#!/usr/bin/env python3
"""Check that the capped S133 aggregate genuinely depends on the frame seed.

For fixed p67 K and fixed four forms, evaluate the 81-coordinate capped
S133 value tensor for every admissible value seed.  Count distinct rows and
their exact rank over F_p.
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
    capped = np.asarray(
        json.loads(
            (ROOT / "reports/s23-actual-s133-weight-matrix.json").read_text()
        )["s23_actual_s133_weight"]["weight"],
        dtype=np.int64,
    ) % P
    forms = np.asarray(
        [[37, 38], [35, 37], [23, 4], [4, 50]],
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
    flat_weight = capped.reshape(-1)
    sums = np.empty((len(seeds), 81), dtype=np.int64)
    order = [
        (j0 + 3 * j1 + 9 * j2 + 27 * j3, j0, j1, j2, j3)
        for j3 in range(3)
        for j2 in range(3)
        for j1 in range(3)
        for j0 in range(3)
    ]
    for index, j0, j1, j2, j3 in order:
        product = frames[addresses[:, 0], :, j0] * flat_weight[:, None] % P
        product = product * frames[addresses[:, 1], :, j1] % P
        product = product * frames[addresses[:, 2], :, j2] % P
        product = product * frames[addresses[:, 3], :, j3] % P
        sums[:, index] = product.sum(axis=0) % P

    unique_rows = len(np.unique(sums, axis=0))
    from flint import fmpz_mod_ctx, fmpz_mod_mat

    rank = int(fmpz_mod_mat(sums.tolist(), fmpz_mod_ctx(P)).rank())
    return {
        "task": "s38-capped-seed-dependence",
        "p": P,
        "r": R,
        "admissible_value_seeds": len(seeds),
        "distinct_capped_81_vectors": unique_rows,
        "rank_over_F_p": rank,
        "seed_independent": unique_rows == 1,
        "scope": (
            "Fixed-K fixed-forms p67 capped S133 aggregate over all "
            "admissible value seeds."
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
