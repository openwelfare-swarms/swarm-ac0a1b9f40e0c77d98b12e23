#!/usr/bin/env python3
"""Verify that the complete-period value output is independent of the seed."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [
    str(ROOT / "scripts"),
    str(ROOT / "artifacts/prime-field-formal-source"),
]

import s5_fourpoint_matrix_circuit as fp  # noqa: E402
import s22_degree_five_single_terminal as s22  # noqa: E402


def main() -> None:
    p, r = 67, 73
    K = np.asarray(fp.load_fixture("p67")["K"], dtype=np.int64) % p
    seeds, frames, _ = s22._p67_value_seeds(K)
    forms = [[1, 0], [0, 1], [7, 60], [60, 66]]
    support = [0, 13, 31, 37, 39, 80]
    coordinates = [
        [(index // (3**power)) % 3 for power in range(4)]
        for index in support
    ]
    outputs = np.zeros((len(seeds), len(support)), dtype=np.int64)
    for s in range(r):
        for t in range(r):
            addresses = [
                (a * s + b * t) % r for a, b in forms
            ]
            factors = [frames[address] for address in addresses]
            for q, digits in enumerate(coordinates):
                product = np.ones(len(seeds), dtype=np.int64)
                for factor in range(4):
                    product = (
                        product * factors[factor][:, digits[factor]]
                    ) % p
                outputs[:, q] = (outputs[:, q] + product) % p
    unique = np.unique(outputs, axis=0)
    assert unique.shape == (1, 6)
    assert unique[0].tolist() == [27, 13, 13, 13, 13, 33]

    # Orthogonal-design identity explaining gauge invariance.
    gram_sum = [0, 0, 0]
    for x, y in forms:
        gram_sum[0] = (gram_sum[0] + x * x) % r
        gram_sum[1] = (gram_sum[1] + x * y) % r
        gram_sum[2] = (gram_sum[2] + y * y) % r
    assert gram_sum == [0, 0, 0]

    result = {
        "task": "s65-p64-final-coefficients",
        "control": "p67-r73",
        "admissible_seeds_checked": len(seeds),
        "distinct_complete_period_value_vectors": len(unique),
        "complete_period_support_values": unique[0].tolist(),
        "form_gram_sum_mod_r": gram_sum,
        "scope": (
            "All admissible p67 K-law seeds produce the same complete-period "
            "value vector. Orthogonal sum of the four form outer products "
            "makes the quadratic frame gauge cancel. The p64 normalized "
            "forms satisfy the same identity, so its three independent "
            "complete-period value scalars depend only on K/forms, not seed."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
