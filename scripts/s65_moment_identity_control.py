#!/usr/bin/env python3
"""Verify the full-period fourfold moment-square identity on p67."""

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
import s27_s7_generic_interface as s27  # noqa: E402
import s30_s133_gmix_actual_p67 as s30  # noqa: E402


PAIRS = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]


def main() -> None:
    p, r, frames, derivs, forms = s27.p67_fixture()
    frames = np.asarray(frames, dtype=np.int64) % p
    K = np.asarray(fp.load_fixture("p67")["K"], dtype=np.int64) % p
    assert K.shape == (3, 3, 6, 6)

    moment = np.zeros((6,) * 4, dtype=np.int64)
    S = np.zeros(81, dtype=np.int64)
    for s in range(r):
        for h in range(r):
            addresses = [(a * s + b * h) % r for a, b in forms]
            feature_vectors = []
            tensor = np.array([1], dtype=np.int64)
            for address in addresses:
                x = frames[address]
                q = np.array(
                    [x[i] * x[j] % p for i, j in PAIRS],
                    dtype=np.int64,
                )
                feature_vectors.append(q)
                tensor = np.array(
                    [a * b % p for a in tensor for b in x],
                    dtype=np.int64,
                )
            # Use factor 3 fastest consistently for both vectors/tensors.
            values = np.empty(81, dtype=np.int64)
            cursor = 0
            for j0 in range(3):
                for j1 in range(3):
                    for j2 in range(3):
                        for j3 in range(3):
                            values[cursor] = tensor[
                                ((j0 * 3 + j1) * 3 + j2) * 3 + j3
                            ]
                            cursor += 1
            S = (S + values) % p
            moment = (
                moment
                + np.einsum(
                    "i,j,k,l->ijkl",
                    *feature_vectors,
                    dtype=np.int64,
                )
            ) % p

    B2 = np.einsum(
        "ijkl,abcd->ijklabcd", moment, moment
    ).reshape(1296, 1296)
    K_result = s30.apply_k4_to_b2(B2, K, p=p)
    square = np.outer(S, S) % p
    mismatches = int(np.count_nonzero((K_result - square) % p))
    assert mismatches == 0

    result = {
        "task": "s65-p64-final-coefficients",
        "control": "p67-r73-full-plane",
        "moment_shape": list(moment.shape),
        "moment_entries": int(moment.size),
        "output_square_shape": [81, 81],
        "S_support": int(np.count_nonzero(S)),
        "mismatches": mismatches,
        "scope": (
            "Full-period sum-square equals the fourfold K contraction of the "
            "degree-two moment sum. It reduces the terminal output to 1296 "
            "moment values but does not itself compute those values."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
