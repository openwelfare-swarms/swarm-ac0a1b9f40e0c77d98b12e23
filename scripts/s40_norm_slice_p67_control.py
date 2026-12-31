#!/usr/bin/env python3
"""Verify the norm-slice factorization against the independent p67 weight.

Recompute the eleven-digit half distribution M_a(s) used by s23, then form

    g(s,h) = sum_{a+b <= 90,112} M_a(s) M_b(h) = M^T P M

and compare every entry with the existing p67 S133 signed weight.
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

import s23_actual_s133_weight as s23  # noqa: E402


def half_distribution() -> np.ndarray:
    groups = []
    for weight, count in zip(s23.WEIGHTS, s23.COUNTS):
        single = s23._single_digit(weight)
        single_fft = s23._fft2(single)
        current = single
        for _ in range(1, count):
            current = s23._conv_fft(
                s23._fft2(current), single_fft
            )[:, : s23.CAP + 1]
        groups.append(current)
    half = groups[0]
    for group in groups[1:]:
        half = s23._conv_fft(
            s23._fft2(half), s23._fft2(group)
        )[:, : s23.CAP + 1]
    return half % s23.P


def run() -> dict:
    half = half_distribution().astype(np.int64)
    # cum[h,j] = sum_{b <= j} half[h,b].
    cumulative = np.cumsum(half, axis=1, dtype=np.int64) % s23.P
    reversed_cumulative = cumulative[:, ::-1]
    reconstructed = (
        half @ reversed_cumulative.T
    ) % s23.P
    stored = np.asarray(
        json.loads(
            (ROOT / "reports/s23-actual-s133-weight.json").read_text()
        )["s23_actual_s133_weight"]["weight"],
        dtype=np.int64,
    ) % s23.P
    mismatches = int(np.count_nonzero(reconstructed != stored))
    if mismatches:
        raise AssertionError(("norm-slice weight mismatch", mismatches))
    return {
        "task": "s40-norm-slice-p67-control",
        "p": s23.P,
        "r": s23.R,
        "cap": s23.CAP,
        "half_shape": list(half.shape),
        "weight_entries": int(stored.size),
        "mismatches": mismatches,
        "factorization": "g = M^T P M with P_{ab}=1[a+b<=90112]",
        "scope": (
            "Actual p67 eleven-digit half distribution and the exact "
            "norm-slice factorization of the S133 veto weight."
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
