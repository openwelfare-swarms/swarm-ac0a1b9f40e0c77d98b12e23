#!/usr/bin/env python3
"""Check an auxiliary [0,r)^2 radix decomposition and uniform p67 control.

The plane box [0,r)^2 is a disjoint union of 7 one-dimensional prefix boxes
in eleven base-64 digits; their Cartesian product is 49 plane boxes.
Reducing each box modulo r gives total residue weight one at every point.

This is a reference decomposition.  The uniform full-405 p67 control in
s42 shows that it is scalar-bearing through the four derivative channels.
The capped signed box sampled in s31 is a separate selector convention.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [
    str(ROOT / "scripts"),
    str(ROOT / "artifacts/prime-field-formal-source"),
]

P = 9223372037854778803
R = 9223372043186831161
BASE = 64
DIGITS = 11


def base_digits(value: int) -> list[int]:
    out = []
    for _ in range(DIGITS):
        out.append(value % BASE)
        value //= BASE
    return out


def one_dimensional_boxes(r: int) -> list[list[tuple[int, int]]]:
    """Disjoint digit intervals whose unions are [0,r)."""
    digits = base_digits(r)
    boxes: list[list[tuple[int, int]]] = []
    for position in range(DIGITS - 1, -1, -1):
        digit = digits[position]
        if digit == 0:
            continue
        intervals: list[tuple[int, int]] = [(0, BASE)] * DIGITS
        for higher in range(position + 1, DIGITS):
            intervals[higher] = (digits[higher], digits[higher] + 1)
        intervals[position] = (0, digit)
        boxes.append(intervals)
    return boxes


def box_volume(box: list[tuple[int, int]]) -> int:
    return math.prod(hi - lo for lo, hi in box)


def box_contains(box: list[tuple[int, int]], digits: list[int]) -> bool:
    return all(lo <= digit < hi for digit, (lo, hi) in zip(digits, box))


def verify_partition(r: int) -> dict:
    boxes = one_dimensional_boxes(r)
    volume = sum(box_volume(box) for box in boxes)
    if volume != r:
        raise AssertionError(("radix box volume", volume, r))
    samples = [
        0,
        1,
        r - 1,
        r // 2,
        r // 3,
        1234567890123456789 % r,
        R - 1,
    ]
    counts = []
    for residue in samples:
        digits = base_digits(residue)
        hits = sum(box_contains(box, digits) for box in boxes)
        if hits != 1:
            raise AssertionError(("sample is not in exactly one box", residue, hits))
        counts.append(hits)
    plane_boxes = len(boxes) ** 2
    return {
        "r": r,
        "r_base64_digits": base_digits(r),
        "one_dimensional_boxes": len(boxes),
        "plane_boxes": plane_boxes,
        "total_box_volume": volume,
        "sample_hits_sum": sum(counts),
        "sample_count": len(samples),
        "boxes": [
            [list(interval) for interval in box]
            for box in boxes
        ],
    }


def p67_uniform_control() -> dict:
    import s27_s7_generic_interface as s27

    prepull = s27.p67_separable_prepull_check(uniform=True)
    channels = prepull.pop("channels")
    recovered = s27.p67_scalar_recovery_from_s7(channels)
    return {
        "prepull": prepull,
        "scalar": recovered,
    }


def run() -> dict:
    partition = verify_partition(R)
    p67 = p67_uniform_control()
    if prepull_bad := p67["prepull"]["mismatches"]:
        raise AssertionError(("p67 uniform mismatches", prepull_bad))
    if p67["scalar"].get("t_hat") != 3 or not p67["scalar"].get("eq_ok"):
        raise AssertionError(("p67 uniform scalar control", p67["scalar"]))
    return {
        "task": "s34-uniform-target-boxes",
        "p64_partition": partition,
        "p67_uniform_control": p67,
        "scope": (
            "Auxiliary decomposition for [0,r)^2 and the uniform p67 "
            "full-405 scalar control; not a value-only target claim."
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
