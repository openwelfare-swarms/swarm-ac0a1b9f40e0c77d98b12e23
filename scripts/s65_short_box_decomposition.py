#!/usr/bin/env python3
"""Exact base-64 box decomposition of the p64 selector deficit.

The selector corrections live on [r-Delta, r), equivalently on [0, Delta)
after reversing the interval.  In base 64,

    Delta = [8,39,63,22,11,47]_64.

This script decomposes [0, Delta) into disjoint mixed-radix boxes.  A box
fixes a prefix above one digit and lets that digit run over [0, d), with
all lower digits free in [0, 64).  The two-dimensional corner is the
Cartesian product of the one-dimensional box families.
"""

from __future__ import annotations

import json


R = 9223372043186831161
B = 9223371992530388337
DELTA = R - B


def to_base64(value: int) -> list[int]:
    out = []
    while value:
        out.append(value % 64)
        value //= 64
    return out


def prefix_boxes(digits: list[int]) -> list[dict]:
    """Disjoint cover of [0, digits) by positive mixed-radix boxes."""
    boxes = []
    prefix = 0
    top = len(digits) - 1
    for q in range(top, -1, -1):
        d = digits[q]
        unit = 64**q
        for digit_value in range(d):
            boxes.append({
                "fixed_prefix": prefix + digit_value * unit,
                "leading_digit_value": digit_value,
                "lowest_free_digit": q - 1,
                "free_lower_digits": q,
                "volume": unit,
            })
        prefix += d * unit
    assert prefix == sum(d * 64**q for q, d in enumerate(digits))
    return boxes


def main() -> None:
    digits = to_base64(DELTA)
    assert digits == [8, 39, 63, 22, 11, 47]
    boxes = prefix_boxes(digits)
    assert sum(box["volume"] for box in boxes) == DELTA
    assert len(boxes) == sum(digits) == 190

    # Exact disjointness: the boxes are ordered by the first digit at which
    # a number is smaller than Delta, so their mixed-radix prefix intervals
    # cannot overlap.  Verify endpoint ordering as an independent check.
    intervals = []
    for box in boxes:
        great = box["fixed_prefix"]
        stop = great + box["volume"]
        intervals.append((great, stop))
    intervals.sort()
    assert intervals[0][0] == 0
    for left, right in zip(intervals, intervals[1:]):
        assert left[1] == right[0]
    assert intervals[-1][1] == DELTA

    result = {
        "task": "s65-p64-final-coefficients",
        "r": R,
        "B": B,
        "Delta": DELTA,
        "delta_base64_digits": digits,
        "one_dimensional_boxes": len(boxes),
        "one_dimensional_box_volumes_sum": sum(
            b["volume"] for b in boxes
        ),
        "corner_product_boxes": len(boxes) ** 2,
        "boxes": boxes,
        "scope": (
            "Exact disjoint base-64 box cover of the short selector "
            "interval. No direct circuit below the gate ceiling is claimed."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
