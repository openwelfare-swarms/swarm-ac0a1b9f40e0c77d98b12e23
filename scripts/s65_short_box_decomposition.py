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
import math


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


def compact_range_boxes(digits: list[int]) -> list[dict]:
    """Coarser disjoint cover: one range box per nonzero base-64 position."""
    boxes = []
    prefix = 0
    for q in range(len(digits) - 1, -1, -1):
        d = digits[q]
        if d:
            unit = 64**q
            boxes.append({
                "fixed_prefix": prefix,
                "leading_digit_range": [0, d],
                "free_lower_digits": q,
                "active_digits": q + 1,
                "support_masks_per_level": 1 << (q + 1),
                "volume": d * unit,
            })
        prefix += d * (64**q)
    assert prefix == sum(d * 64**q for q, d in enumerate(digits))
    return boxes


def ceil_cuberoot(value: int) -> int:
    if value <= 1:
        return value
    low, high = 1, 1 << ((value.bit_length() + 2) // 3 + 1)
    while low + 1 < high:
        mid = (low + high) // 2
        if mid * mid * mid >= value:
            high = mid
        else:
            low = mid
    return high


def shrinking_schedule(box_length: int) -> dict:
    """Formal two-coordinate shrinking bounds from the archive's proof."""
    d = 2
    w = 2 * box_length
    bounds = [w]
    while w > 432:
        # ceil(5 * w^(2/3)) is ceil_cuberoot(125 * w^2).
        w = ceil_cuberoot(125 * w * w)
        bounds.append(w)
    l = len(bounds) - 1
    b_values = [
        ceil_cuberoot(x) for x in bounds[:-1]
    ]
    return {
        "box_length": box_length,
        "d": d,
        "W_bounds": bounds,
        "shrinking_steps": l,
        "b_values": b_values,
        "m": 1 + d * (l + 1),
        "sign_expansion_upper": 3 ** (d * l),
    }


def mask_popcount_histogram(active_counts: list[int]) -> list[int]:
    max_active = max(active_counts)
    histogram = [0] * (max_active + 1)
    for active in active_counts:
        for bits in range(active + 1):
            histogram[bits] += math.comb(active, bits)
    return histogram


def histogram_product(a: list[int], b: list[int]) -> list[int]:
    out = [0] * (len(a) + len(b) - 1)
    for i, left in enumerate(a):
        for j, right in enumerate(b):
            out[i + j] += left * right
    return out


def main() -> None:
    digits = to_base64(DELTA)
    assert digits == [8, 39, 63, 22, 11, 47]
    boxes = prefix_boxes(digits)
    assert sum(box["volume"] for box in boxes) == DELTA
    assert len(boxes) == sum(digits) == 190
    compact = compact_range_boxes(digits)
    assert len(compact) == 6
    assert sum(box["volume"] for box in compact) == DELTA
    compact_intervals = [
        (box["fixed_prefix"], box["fixed_prefix"] + box["volume"])
        for box in compact
    ]
    for left, right in zip(compact_intervals, compact_intervals[1:]):
        assert left[1] == right[0]
    assert compact_intervals[0][0] == 0
    assert compact_intervals[-1][1] == DELTA
    schedules = [
        shrinking_schedule(box["volume"]) for box in compact
    ]
    r_digits = to_base64(R)
    assert r_digits == [57, 60, 55, 26, 57, 5, 0, 0, 0, 0, 8]
    full_axis_boxes = compact_range_boxes(r_digits)
    assert sum(box["volume"] for box in full_axis_boxes) == R
    short_mask_weight = sum(
        box["support_masks_per_level"] for box in compact
    )
    full_mask_weight = sum(
        box["support_masks_per_level"] for box in full_axis_boxes
    )
    support_levels = 6  # cap 64 -> 32 -> 16 -> 8 -> 4 -> 2 -> 1
    short_hist = mask_popcount_histogram(
        [box["active_digits"] for box in compact]
    )
    full_hist = mask_popcount_histogram(
        [box["active_digits"] for box in full_axis_boxes]
    )
    short_wht_weight = sum(
        box["active_digits"] * box["support_masks_per_level"]
        for box in compact
    )
    full_wht_weight = sum(
        box["active_digits"] * box["support_masks_per_level"]
        for box in full_axis_boxes
    )
    corner_wht = 2 * short_wht_weight * short_mask_weight
    strip_wht = (
        short_wht_weight * full_mask_weight
        + short_mask_weight * full_wht_weight
    )
    period_wht = 2 * full_wht_weight * full_mask_weight
    total_wht_per_level = 2 * strip_wht + corner_wht + period_wht
    total_wht = support_levels * total_wht_per_level
    corner_hist = histogram_product(short_hist, short_hist)
    strip_hist = histogram_product(short_hist, full_hist)
    period_hist = histogram_product(full_hist, full_hist)
    assert sum(short_hist) == short_mask_weight
    assert sum(full_hist) == full_mask_weight
    total_masks_per_level = (
        full_mask_weight**2
        + 2 * short_mask_weight * full_mask_weight
        + short_mask_weight**2
    )
    total_mask_level_records = support_levels * total_masks_per_level
    gate_budget = 1_138_695_161
    dense_readout = 19_845
    dense_22bit_sweep = 22 * (1 << 22)
    max_dense_sweeps = gate_budget // dense_22bit_sweep
    assert total_masks_per_level == (full_mask_weight + short_mask_weight) ** 2
    assert total_masks_per_level == 5_290_000
    assert total_mask_level_records == 31_740_000
    assert dense_22bit_sweep == 92_274_688
    assert max_dense_sweeps == 12
    assert 13 * dense_22bit_sweep == 1_199_570_944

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
        "compact_range_boxes": compact,
        "compact_corner_product_boxes": len(compact) ** 2,
        "compact_radix_width_sum": sum(
            1 << box["free_lower_digits"] for box in compact
        ),
        "compact_box_formal_schedules": schedules,
        "compact_corner_max_shrinking_steps": max(
            row["shrinking_steps"] for row in schedules
        ),
        "full_r_axis_range_boxes": full_axis_boxes,
        "support_directed_levels": support_levels,
        "support_mask_ledger": {
            "short_axis_masks_per_level": short_mask_weight,
            "full_axis_masks_per_level": full_mask_weight,
            "corner_masks_per_level": short_mask_weight**2,
            "corner_mask_level_records": support_levels * short_mask_weight**2,
            "strip_masks_per_level": short_mask_weight * full_mask_weight,
            "strip_mask_level_records": (
                support_levels * short_mask_weight * full_mask_weight
            ),
            "period_masks_per_level": full_mask_weight**2,
            "period_mask_level_records": (
                support_levels * full_mask_weight**2
            ),
            "short_axis_popcount_histogram": short_hist,
            "full_axis_popcount_histogram": full_hist,
            "corner_popcount_histogram": corner_hist,
            "strip_popcount_histogram": strip_hist,
            "period_popcount_histogram": period_hist,
            "all_components_masks_per_level": total_masks_per_level,
            "all_components_mask_level_records": total_mask_level_records,
            "gate_budget": gate_budget,
            "dense_readout_gates": dense_readout,
            "average_gate_allowance_per_mask_record": (
                (gate_budget - dense_readout) / total_mask_level_records
            ),
            "wht_scalar_array_charge_per_level": {
                "corner": corner_wht,
                "one_strip": strip_wht,
                "period": period_wht,
                "total_after_selector_decomposition": total_wht_per_level,
            },
            "wht_scalar_array_charge_all_levels": total_wht,
            "remaining_after_wht_and_readout": (
                gate_budget - total_wht - dense_readout
            ),
            "remaining_per_mask_record": (
                (gate_budget - total_wht - dense_readout)
                / total_mask_level_records
            ),
            "dense_22bit_sweep_gates": dense_22bit_sweep,
            "maximum_dense_sweeps_under_budget": max_dense_sweeps,
            "thirteen_sweep_excess": 13 * dense_22bit_sweep - gate_budget,
            "remaining_after_twelve_sweeps_and_readout": (
                gate_budget - 12 * dense_22bit_sweep - dense_readout
            ),
        },
        "scope": (
            "Exact disjoint base-64 box cover of the short selector "
            "interval. No direct circuit below the gate ceiling is claimed."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
