#!/usr/bin/env python3
"""Exact target-aware S133 shortest-only depth after c_R branch cancellation.

The S133 signed support is

    x_0,...,x_21 in [0,63] union [129,192],
    sum_{i=0}^{21} x_i^2 <= 90,112,

plus the mark z_* = 1 with weight 16,384.

Therefore the largest selected T-degree N(2x) - mu(delta) at delta=0 is
4*(16,384 + 90,112) = 425,984.  The shortest-only uniform depth condition
from the ordered-depth context is 4*2^k > H_target, whose least solution
is k=17 (D=131,072).  This is below the old H-table depth k=26 and the
naive even-prepull depth k=24.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
MARK_WEIGHT = 16_384
DIGIT_COUNT = 22
DIGIT_CAP = 22 * 64 * 64
FULL_SCHEDULE_H = 191_758_336


def least_depth(h_target: int) -> dict:
    k = 0
    while 4 * (1 << k) <= h_target:
        k += 1
    return {
        "k": k,
        "top_D": 1 << k,
        "four_times_domain": 4 * (1 << k),
        "previous_domain": 4 * (1 << (k - 1)) if k else None,
        "top_child_cutoff_floor": h_target // (1 << k),
        "top_child_nonzero_degree_floor": 4,
    }


def run() -> dict:
    max_digit_norm2 = 4 * DIGIT_CAP
    max_mark_norm2 = 4 * MARK_WEIGHT
    h_target = max_digit_norm2 + max_mark_norm2
    depth = least_depth(h_target)
    even_depth = depth["k"] + (depth["k"] % 2)
    if not (
        depth["four_times_domain"] > h_target
        and depth["previous_domain"] <= h_target
        and depth["top_child_cutoff_floor"] < 4
    ):
        raise AssertionError(("shortest-only depth failed", depth))
    full_depth = least_depth(FULL_SCHEDULE_H)
    return {
        "task": "s35-s133-depth-reduction",
        "inputs": {
            "digit_count": DIGIT_COUNT,
            "digit_squared_norm_cap": DIGIT_CAP,
            "mark_weight": MARK_WEIGHT,
            "mark_value": 1,
            "full_schedule_H": FULL_SCHEDULE_H,
        },
        "bounds": {
            "max_digit_N2": max_digit_norm2,
            "max_mark_N2": max_mark_norm2,
            "target_H": h_target,
        },
        "target_aware_depth": depth,
        "rank_one_pullback_even_depth": {
            "k": even_depth,
            "top_D": 1 << even_depth,
            "four_times_domain": 4 * (1 << even_depth),
            "top_child_cutoff_floor": h_target // (1 << even_depth),
            "top_child_nonzero_degree_floor": 4,
        },
        "old_full_H_depth": full_depth,
        "old_even_prepull_depth": 24,
        "degree_reduction_vs_full": (1 << full_depth["k"]) // depth["top_D"],
        "degree_reduction_vs_even_prepull": (1 << 24) // depth["top_D"],
        "even_prepull_degree_reduction": (1 << 24) // (1 << even_depth),
        "cr_residual_units_H_prime": 22,
        "cr_residual_units_are_not_final_T_cutoff": True,
        "scope": (
            "Exact shortest-only depth for the actual capped S133 signed "
            "support. It does not by itself charge the remaining global sum."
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
