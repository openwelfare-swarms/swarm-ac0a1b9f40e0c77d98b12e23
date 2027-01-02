#!/usr/bin/env python3
"""s70: exact Puzzle #70 selector/aggregation cost and obstruction.

The real target is secp256k1 Puzzle #70: scalar interval [2^69, 2^70).
This script computes the exact current-formulation selector, the post-H0
character-tree cost for that selector, and the explicit H0 input cost
lower bound.  It shows that the post-H0 transform fits below the measured
plain-affine budget, while explicit H0 enumeration does not.
"""

from __future__ import annotations

import json
import math
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

# secp256k1 public data
P = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
R = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
INTERVAL = (1 << 69, 1 << 70)
BUDGET = 20_958_540_544  # measured plain-affine updates, s66

# p64 control constants from the committed handoff
P64 = 9223372037854778803
R64 = 9223372043186831161
P64_H0_EXPLICIT = 117227276141327195962565270095333650830921
P64_POST_H0_LEDGER = 1_099_902_339
P64_CEILING = 1_138_695_161


def monomial_exponents(degree: int) -> list[tuple[int, int, int]]:
    return [
        (a, b, degree - a - b)
        for a in range(degree + 1)
        for b in range(degree - a + 1)
    ]


def degree_edge_charge(degree: int) -> int:
    """Replicates the committed p64 conservative four-form edge charge."""
    m = (degree + 2) * (degree + 1) // 2
    exponents = monomial_exponents(degree)
    value_multiplies = 3 * max(0, degree - 1)
    derivative_multiplies = 6 * max(0, degree - 1)
    derivative_adds = 3 * max(0, degree - 1)
    for exponent in exponents:
        nonzero = sum(value > 0 for value in exponent)
        if nonzero == 2:
            value_multiplies += 1
            derivative_multiplies += 2
            derivative_adds += 1
        elif nonzero == 3:
            value_multiplies += 2
            derivative_multiplies += 4
            derivative_adds += 2
    veronese_gates = value_multiplies + derivative_multiplies + derivative_adds
    scale_gates = 2 * m
    per_form = 42 + 3 * 40 + 3 + veronese_gates + scale_gates
    return 4 * per_form


def character_tree_cost(root_lengths: list[int]) -> dict:
    """Post-H0 ordered Walsh-tree cost using the committed p64 stage model."""
    charges = {d: degree_edge_charge(d) for d in (1, 2, 4, 8, 16, 32, 64)}
    axis_labels = []
    for depth in range(7):
        count = 0
        for length in root_lengths:
            valuation = 0
            remaining = length
            while remaining % 2 == 0:
                remaining //= 2
                valuation += 1
            count += 2 ** max(0, depth - valuation)
        axis_labels.append(count)
    nodes = [c * c for c in axis_labels]
    upper_degrees = {depth: 2 ** (7 - depth) for depth in range(1, 7)}
    upper_edges = sum(nodes[depth] * charges[upper_degrees[depth]] for depth in range(1, 7))
    leaves = nodes[-1]
    boxes = nodes[0]
    stages = {
        "degree_weighted_edges_upper_schedule": upper_edges,
        "leaf_value_and_four_separate_variations": leaves * 459,
        "leaf_selector_weighting": leaves * 405,
        "tree_accumulation": (leaves - 1) * 405,
        "root_frame_initialization": boxes * 16 * 15872,
        "addressing": sum(nodes) * 32,
        "final_postprocessing": 20_000,
        "shared_constants_and_inversions": 1_000_000,
    }
    return {
        "root_lengths": root_lengths,
        "axis_labels_by_depth": axis_labels,
        "ordered_nodes_by_depth": nodes,
        "total_nodes": sum(nodes),
        "leaves": leaves,
        "root_boxes": boxes,
        "stages": stages,
        "total": sum(stages.values()),
    }


def main() -> dict:
    I = INTERVAL[1] - INTERVAL[0]
    I2 = I * I
    R2 = R * R
    p64_r2 = R64 * R64

    # Exact interval selector in base 64:
    # [2^69, 2^70) = [8 * 64^11, 16 * 64^11).
    base = 64
    position = 11
    digit_lo = 8
    digit_hi = 16
    selector_size = (digit_hi - digit_lo) * (base ** position)
    selector_checks = {
        "2^69_equals_8_times_64^11": (1 << 69) == 8 * (64 ** 11),
        "2^70_equals_16_times_64^11": (1 << 70) == 16 * (64 ** 11),
        "selector_size_equals_interval": selector_size == I,
        "lower_digits_free": position,
        "digit_range": [digit_lo, digit_hi],
        "weight": 1,
    }

    p64_tree = character_tree_cost([8, 5, 57, 26, 55, 60, 57, 47, 11, 22, 63, 39, 8])
    interval_tree = character_tree_cost([8])

    h0_per_pair = Fraction(P64_H0_EXPLICIT, p64_r2)
    h0_interval_scaled = Fraction(P64_H0_EXPLICIT * I2, p64_r2)
    h0_full_period_scaled = Fraction(P64_H0_EXPLICIT * R2, p64_r2)

    def log2_frac(x: Fraction) -> float:
        return math.log2(x.numerator) - math.log2(x.denominator)

    budget_log2 = math.log2(BUDGET)
    result = {
        "instance": {
            "p": str(P),
            "r": str(R),
            "interval": [str(INTERVAL[0]), str(INTERVAL[1])],
            "interval_size": str(I),
            "interval_pairs": str(I2),
            "interval_pairs_log2": math.log2(I2),
            "budget_updates": BUDGET,
            "budget_log2": budget_log2,
        },
        "selector": {
            "base": base,
            "position": position,
            "digit_range": [digit_lo, digit_hi],
            "lower_digits_free": position,
            "size": str(selector_size),
            "checks": selector_checks,
            "note": "The interval is a single base-64 digit range 8..15 at position 11; the lower 11 digits are free.",
        },
        "p64_control": {
            "r": str(R64),
            "r_squared": str(p64_r2),
            "h0_explicit": str(P64_H0_EXPLICIT),
            "h0_explicit_log2": math.log2(P64_H0_EXPLICIT),
            "h0_per_pair": str(h0_per_pair),
            "h0_per_pair_float": float(h0_per_pair),
            "post_h0_ledger": P64_POST_H0_LEDGER,
            "post_h0_ledger_log2": math.log2(P64_POST_H0_LEDGER),
            "ceiling": P64_CEILING,
            "tree": p64_tree,
        },
        "interval_tree": interval_tree,
        "h0_costs": {
            "explicit_lower_bound_one_op_per_pair": str(I2),
            "explicit_lower_bound_log2": math.log2(I2),
            "scaled_reference": str(h0_interval_scaled.numerator) + "/" + str(h0_interval_scaled.denominator),
            "scaled_reference_log2": log2_frac(h0_interval_scaled),
            "full_period_scaled_reference_log2": log2_frac(h0_full_period_scaled),
        },
        "comparison": {
            "post_h0_interval_log2": math.log2(interval_tree["total"]),
            "post_h0_interval_below_budget": interval_tree["total"] < BUDGET,
            "h0_lower_bound_gap_log2": math.log2(I2) - budget_log2,
            "h0_scaled_gap_log2": log2_frac(h0_interval_scaled) - budget_log2,
            "h0_lower_bound_above_budget": I2 > BUDGET,
            "h0_scaled_above_budget": h0_interval_scaled > BUDGET,
        },
        "conclusion": {
            "status": "current formulation cannot beat budget without a sublinear H0 aggregator",
            "reason": (
                "The post-H0 character tree for the exact 70-bit interval selector costs "
                f"{interval_tree['total']} field ops (log2 {math.log2(interval_tree['total']):.3f}), "
                "which is below the measured 2^34.287 budget.  The H0 input sum is over "
                "I x I pairs with I=2^69; explicit enumeration costs at least I^2=2^138 "
                "(log2 138.0), and the committed p64 reference scales to about 2^148.428.  "
                "No sublinear H0 aggregator is supplied by the current formulation or the "
                "inspected GLN mechanisms."
            ),
        },
    }
    return result


if __name__ == "__main__":
    print(json.dumps(main(), indent=2, sort_keys=True))
