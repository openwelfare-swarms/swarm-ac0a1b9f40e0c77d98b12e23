#!/usr/bin/env python3
"""Assemble p64 G^mix on a 2x2 plane subgrid and apply ordered K1^tensor4."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
WREN = ROOT.parent / "wren-keel"
sys.path[:0] = [
    str(ROOT / "scripts"),
    str(ROOT / "artifacts/prime-field-formal-source"),
    str(WREN / "scripts"),
    str(WREN / "prototypes"),
]

import s30_s133_gmix_actual_p67 as gmix  # noqa: E402
import s31_p64_signed_weight_samples as weight_oracle  # noqa: E402
import s32_p64_gmix_frame_sample as frame  # noqa: E402
import s4_quotientnative_lift as qlift  # noqa: E402


P = frame.P
R = frame.R
INV2 = pow(2, -1, R)


def pair_add(left: tuple[int, int], right: tuple[int, int]):
    return (
        (left[0] + right[0]) % R,
        (left[1] + right[1]) % R,
    )


def pair_sub(left: tuple[int, int], right: tuple[int, int]):
    return (
        (left[0] - right[0]) % R,
        (left[1] - right[1]) % R,
    )


def pair_half(point: tuple[int, int]):
    return point[0] * INV2 % R, point[1] * INV2 % R


def run() -> dict:
    lift = qlift.QuotientNativeFrameLift(
        P,
        0,
        2,
        (2956600822393573338, 6122711628536858124),
        (2308053982880181385, 2095561697801668726),
        R,
    )
    lift_order = ((2, 2), (1, 2), (1, 1), (0, 2), (0, 1), (0, 0))
    permutation = [
        lift_order.index(pair) for pair in frame.PAIRS
    ]
    k_tensor = np.asarray(lift.K6, dtype=object)[
        :, :, permutation, :
    ][:, :, :, permutation] % P

    left_points = ((0, 0), (1, 0))
    right_points = ((0, 0), (0, 1))
    cache: dict[int, dict[int, int]] = {}

    def weight(point: tuple[int, int]) -> int:
        for residue in point:
            if residue not in cache:
                cache[residue] = weight_oracle.half_distribution(residue)
        return weight_oracle.pair_weight(
            cache[point[0]], cache[point[1]]
        )

    b2 = np.zeros((1296, 1296), dtype=object)
    b2_variations = [
        np.zeros((1296, 1296), dtype=object)
        for _ in range(4)
    ]
    direct_left = np.zeros(81, dtype=object)
    direct_right = np.zeros(81, dtype=object)
    direct_left_variations = [
        np.zeros(81, dtype=object) for _ in range(4)
    ]
    direct_right_variations = [
        np.zeros(81, dtype=object) for _ in range(4)
    ]
    records = 0
    weight_mismatches = 0
    right_data = []
    for right in right_points:
        phi_right, dphi_right = frame.phi1_and_derivs(lift, right)
        coefficient_right = weight(right)
        direct_right = (
            direct_right + coefficient_right * phi_right
        ) % P
        for varying in range(4):
            direct_right_variations[varying] = (
                direct_right_variations[varying]
                + coefficient_right * dphi_right[varying]
            ) % P
        right_data.append(
            (right, phi_right, dphi_right, coefficient_right)
        )
    for left in left_points:
        phi_left, dphi_left = frame.phi1_and_derivs(lift, left)
        coefficient_left = weight(left)
        direct_left = (
            direct_left + coefficient_left * phi_left
        ) % P
        for varying in range(4):
            direct_left_variations[varying] = (
                direct_left_variations[varying]
                + coefficient_left * dphi_left[varying]
            ) % P
        for right, phi_right, _dphi_right, coefficient_right in right_data:
            if int(coefficient_left * coefficient_right % P) != (
                weight(left) * weight(right) % P
            ):
                weight_mismatches += 1
            summed = pair_add(left, right)
            difference = pair_sub(left, right)
            u = pair_half(summed)
            v = pair_half(difference)
            phi2_u, dphi2_u = frame.phi2_and_derivs(lift, u)
            phi2_v, _ = frame.phi2_and_derivs(lift, v)
            coefficient = coefficient_left * coefficient_right % P
            b2 = (
                b2
                + coefficient
                * np.multiply.outer(phi2_u, phi2_v, dtype=object)
            ) % P
            for varying in range(4):
                b2_variations[varying] = (
                    b2_variations[varying]
                    + coefficient
                    * np.multiply.outer(
                        dphi2_u[varying], phi2_v, dtype=object
                    )
                ) % P
            records += 1

    terminal = gmix.apply_k4_to_b2(b2, k_tensor, p=P)
    expected = np.outer(direct_left, direct_right) % P
    mismatches = int(
        np.count_nonzero((terminal - expected) % P)
    )
    variation_mismatches = []
    for varying in range(4):
        terminal_variation = gmix.apply_k4_to_b2(
            b2_variations[varying], k_tensor, p=P
        )
        expected_variation = (
            np.outer(
                direct_left_variations[varying], direct_right
            )
            + np.outer(
                direct_left, direct_right_variations[varying]
            )
        ) % P
        variation_mismatches.append(
            int(
                np.count_nonzero(
                    (terminal_variation - expected_variation) % P
                )
            )
        )
    if mismatches or weight_mismatches or any(variation_mismatches):
        raise AssertionError(
            (
                "p64 subplane G_mix terminal mismatch",
                mismatches,
                variation_mismatches,
                int(terminal[0, 0]),
                int(expected[0, 0]),
            )
        )
    return {
        "task": "s58-p64-gmix-subplane-control",
        "p": P,
        "r": R,
        "left_points": [list(point) for point in left_points],
        "right_points": [list(point) for point in right_points],
        "mixed_child_records": records,
        "weight_mismatches": weight_mismatches,
        "terminal_entries": 6561,
        "terminal_mismatches": mismatches,
        "variation_entries": 4 * 6561,
        "variation_mismatches": variation_mismatches,
        "scope": (
            "Real p64 S133 weight/frame on a 2x2 ordered plane subgrid: "
            "assembled G_mix, then applied ordered K1^tensor4 to obtain "
            "the exact rank-one sub-sum terminal and all four separate "
            "first-variation terminals."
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
