#!/usr/bin/env python3
"""Conservative K-law frame-evaluation budget from the p64 K tensor."""

from __future__ import annotations

import json
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
K_PATH = (
    ROOT
    / "artifacts/advisor-context/s15-fused-accumulator-rank"
    / "s15-p64-K-seed.json"
)


def main() -> None:
    data = json.loads(K_PATH.read_text())
    p = data["p"]
    K = data["K"]

    column_costs = []
    for column in range(3):
        terms = 0
        constant_products = 0
        additions = 0
        for row in range(3):
            count = 0
            for a in range(6):
                for b in range(6):
                    value = K[row][column][a][b]
                    if value:
                        count += 1
                        terms += 1
                        if value not in (1, p - 1):
                            constant_products += 1
            if count:
                additions += count - 1
        column_costs.append(terms + constant_products + additions)
    # Both the F(1) pivot column and the F(0) pivot column cost at most this.
    max_slice = max(column_costs)
    assert column_costs == [39, 39, 40]
    assert max_slice == 40

    # One state's V(F) and dV(F,dF) from F,dF.
    feature_gates = 6 + 3 * 2 + 3 * 3  # V, diagonal dV, off-diagonal dV
    assert feature_gates == 21

    two_states_features = 2 * feature_gates
    # One value K call and two derivative K calls for doubling, and the
    # same three for the adjacent addition.
    k_calls = 6
    k_gates = k_calls * max_slice
    # Recover F(sum),dF(sum) from a rank-one column and known F(1),dF(1).
    extraction_gates = 12
    per_bit = (
        two_states_features + k_gates + extraction_gates
    )
    bits = max(1, data["r"].bit_length())
    per_frame = bits * per_bit
    assert bits == 64
    assert per_bit == 294
    assert per_frame == 18_816

    margin = 4_423_756
    shared_inverse_allowance = 1_000
    max_frames = (
        margin - shared_inverse_allowance
    ) // per_frame
    compact_wht = 657_211_200
    dense_readout = 19_845
    five_k = 26_954_775
    ceiling = 1_138_695_161
    compact_margin = ceiling - compact_wht - dense_readout - five_k
    compact_max_frames = (
        compact_margin - shared_inverse_allowance
    ) // per_frame
    frame_need_scenarios = {
        str(n): {
            "max_gates_per_frame": (
                compact_margin - shared_inverse_allowance
            ) // n,
            "current_charge_fits": (
                per_frame * n <= compact_margin - shared_inverse_allowance
            ),
            "required_speedup": max(
                1.0,
                per_frame
                / (
                    (compact_margin - shared_inverse_allowance) / n
                ),
            ),
        }
        for n in (18, 81, 235, 6561, 24155, 90113)
    }
    result = {
        "task": "s65-p64-final-coefficients",
        "p": p,
        "r": data["r"],
        "K_nonzero": sum(
            bool(K[i][j][a][b])
            for i in range(3)
            for j in range(3)
            for a in range(6)
            for b in range(6)
        ),
        "K_column_slice_costs": column_costs,
        "feature_gates_per_state": feature_gates,
        "K_calls_per_bit": k_calls,
        "K_gates_per_bit": k_gates,
        "extraction_gates_per_bit": extraction_gates,
        "gates_per_bit": per_bit,
        "bit_length": bits,
        "gates_per_frame_value_and_tangent": per_frame,
        "remaining_setup_margin": margin,
        "shared_inverse_allowance": shared_inverse_allowance,
        "max_frame_points_after_shared_inverse": max_frames,
        "compact_box_wht_route": {
            "wht_charge": compact_wht,
            "dense_readout": dense_readout,
            "five_k_channels": five_k,
            "remaining_setup_margin": compact_margin,
            "max_frame_points_after_shared_inverse": compact_max_frames,
            "frame_need_scenarios": frame_need_scenarios,
        },
        "scope": (
            "Montgomery-ladder K-law evaluation of one frame value and "
            "tangent pair uses six K column slices of at most 40 gates per "
            "bit. The count assumes the pivot inverse of F(1) is shared. "
            "It closes frame preparation only when the final contraction "
            "needs at most 235 distinct frame points."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
