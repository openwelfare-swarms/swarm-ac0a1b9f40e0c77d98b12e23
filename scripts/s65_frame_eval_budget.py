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
    # Reflection in the second output factor:
    # K(x,y)[i,j] = J_j K(y,x)[i,j], J=(-1,-1,+1).
    for i in range(3):
        for j in range(3):
            sign = p - 1 if j < 2 else 1
            assert all(
                K[i][j][a][b]
                == sign * K[i][j][b][a] % p
                for a in range(6)
                for b in range(6)
            )

    # One state's V(F) and dV(F,dF) from F,dF.
    feature_gates = 6 + 3 * 2 + 3 * 3  # V, diagonal dV, off-diagonal dV
    assert feature_gates == 21

    two_states_features = 2 * feature_gates
    # Doubling: one value slice plus one derivative slice; the two
    # derivative contractions are equal in column 2 because J_2=+1,
    # followed by one doubling addition.  Adjacent addition: one value
    # slice plus two independent derivative slices.
    k_calls = 5
    k_gates = k_calls * max_slice
    doubling_scale_gate = 1
    # Recover F(sum),dF(sum) from a rank-one column and known F(1),dF(1).
    extraction_gates = 12
    per_bit = (
        two_states_features
        + k_gates
        + doubling_scale_gate
        + extraction_gates
    )
    bits = max(1, data["r"].bit_length())
    per_frame = bits * per_bit
    sequential_add_gates = 40 + 80 + 12
    assert bits == 64
    assert per_bit == 255
    assert per_frame == 16_320
    assert sequential_add_gates == 132
    dense_block_costs = {}
    for block_size in (2, 4, 8, 16, 256):
        total = per_frame + (block_size - 1) * sequential_add_gates
        dense_block_costs[str(block_size)] = {
            "total_gates": total,
            "gates_per_frame": total / block_size,
        }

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
    def grouped_cost(rows: int, block_size: int) -> int:
        full, remainder = divmod(rows, block_size)
        cost = full * (
            per_frame + (block_size - 1) * sequential_add_gates
        )
        if remainder:
            cost += per_frame + (remainder - 1) * sequential_add_gates
        return cost
    norm_slice = 90_113
    dense_schedule = {
        str(block_size): grouped_cost(norm_slice, block_size)
        for block_size in (2, 4, 8, 16, 256)
    }
    assert dense_schedule["4"] == 376_594_368
    assert compact_margin - 1_000 - dense_schedule["4"] == 77_913_973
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
        for n in (18, 81, 271, 6561, 27849, 90113)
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
        "doubling_scale_gate": doubling_scale_gate,
        "extraction_gates_per_bit": extraction_gates,
        "gates_per_bit": per_bit,
        "bit_length": bits,
        "gates_per_frame_value_and_tangent": per_frame,
        "remaining_setup_margin": margin,
        "shared_inverse_allowance": shared_inverse_allowance,
        "max_frame_points_after_shared_inverse": max_frames,
        "sequential_frame_add_gates": sequential_add_gates,
        "dense_block_costs": dense_block_costs,
        "compact_box_wht_route": {
            "wht_charge": compact_wht,
            "dense_readout": dense_readout,
            "five_k_channels": five_k,
            "remaining_setup_margin": compact_margin,
            "max_frame_points_after_shared_inverse": compact_max_frames,
            "frame_need_scenarios": frame_need_scenarios,
            "norm_slice_90113_block_schedule_totals": dense_schedule,
            "norm_slice_90113_b4_margin_after_inverse": (
                compact_margin - 1_000 - dense_schedule["4"]
            ),
        },
        "scope": (
            "Lucas-ladder K-law evaluation of one frame value and tangent "
            "pair uses five K column slices of at most 40 gates per bit "
            "after the reflection symmetry of the second output factor. "
            "The count assumes the pivot inverse of F(1) is shared."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
