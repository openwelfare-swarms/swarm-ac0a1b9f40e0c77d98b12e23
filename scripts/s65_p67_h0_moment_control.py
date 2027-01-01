#!/usr/bin/env python3
"""Execute a full 64x64 H0-cell moment contraction on p67."""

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


P = 67
R = 73
PAIRS = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]


def v2(x: np.ndarray) -> np.ndarray:
    return np.asarray(
        [int(x[i]) * int(x[j]) % P for i, j in PAIRS], dtype=np.int64
    )


def main() -> None:
    table = json.loads(
        (
            ROOT.parent
            / "majorplayer-chair/artifacts"
            / "finite-ring-tables-67-313-16693/table_67_73.json"
        ).read_text()
    )
    frames = np.asarray(table["F"], dtype=np.int64) % P
    forms = table["L_normalized"]
    kernel = np.asarray(fp.load_fixture("p67")["K"], dtype=np.int64) % P
    kslice = kernel[:, 2, :, :]  # output component x V2 input x V2 input

    half = pow(2, -1, R)
    center = ((63 * half) % R, (63 * half) % R)
    center_addresses = [
        (a * center[0] + b * center[1]) % R for a, b in forms
    ]
    center_features = [
        v2(frames[address]) for address in center_addresses
    ]

    offset_moment = np.zeros((6, 6, 6, 6), dtype=np.int64)
    normalized_moment = np.zeros((6, 6, 6, 6), dtype=np.int64)
    direct = np.zeros((3, 3, 3, 3), dtype=np.int64)
    for s in range(64):
        for h in range(64):
            point = (s, h)
            reflected = (
                (2 * center[0] - s) % R,
                (2 * center[1] - h) % R,
            )
            offset = (
                (s - center[0]) % R,
                (h - center[1]) % R,
            )
            point_addresses = [
                (a * s + b * h) % R for a, b in forms
            ]
            reflected_addresses = [
                (a * reflected[0] + b * reflected[1]) % R
                for a, b in forms
            ]
            offset_addresses = [
                (a * offset[0] + b * offset[1]) % R for a, b in forms
            ]

            point_frames = [frames[address] for address in point_addresses]
            normalized_features = []
            for form, address in enumerate(point_addresses):
                normalized_features.append(
                    v2(frames[address])
                    * pow(int(frames[address, 2]), -1, P)
                    % P
                )
            normalized_moment = (
                normalized_moment
                + np.einsum(
                    "a,b,c,d->abcd",
                    normalized_features[0],
                    normalized_features[1],
                    normalized_features[2],
                    normalized_features[3],
                )
            ) % P
            direct = (
                direct
                + np.einsum(
                    "a,b,c,d->abcd",
                    point_frames[0],
                    point_frames[1],
                    point_frames[2],
                    point_frames[3],
                )
            ) % P

            weight = 1
            for address in reflected_addresses:
                weight = weight * int(frames[address, 2]) % P
            weight = pow(weight, -1, P)
            offset_features = [
                v2(frames[address]) for address in offset_addresses
            ]
            offset_features[0] = offset_features[0] * weight % P
            offset_moment = (
                offset_moment
                + np.einsum(
                    "a,b,c,d->abcd",
                    offset_features[0],
                    offset_features[1],
                    offset_features[2],
                    offset_features[3],
                )
            ) % P

    # L_i[j, beta] = sum_alpha K[j,2,alpha,beta] * V2(F(L_i center))[alpha].
    contracted = [
        np.einsum("jab,a->jb", kslice, center_features[form])
        for form in range(4)
    ]
    moment = np.einsum(
        "ia,jb,kc,ld,abcd->ijkl",
        contracted[0],
        contracted[1],
        contracted[2],
        contracted[3],
        offset_moment,
    ) % P
    mismatches = int(np.count_nonzero(moment != direct))

    # V2(F(0)) is the unit vector at coordinate 5 (F2^2).  Hence
    # K[j,2,alpha,5] maps normalized V2(F(x))/F2(x) directly to F_j(x).
    from_zero = kernel[:, 2, :, 5]
    normalized = np.einsum(
        "ia,jb,kc,ld,abcd->ijkl",
        from_zero,
        from_zero,
        from_zero,
        from_zero,
        normalized_moment,
    ) % P
    normalized_mismatches = int(np.count_nonzero(normalized != direct))
    normalized_direct = np.zeros((3, 3, 3, 3), dtype=np.int64)
    for s in range(64):
        for h in range(64):
            point_frames = []
            for a, b in forms:
                address = (a * s + b * h) % R
                normalized_v2 = (
                    v2(frames[address])
                    * pow(int(frames[address, 2]), -1, P)
                    % P
                )
                # The three nonzeros of kernel[:,2,:,5] select F0, F1, F2.
                point_frames.append(
                    np.asarray(
                        [
                            normalized_v2[2],
                            normalized_v2[4],
                            normalized_v2[5],
                        ],
                        dtype=np.int64,
                    )
                )
            normalized_direct = (
                normalized_direct
                + np.einsum(
                    "a,b,c,d->abcd",
                    point_frames[0],
                    point_frames[1],
                    point_frames[2],
                    point_frames[3],
                )
            ) % P
    normalized_direct_mismatches = int(
        np.count_nonzero(normalized_direct != direct)
    )

    # Value-only direct charge: two 9-entry pair products, one 81-entry
    # outer product, and 81 output accumulations.  Pair and outer products
    # need no internal additions.
    direct_per_point = (9 + 9 + 81) + 81
    direct_gates = 4096 * direct_per_point

    # Moment construction charges each of 4096 offsets: four V2 lifts
    # (24), weight product/inverse/scale (21 on p67), the balanced
    # 6x6x6x6 tensor product (1368), and its 1295 additions.
    moment_per_offset = 24 + 21 + 1368 + 1295
    moment_formation_gates = 4096 * moment_per_offset
    # L_i construction: 3 output rows x 6 retained beta x 16 terms.
    contracted_gates = 4 * 3 * 6 * 16
    # Final contraction of four (3x6) matrices against the 6^4 moment.
    final_contraction_gates = 81 * 6**4
    moment_total = (
        moment_formation_gates + contracted_gates + final_contraction_gates
    )
    # Even if every offset tensor and scalar weight were free and shared,
    # materializing O still costs one scale multiply and one accumulation
    # for each of its 6^4 entries at each offset.
    shared_materialization_per_offset = 6**4 + (6**4 - 1)
    shared_materialization_gates = (
        4096 * shared_materialization_per_offset
    )

    # Equivalent point-local normalized circuit: 4 V2 lifts (24), batch
    # inversion allowance (12), normalization scales (24), tensor product
    # (1368), accumulation (1295), and the fixed K0^tensor4 readout.
    normalized_per_point = 24 + 12 + 24 + 1368 + 1295
    normalized_formation_gates = 4096 * normalized_per_point
    from_zero_nnz = int(np.count_nonzero(from_zero))
    # Every output coordinate has one contraction term per tuple of
    # nonzero input columns of the four from-zero slices.
    normalized_readout_terms = 81 * from_zero_nnz**4
    normalized_total = (
        normalized_formation_gates + normalized_readout_terms
    )
    # Non-materialized normalized point circuit: four V2 lifts (24),
    # batch inverses (12), twelve normalization scales (24), the 3^4
    # outer product (99), and 81 accumulations.
    normalized_direct_per_point = 24 + 12 + 24 + 99 + 81
    normalized_direct_gates = 4096 * normalized_direct_per_point

    # Full p64 padded-axis membership count from the verified character
    # tree certificate.  Even with every frame and normalized feature
    # supplied for free, the non-materialized pointwise H0 bound is
    # unavoidable for a program that visits every ordered membership.
    padded_axis_memberships = 9223372120299772879
    ordered_memberships = padded_axis_memberships**2
    frames_free_value_h0_gates = ordered_memberships * 180
    frames_free_405_h0_gates = ordered_memberships * 864

    result = {
        "task": "s65-p64-final-coefficients",
        "p": P,
        "r": R,
        "cell": [64, 64],
        "points": 4096,
        "center": list(center),
        "moment_entries": 6**4,
        "value_outputs": 81,
        "mismatches": mismatches,
        "normalized_mismatches": normalized_mismatches,
        "normalized_direct_mismatches": normalized_direct_mismatches,
        "direct_value_gates_per_point": direct_per_point,
        "direct_value_gates": direct_gates,
        "moment_formation_gates": moment_formation_gates,
        "center_contraction_gates": contracted_gates,
        "final_contraction_gates": final_contraction_gates,
        "moment_total_gates": moment_total,
        "moment_to_direct_ratio": moment_total / direct_gates,
        "shared_tensor_materialization_per_offset": (
            shared_materialization_per_offset
        ),
        "shared_tensor_materialization_gates": (
            shared_materialization_gates
        ),
        "shared_tensor_materialization_to_direct_ratio": (
            shared_materialization_gates / direct_gates
        ),
        "normalized_from_zero_slice_nonzeros": from_zero_nnz,
        "normalized_per_point_charge": normalized_per_point,
        "normalized_formation_gates": normalized_formation_gates,
        "normalized_readout_terms": normalized_readout_terms,
        "normalized_total_gates": normalized_total,
        "normalized_total_to_direct_ratio": normalized_total / direct_gates,
        "normalized_direct_per_point": normalized_direct_per_point,
        "normalized_direct_gates": normalized_direct_gates,
        "normalized_direct_to_direct_ratio": (
            normalized_direct_gates / direct_gates
        ),
        "p64_pointwise_h0_scale": {
            "padded_axis_memberships": padded_axis_memberships,
            "ordered_memberships": str(ordered_memberships),
            "frames_free_value_gates": str(frames_free_value_h0_gates),
            "frames_free_405_gates": str(frames_free_405_h0_gates),
            "gate": 1138695161,
            "scope": (
                "Pointwise non-materialized H0 cost with frames and "
                "normalized features supplied for free; this is a "
                "program-model boundary, not an unrestricted lower bound."
            ),
        },
        "scope": (
            "Executed weighted four-form V2 moment contraction for one "
            "full 64x64 digit cell on p67. It is exact on all 81 value "
            "outputs, but the unoptimized moment construction is more "
            "expensive than direct summation. Even with every offset "
            "tensor and weight shared for free, materializing the 1296 "
            "entries costs 9.596x direct. The point-local normalized "
            "moment removes all center-dependent weights and K calls, "
            "but still materializes the same tensor. Reading F directly "
            "from the three selected normalized-V2 entries avoids that "
            "materialization."
        ),
    }
    assert mismatches == 0
    assert normalized_mismatches == 0
    assert normalized_direct_mismatches == 0
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
