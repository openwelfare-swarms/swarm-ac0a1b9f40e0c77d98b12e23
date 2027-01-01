#!/usr/bin/env python3
"""Execute the radix/K edge and charge the complete p64 sparse-tree ledger."""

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


P67 = 67
R67 = 73
GATE = 1_138_695_161
PAIRS = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
PARITIES = [(0, 0), (1, 1), (0, 1), (1, 0)]


def v2(x: np.ndarray) -> np.ndarray:
    return np.asarray(
        [x[i] * x[j] % P67 for i, j in PAIRS], dtype=np.int64
    )


def dv2(x: np.ndarray, dx: np.ndarray) -> np.ndarray:
    out = []
    for i, j in PAIRS:
        if i == j:
            out.append(2 * x[i] * dx[i] % P67)
        else:
            out.append((dx[i] * x[j] + x[i] * dx[j]) % P67)
    return np.asarray(out, dtype=np.int64)


def kcol2(kernel: np.ndarray, a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """The p67 last-column K slice on two six-coordinate V2 vectors."""
    out = []
    for row in range(3):
        total = 0
        for m in range(6):
            for n in range(6):
                coefficient = int(kernel[row, 2, m, n])
                if coefficient:
                    total += coefficient * int(a[m]) * int(b[n])
        out.append(total % P67)
    return np.asarray(out, dtype=np.int64)


def tensor405(
    frames: list[np.ndarray], derivs: list[np.ndarray]
) -> list[np.ndarray]:
    """All five value/separate-variation channels at one spatial point."""
    def pair(left: np.ndarray, right: np.ndarray) -> np.ndarray:
        return (left[:, None] * right[None, :]).reshape(9)

    p01 = pair(frames[0], frames[1])
    p01_0 = pair(derivs[0], frames[1])
    p01_1 = pair(frames[0], derivs[1])
    p23 = pair(frames[2], frames[3])
    p23_2 = pair(derivs[2], frames[3])
    p23_3 = pair(frames[2], derivs[3])
    right = [p23, p23, p23, p23_2, p23_3]
    left = [p01, p01_0, p01_1, p01, p01]
    return [
        (a[:, None] * b[None, :]).reshape(81) % P67
        for a, b in zip(left, right)
    ]


def direct_tensor(
    frames: np.ndarray,
    derivs: np.ndarray,
    forms: list[list[int]],
    point: tuple[int, int],
) -> list[np.ndarray]:
    addresses = [
        (a * point[0] + b * point[1]) % R67 for a, b in forms
    ]
    return tensor405(
        [frames[address] for address in addresses],
        [derivs[address] for address in addresses],
    )


def build_form_grid(
    limit: int,
    frames: np.ndarray,
    derivs: np.ndarray,
    forms: list[list[int]],
    kernel: np.ndarray,
) -> tuple[
    list[list[list[np.ndarray]]],
    list[list[list[np.ndarray]]],
    int,
]:
    """Build form values on [0,limit]^2 recursively from radix/K edges."""
    if limit <= 2:
        values = [
            [
                [
                    frames[(a * x + b * y) % R67].copy()
                    for a, b in forms
                ]
                for y in range(limit + 1)
            ]
            for x in range(limit + 1)
        ]
        tangents = [
            [
                [
                    derivs[(a * x + b * y) % R67].copy()
                    for a, b in forms
                ]
                for y in range(limit + 1)
            ]
            for x in range(limit + 1)
        ]
        return values, tangents, 0

    parent_limit = limit // 2 + 1
    parent_values, parent_tangents, parent_edges = build_form_grid(
        parent_limit, frames, derivs, forms, kernel
    )
    values: list[list[list[np.ndarray]]] = [
        [[] for _ in range(limit + 1)]
        for _ in range(limit + 1)
    ]
    tangents: list[list[list[np.ndarray]]] = [
        [[] for _ in range(limit + 1)]
        for _ in range(limit + 1)
    ]

    edges = 0
    for u0 in range(limit // 2 + 1):
        for u1 in range(limit // 2 + 1):
            parent_v2 = [
                [
                    v2(parent_values[u0 + e0][u1 + e1][form])
                    for form in range(4)
                ]
                for e0, e1 in PARITIES
            ]
            parent_dv2 = [
                [
                    dv2(
                        parent_values[u0 + e0][u1 + e1][form],
                        parent_tangents[u0 + e0][u1 + e1][form],
                    )
                    for form in range(4)
                ]
                for e0, e1 in PARITIES
            ]
            child_values, child_tangents = edge_from_parent_grid(
                parent_v2, parent_dv2, forms, kernel, frames
            )
            edges += 1
            for child, (e0, e1) in enumerate(PARITIES):
                x, y = 2 * u0 + e0, 2 * u1 + e1
                if x <= limit and y <= limit:
                    values[x][y] = child_values[child]
                    tangents[x][y] = child_tangents[child]
    return values, tangents, parent_edges + edges


def pair_square_zero(
    values: list[np.ndarray], derivatives: list[np.ndarray]
) -> np.ndarray:
    return np.concatenate(
        [
            np.outer(values[0], values[1]).reshape(9),
            np.outer(derivatives[0], values[1]).reshape(9),
            np.outer(values[0], derivatives[1]).reshape(9),
        ]
    ) % P67


def line_profile_405(
    values: list[list[list[np.ndarray]]],
    tangents: list[list[list[np.ndarray]]],
    weight: np.ndarray,
) -> int:
    """Apply the verified root-free direction/profile contraction."""
    profile_p = np.zeros((R67 + 1, R67, 27), dtype=np.int64)
    profile_q = np.zeros((R67 + 1, R67, 27), dtype=np.int64)
    total_p = np.zeros(27, dtype=np.int64)
    total_q = np.zeros(27, dtype=np.int64)
    direct = np.zeros((27, 27), dtype=np.int64)
    directions = np.arange(R67, dtype=np.int64)

    for vertical in range(R67):
        for horizontal in range(R67):
            f = values[vertical][horizontal]
            d = tangents[vertical][horizontal]
            p_vector = pair_square_zero(f[:2], d[:2])
            q_vector = pair_square_zero(f[2:], d[2:])
            coefficient = int(weight[vertical, horizontal])
            total_p = (total_p + p_vector) % P67
            total_q = (total_q + coefficient * q_vector) % P67
            direct = (
                direct + coefficient * np.outer(p_vector, q_vector)
            ) % P67
            if horizontal == 0:
                profile_p[:R67, vertical] = (
                    profile_p[:R67, vertical] + p_vector
                ) % P67
                profile_q[:R67, vertical] = (
                    profile_q[:R67, vertical] + coefficient * q_vector
                ) % P67
            else:
                line_values = (
                    vertical + directions * horizontal
                ) % R67
                profile_p[directions, line_values] = (
                    profile_p[directions, line_values] + p_vector
                ) % P67
                profile_q[directions, line_values] = (
                    profile_q[directions, line_values]
                    + coefficient * q_vector
                ) % P67
            profile_p[R67, horizontal] = (
                profile_p[R67, horizontal] + p_vector
            ) % P67
            profile_q[R67, horizontal] = (
                profile_q[R67, horizontal] + coefficient * q_vector
            ) % P67

    flat_p = profile_p.reshape((R67 + 1) * R67, 27)
    flat_q = profile_q.reshape((R67 + 1) * R67, 27)
    line_result = (
        flat_p.T @ flat_q - np.outer(total_p, total_q)
    ) * pow(R67, -1, P67) % P67

    selected = [(0, 0), (1, 0), (2, 0), (0, 1), (0, 2)]
    mismatches = 0
    for left_block, right_block in selected:
        left_slice = slice(9 * left_block, 9 * (left_block + 1))
        right_slice = slice(9 * right_block, 9 * (right_block + 1))
        mismatches += int(
            np.count_nonzero(
                line_result[left_slice, right_slice]
                != direct[left_slice, right_slice]
            )
        )
    return mismatches


def edge_from_parent_grid(
    parent_values: list[list[np.ndarray]],
    parent_derivs: list[list[np.ndarray]],
    forms: list[list[int]],
    kernel: np.ndarray,
    frames: np.ndarray,
) -> tuple[list[list[np.ndarray]], list[list[np.ndarray]]]:
    """Compute the 2x2 child grid for all four forms from its parent grid."""
    parent_index = {
        parity: index for index, parity in enumerate(PARITIES)
    }

    child_values: list[list[np.ndarray]] = []
    child_derivs: list[list[np.ndarray]] = []
    for e0, e1 in PARITIES:
        same = parent_index[(0, 0)]
        shifted = parent_index[(e0, e1)]
        values = []
        tangents = []
        for form_index, (a, b) in enumerate(forms):
            epsilon_index = (a * e0 + b * e1) % R67
            fixed_scale = int(frames[epsilon_index, 2])
            assert fixed_scale
            inverse = pow(fixed_scale, -1, P67)
            value = (
                kcol2(
                    kernel,
                    parent_values[same][form_index],
                    parent_values[shifted][form_index],
                )
                * inverse
                % P67
            )
            variation = (
                (
                    kcol2(
                        kernel,
                        parent_derivs[same][form_index],
                        parent_values[shifted][form_index],
                    )
                    + kcol2(
                        kernel,
                        parent_values[same][form_index],
                        parent_derivs[shifted][form_index],
                    )
                )
                * pow(2, -1, P67)
                * inverse
                % P67
            )
            values.append(value)
            tangents.append(variation)
        child_values.append(values)
        child_derivs.append(tangents)
    return child_values, child_derivs


def edge(
    base: tuple[int, int],
    frames: np.ndarray,
    derivs: np.ndarray,
    forms: list[list[int]],
    kernel: np.ndarray,
) -> tuple[list[list[np.ndarray]], list[list[np.ndarray]]]:
    """Gather one parent 2x2 grid from the fixture and advance it."""
    parent_points = [
        (base[0] + e0, base[1] + e1)
        for e0, e1 in PARITIES
    ]
    parent_values = [
        [v2(frames[(a * x + b * y) % R67]) for a, b in forms]
        for x, y in parent_points
    ]
    parent_derivs = [
        [
            dv2(
                frames[(a * x + b * y) % R67],
                derivs[(a * x + b * y) % R67],
            )
            for a, b in forms
        ]
        for x, y in parent_points
    ]
    return edge_from_parent_grid(
        parent_values, parent_derivs, forms, kernel, frames
    )


def p64_k_column_slice_costs() -> list[int]:
    path = (
        ROOT
        / "artifacts/advisor-context/s15-fused-accumulator-rank"
        / "s15-p64-K-seed.json"
    )
    data = json.loads(path.read_text())
    p = data["p"]
    kernel = data["K"]
    costs = []
    for column in range(3):
        terms = 0
        constant_products = 0
        additions = 0
        for row in range(3):
            count = 0
            for a in range(6):
                for b in range(6):
                    value = kernel[row][column][a][b]
                    if value:
                        count += 1
                        terms += 1
                        if value not in (1, p - 1):
                            constant_products += 1
            if count:
                additions += count - 1
        costs.append(terms + constant_products + additions)
    assert costs == [39, 39, 40]
    return costs


def main() -> None:
    table = json.loads(
        (
            ROOT.parent
            / "majorplayer-chair/artifacts"
            / "finite-ring-tables-67-313-16693/table_67_73.json"
        ).read_text()
    )
    frames = np.asarray(table["F"], dtype=np.int64) % P67
    derivs = np.asarray(table["dF"], dtype=np.int64) % P67
    forms = table["L_normalized"]
    kernel = np.asarray(fp.load_fixture("p67")["K"], dtype=np.int64) % P67

    # Check every parity transition for every base, form, value and tangent.
    value_mismatches = 0
    derivative_mismatches = 0
    checked_states = 0
    for u0 in range(R67):
        for u1 in range(R67):
            for e0, e1 in PARITIES:
                shifted = ((u0 + e0) % R67, (u1 + e1) % R67)
                child = ((2 * u0 + e0) % R67, (2 * u1 + e1) % R67)
                for a, b in forms:
                    ua = (a * u0 + b * u1) % R67
                    ub = (a * shifted[0] + b * shifted[1]) % R67
                    uz = (a * child[0] + b * child[1]) % R67
                    ue = (a * e0 + b * e1) % R67
                    inverse = pow(int(frames[ue, 2]), -1, P67)
                    value = (
                        kcol2(kernel, v2(frames[ua]), v2(frames[ub]))
                        * inverse
                        % P67
                    )
                    tangent = (
                        (
                            kcol2(
                                kernel,
                                dv2(frames[ua], derivs[ua]),
                                v2(frames[ub]),
                            )
                            + kcol2(
                                kernel,
                                v2(frames[ua]),
                                dv2(frames[ub], derivs[ub]),
                            )
                        )
                        * pow(2, -1, P67)
                        * inverse
                        % P67
                    )
                    value_mismatches += int(
                        np.any(value != frames[uz])
                    )
                    derivative_mismatches += int(
                        np.any(tangent != derivs[uz])
                    )
                    checked_states += 1
    assert checked_states == R67 * R67 * 4 * 4
    assert value_mismatches == derivative_mismatches == 0

    # Compose two edges and compare the full five-channel readout at the
    # four grandchildren with independent direct frame lookup.
    first_values, first_derivs = edge(
        (3, 5), frames, derivs, forms, kernel
    )
    second_parent_values = [
        [v2(first_values[point][form]) for form in range(4)]
        for point in range(4)
    ]
    second_parent_derivs = [
        [
            dv2(first_values[point][form], first_derivs[point][form])
            for form in range(4)
        ]
        for point in range(4)
    ]
    second_values, second_derivs = edge_from_parent_grid(
        second_parent_values,
        second_parent_derivs,
        forms,
        kernel,
        frames,
    )
    leaf_mismatches = 0
    grandchild_points = [(12, 20), (13, 21), (12, 21), (13, 20)]
    for child in range(4):
        got = tensor405(
            second_values[child], second_derivs[child]
        )
        expected = direct_tensor(
            frames, derivs, forms, grandchild_points[child]
        )
        for left, right in zip(got, expected):
            leaf_mismatches += int(np.count_nonzero(left != right))
    assert leaf_mismatches == 0

    # Build the complete p67 plane only through the radix/K edge recursion,
    # then run the actual root-free direction/profile contraction on it.
    grid_values, grid_tangents, grid_edges = build_form_grid(
        R67 - 1, frames, derivs, forms, kernel
    )
    grid_value_mismatches = 0
    grid_derivative_mismatches = 0
    for x in range(R67):
        for y in range(R67):
            for form, (a, b) in enumerate(forms):
                address = (a * x + b * y) % R67
                grid_value_mismatches += int(
                    np.any(grid_values[x][y][form] != frames[address])
                )
                grid_derivative_mismatches += int(
                    np.any(grid_tangents[x][y][form] != derivs[address])
                )
    assert grid_value_mismatches == grid_derivative_mismatches == 0
    weight = np.asarray(
        json.loads(
            (
                ROOT / "reports/s23-actual-s133-weight-matrix.json"
            ).read_text()
        )["s23_actual_s133_weight"]["weight"],
        dtype=np.int64,
    ) % P67
    profile_mismatches = line_profile_405(
        grid_values, grid_tangents, weight
    )
    assert profile_mismatches == 0

    # One point-node edge selects one parity child.  It needs the two
    # parent points u and u+epsilon for four forms.
    feature_gates = 8 * 21
    value_k_calls = 4
    tangent_k_calls = 8
    k_slice = max(p64_k_column_slice_costs())
    k_gates = (value_k_calls + tangent_k_calls) * k_slice
    value_extraction = 4 * 3
    tangent_extraction = 4 * (3 + 3)
    edge_gates = (
        feature_gates
        + k_gates
        + value_extraction
        + tangent_extraction
    )
    assert feature_gates == 168
    assert k_slice == 40
    assert k_gates == 480
    assert edge_gates == 684

    # The four-child batch primitive verified above costs 2,400 gates.
    batch_edge_gates = 16 * 21 + 48 * 40 + 48 + 96
    assert batch_edge_gates == 2400
    value_only_edge_gates = 8 * 6 + 4 * 40 + 4 * 3
    assert value_only_edge_gates == 220

    # Exact six-level sparse-tree counts already committed at c639622.
    nodes = 359_839
    leaves = 267_289
    boxes = 169
    edges = nodes - boxes
    leaf_multiplies = 459
    leaf_weight_multiplies = 405
    output_words = 405
    root_frame_gates = 15_872
    leaf_tensor_gates = leaves * leaf_multiplies
    leaf_weight_gates = leaves * leaf_weight_multiplies
    accumulation_gates = (leaves - 1) * output_words
    stages = {
        "edge_frame_and_tangent_transitions": edges * edge_gates,
        "leaf_value_and_four_separate_variations": leaf_tensor_gates,
        "leaf_selector_weighting": leaf_weight_gates,
        "tree_accumulation": accumulation_gates,
        "root_frame_initialization": boxes * 16 * root_frame_gates,
        "unrolled_addressing": nodes * 32,
        "final_405_postprocessing": 20_000,
        "shared_constants_and_inverse": 1_000_000,
    }
    total = sum(stages.values())
    assert stages["edge_frame_and_tangent_transitions"] == 246_014_280
    assert stages["leaf_value_and_four_separate_variations"] == 122_685_651
    assert stages["leaf_selector_weighting"] == 108_252_045
    assert stages["tree_accumulation"] == 108_251_640
    assert stages["root_frame_initialization"] == 42_917_888
    assert total == 640_656_352
    assert total < GATE

    result = {
        "task": "s65-p64-final-coefficients",
        "p67_edge_identity": {
            "bases": R67 * R67,
            "parities_per_base": 4,
            "forms_per_state": 4,
            "checked_value_and_tangent_states": checked_states,
            "value_mismatches": value_mismatches,
            "derivative_mismatches": derivative_mismatches,
        },
        "p67_depth_two_composition": {
            "root_base": [3, 5],
            "second_base": [6, 10],
            "grandchildren": [list(point) for point in grandchild_points],
            "channels": 5,
            "output_coordinates": 405,
            "mismatches": leaf_mismatches,
        },
        "p67_full_plane_profile_contraction": {
            "K_edges": grid_edges,
            "plane_points": R67 * R67,
            "forms_per_point": 4,
            "value_mismatches": grid_value_mismatches,
            "derivative_mismatches": grid_derivative_mismatches,
            "projective_directions": R67 + 1,
            "requested_outputs": 405,
            "output_mismatches": profile_mismatches,
        },
        "p64_edge_charge": {
            "parent_points_per_child_edge": 2,
            "forms_per_parent_point": 4,
            "parent_feature_gates": feature_gates,
            "value_K_calls": value_k_calls,
            "tangent_K_calls": tangent_k_calls,
            "K_column_slice_gates": k_slice,
            "K_gates": k_gates,
            "value_extraction_gates": value_extraction,
            "tangent_extraction_gates": tangent_extraction,
            "total": edge_gates,
            "four_child_batch_total": batch_edge_gates,
            "value_only_total": value_only_edge_gates,
        },
        "p64_conservative_ledger": {
            "tree_nodes": nodes,
            "tree_edges": edges,
            "tree_leaves": leaves,
            "root_boxes": boxes,
            "charged_stages": stages,
            "total_charged_gates": total,
            "gate": GATE,
            "margin": GATE - total,
        },
        "scope": (
            "The radix/K transition and depth-two five-channel composition "
            "are executed on p67 with zero mismatches. The p64 ledger uses "
            "single-child point-node edges, charging the two parent points "
            "and all four forms afresh on every edge. Every leaf is charged "
            "all 405 value plus separate-variation products, and every root "
            "box is charged a complete 2x2 value/tangent grid."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
