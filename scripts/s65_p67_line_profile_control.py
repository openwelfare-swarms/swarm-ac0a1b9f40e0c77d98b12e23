#!/usr/bin/env python3
"""Verify the advisor's root-free line-profile contraction for all 405 outputs."""

from __future__ import annotations

import json
import itertools
import sys
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
TABLE = (
    ROOT.parent
    / "majorplayer-chair/artifacts/finite-ring-tables-67-313-16693"
    / "table_67_73.json"
)
WEIGHT = ROOT / "reports/s23-actual-s133-weight-matrix.json"
P = 67
R = 73


def pair_square_zero(values, derivatives):
    return np.concatenate(
        [
            np.outer(values[0], values[1]).reshape(9),
            np.outer(derivatives[0], values[1]).reshape(9),
            np.outer(values[0], derivatives[1]).reshape(9),
        ]
    ) % P


def berlekamp_massey(sequence):
    connection = [1]
    previous = [1]
    length = 0
    shift = 1
    last_discrepancy = 1
    for position in range(len(sequence)):
        discrepancy = sequence[position]
        for index in range(1, length + 1):
            discrepancy = (
                discrepancy
                + connection[index] * sequence[position - index]
            ) % P
        if discrepancy == 0:
            shift += 1
            continue
        saved = connection[:]
        factor = discrepancy * pow(last_discrepancy, -1, P) % P
        if len(connection) < len(previous) + shift:
            connection += [0] * (
                len(previous) + shift - len(connection)
            )
        for index in range(len(previous)):
            connection[index + shift] = (
                connection[index + shift] - factor * previous[index]
            ) % P
        if 2 * length <= position:
            length = position + 1 - length
            previous = saved
            last_discrepancy = discrepancy
            shift = 1
        else:
            shift += 1
    return length


def rank_mod_prime(matrix):
    work = np.asarray(matrix, dtype=np.int64).copy() % P
    rank = 0
    for column in range(work.shape[1]):
        pivot = next(
            (
                row
                for row in range(rank, work.shape[0])
                if work[row, column]
            ),
            None,
        )
        if pivot is None:
            continue
        work[[rank, pivot]] = work[[pivot, rank]]
        work[rank] = (
            work[rank] * pow(int(work[rank, column]), -1, P)
        ) % P
        for row in range(work.shape[0]):
            if row != rank and work[row, column]:
                work[row] = (
                    work[row] - work[row, column] * work[rank]
                ) % P
        rank += 1
    return rank


def partial_completion_rank(vector):
    matrix = np.zeros((27, 27), dtype=np.int64)
    block_slots = [(0, 0), (1, 0), (2, 0), (0, 1), (0, 2)]
    for block_index, (left_block, right_block) in enumerate(block_slots):
        values = np.asarray(
            vector[81 * block_index : 81 * (block_index + 1)]
        ).reshape(9, 9) % P
        matrix[
            9 * left_block : 9 * (left_block + 1),
            9 * right_block : 9 * (right_block + 1),
        ] = values
    value_rank = rank_mod_prime(matrix[:9, :9])
    top_rank = rank_mod_prime(matrix[:9, :])
    left_rank = rank_mod_prime(matrix[:, :9])
    return top_rank + left_rank - value_rank


def completed_partial_matrix(vector):
    matrix = np.zeros((27, 27), dtype=np.int64)
    block_slots = [(0, 0), (1, 0), (2, 0), (0, 1), (0, 2)]
    for block_index, (left_block, right_block) in enumerate(block_slots):
        values = np.asarray(
            vector[81 * block_index : 81 * (block_index + 1)]
        ).reshape(9, 9) % P
        matrix[
            9 * left_block : 9 * (left_block + 1),
            9 * right_block : 9 * (right_block + 1),
        ] = values
    a = matrix[:9, :9].copy()
    b = matrix[:9, 9:].copy()
    c_block = matrix[9:, :9].copy()
    def pivot_columns(matrix):
        work = matrix.copy()
        columns = []
        row = 0
        for column in range(matrix.shape[1]):
            pivot = next(
                (
                    index
                    for index in range(row, matrix.shape[0])
                    if work[index, column]
                ),
                None,
            )
            if pivot is None:
                continue
            work[[row, pivot]] = work[[pivot, row]]
            work[row] = (
                work[row] * pow(int(work[row, column]), -1, P)
            ) % P
            for index in range(matrix.shape[0]):
                if index != row and work[index, column]:
                    work[index] = (
                        work[index] - work[index, column] * work[row]
                    ) % P
            columns.append(column)
            row += 1
            if row == matrix.shape[0]:
                break
        return columns

    pivot_columns_a = pivot_columns(a)
    pivot_rows_a = pivot_columns(a.T)
    if pivot_rows_a:
        square = a[np.ix_(pivot_rows_a, pivot_columns_a)].copy()
        augmented = np.concatenate(
            [square, np.eye(len(pivot_rows_a), dtype=np.int64)], axis=1
        ) % P
        for column in range(len(pivot_rows_a)):
            pivot = next(
                index
                for index in range(column, augmented.shape[0])
                if augmented[index, column]
            )
            augmented[[column, pivot]] = augmented[[pivot, column]]
            augmented[column] = (
                augmented[column]
                * pow(int(augmented[column, column]), -1, P)
            ) % P
            for index in range(len(pivot_rows_a)):
                if index != column and augmented[index, column]:
                    augmented[index] = (
                        augmented[index]
                        - augmented[index, column] * augmented[column]
                    ) % P
        square_inverse = augmented[:, len(pivot_rows_a) :]
        generalized = np.zeros((9, 9), dtype=np.int64)
        generalized[
            np.ix_(pivot_columns_a, pivot_rows_a)
        ] = square_inverse
    else:
        generalized = np.zeros((9, 9), dtype=np.int64)
    matrix[9:, 9:] = c_block @ generalized @ b % P
    return matrix


def left_right_factor(matrix):
    def pivot_columns(matrix):
        work = matrix.copy()
        columns = []
        row = 0
        for column in range(matrix.shape[1]):
            pivot = next(
                (
                    index
                    for index in range(row, matrix.shape[0])
                    if work[index, column]
                ),
                None,
            )
            if pivot is None:
                continue
            work[[row, pivot]] = work[[pivot, row]]
            work[row] = (
                work[row] * pow(int(work[row, column]), -1, P)
            ) % P
            for index in range(matrix.shape[0]):
                if index != row and work[index, column]:
                    work[index] = (
                        work[index] - work[index, column] * work[row]
                    ) % P
            columns.append(column)
            row += 1
            if row == matrix.shape[0]:
                break
        return columns

    columns = pivot_columns(matrix)
    rows = pivot_columns(matrix.T)
    factor_rank = len(columns)
    assert len(rows) == factor_rank
    left = matrix[:, columns]
    square = left[rows, :].copy()
    augmented = np.concatenate(
        [square, np.eye(factor_rank, dtype=np.int64)], axis=1
    ) % P
    for column in range(factor_rank):
        pivot = next(
            index
            for index in range(column, factor_rank)
            if augmented[index, column]
        )
        augmented[[column, pivot]] = augmented[[pivot, column]]
        augmented[column] = (
            augmented[column]
            * pow(int(augmented[column, column]), -1, P)
        ) % P
        for index in range(factor_rank):
            if index != column and augmented[index, column]:
                augmented[index] = (
                    augmented[index]
                    - augmented[index, column] * augmented[column]
                ) % P
    inverse = augmented[:, factor_rank:]
    right = inverse @ matrix[rows, :] % P
    assert np.array_equal(left @ right % P, matrix)
    left_inverse = np.zeros(
        (factor_rank, matrix.shape[0]), dtype=np.int64
    )
    left_inverse[:, rows] = inverse
    assert np.array_equal(
        left_inverse @ left % P,
        np.eye(factor_rank, dtype=np.int64),
    )
    return left, right, left_inverse


def selected_matrix_vector(matrix):
    block_slots = [(0, 0), (1, 0), (2, 0), (0, 1), (0, 2)]
    result = []
    for left_block, right_block in block_slots:
        result.extend(
            matrix[
                9 * left_block : 9 * (left_block + 1),
                9 * right_block : 9 * (right_block + 1),
            ].reshape(81)
        )
    return np.asarray(result, dtype=np.int64) % P


def main() -> None:
    sys.path[:0] = [
        str(ROOT / "scripts"),
        str(ROOT / "artifacts/prime-field-formal-source"),
    ]
    import s11_seed_multiplier_referee as s11

    table = json.loads(TABLE.read_text())
    frames = np.asarray(table["F"], dtype=np.int64) % P
    derivatives = np.asarray(table["dF"], dtype=np.int64) % P
    forms = table["L_normalized"]
    weight = np.asarray(
        json.loads(WEIGHT.read_text())["s23_actual_s133_weight"]["weight"],
        dtype=np.int64,
    ) % P
    assert weight.shape == (R, R)

    profile_p = np.zeros((R + 1, R, 27), dtype=np.int64)
    profile_q = np.zeros((R + 1, R, 27), dtype=np.int64)
    total_p = np.zeros(27, dtype=np.int64)
    total_q = np.zeros(27, dtype=np.int64)
    direct = np.zeros((27, 27), dtype=np.int64)
    directions = np.arange(R, dtype=np.int64)

    for vertical in range(R):
        for horizontal in range(R):
            addresses = [
                (a * vertical + b * horizontal) % R for a, b in forms
            ]
            selected_frames = [frames[address] for address in addresses]
            selected_derivatives = [
                derivatives[address] for address in addresses
            ]
            p_vector = pair_square_zero(
                selected_frames[:2], selected_derivatives[:2]
            )
            q_vector = pair_square_zero(
                selected_frames[2:], selected_derivatives[2:]
            )
            coefficient = int(weight[vertical, horizontal])
            total_p = (total_p + p_vector) % P
            total_q = (total_q + coefficient * q_vector) % P
            direct = (
                direct + coefficient * np.outer(p_vector, q_vector)
            ) % P
            if horizontal == 0:
                profile_p[:R, vertical] = (
                    profile_p[:R, vertical] + p_vector
                ) % P
                profile_q[:R, vertical] = (
                    profile_q[:R, vertical] + coefficient * q_vector
                ) % P
            else:
                line_values = (
                    vertical + directions * horizontal
                ) % R
                profile_p[directions, line_values] = (
                    profile_p[directions, line_values] + p_vector
                ) % P
                profile_q[directions, line_values] = (
                    profile_q[directions, line_values]
                    + coefficient * q_vector
                ) % P
            profile_p[R, horizontal] = (
                profile_p[R, horizontal] + p_vector
            ) % P
            profile_q[R, horizontal] = (
                profile_q[R, horizontal] + coefficient * q_vector
            ) % P

    flat_p = profile_p.reshape((R + 1) * R, 27)
    flat_q = profile_q.reshape((R + 1) * R, 27)
    profile_matrix = flat_p.T @ flat_q % P
    line_result = (
        profile_matrix - np.outer(total_p, total_q)
    ) * pow(R, -1, P) % P
    final_value_block = line_result[:9, :9].copy()
    final_value_rank = rank_mod_prime(final_value_block)
    assert final_value_rank == 9
    augmented_final = np.concatenate(
        [final_value_block, np.eye(9, dtype=np.int64)], axis=1
    ) % P
    for column in range(9):
        pivot = next(
            index
            for index in range(column, 9)
            if augmented_final[index, column]
        )
        augmented_final[[column, pivot]] = augmented_final[[pivot, column]]
        augmented_final[column] = (
            augmented_final[column]
            * pow(int(augmented_final[column, column]), -1, P)
        ) % P
        for index in range(9):
            if index != column and augmented_final[index, column]:
                augmented_final[index] = (
                    augmented_final[index]
                    - augmented_final[index, column]
                    * augmented_final[column]
                ) % P
    inverse_final_value = augmented_final[:, 9:]
    final_row_map = (
        line_result[9:, :9] @ inverse_final_value
    ) % P
    final_column_map = (
        inverse_final_value @ line_result[:9, 9:]
    ) % P
    final_row_expander = np.concatenate(
        [np.eye(9, dtype=np.int64), final_row_map], axis=0
    )
    final_column_expander = np.concatenate(
        [np.eye(9, dtype=np.int64), final_column_map], axis=1
    )
    reconstructed_final = (
        final_row_expander
        @ final_value_block
        @ final_column_expander
        % P
    )
    assert np.array_equal(
        selected_matrix_vector(reconstructed_final),
        selected_matrix_vector(line_result),
    )

    selected = [
        (0, 0),
        (1, 0),
        (2, 0),
        (0, 1),
        (0, 2),
    ]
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
    assert mismatches == 0
    direction_values = [
        int(
            profile_p[direction, :, 8]
            @ profile_q[direction, :, 8]
            % P
        )
        for direction in range(R + 1)
    ]
    distinct_direction_values = len(set(direction_values))
    finite_slope_order = berlekamp_massey(
        direction_values[:R]
    )
    assert distinct_direction_values == 44
    assert finite_slope_order == 37
    direction_output_rows = []
    for direction in range(R + 1):
        contribution = (
            profile_p[direction].T @ profile_q[direction]
        ) % P
        row = []
        for left_block, right_block in selected:
            row.extend(
                contribution[
                    9 * left_block : 9 * (left_block + 1),
                    9 * right_block : 9 * (right_block + 1),
                ].reshape(81)
            )
        direction_output_rows.append(row)
    direction_output_rank = rank_mod_prime(direction_output_rows)
    block_ranks = {}
    for modulus in (2, 4, 8, 64):
        blocks = []
        for residue in range(modulus):
            vector = np.sum(
                [
                    direction_output_rows[direction]
                    for direction in range(R)
                    if direction % modulus == residue
                ],
                axis=0,
            ) % P
            blocks.append(vector)
        blocks.append(direction_output_rows[R])
        block_ranks[str(modulus)] = rank_mod_prime(blocks)
    high_digit_sizes = []
    high_digit_completion_ranks = []
    high_digit_blocks = max(
        direction // 64 for direction in range(R)
    ) + 1
    for quotient in range(high_digit_blocks):
        selected_directions = [
            direction
            for direction in range(R)
            if direction // 64 == quotient
        ]
        vector = np.sum(
            [
                direction_output_rows[direction]
                for direction in selected_directions
            ],
            axis=0,
        ) % P
        high_digit_sizes.append(len(selected_directions))
        high_digit_completion_ranks.append(
            partial_completion_rank(vector)
        )
    infinity_completion_rank = partial_completion_rank(
        direction_output_rows[R]
    )
    completed_high_digit_matrices = []
    for quotient in range(high_digit_blocks):
        selected_directions = [
            direction
            for direction in range(R)
            if direction // 64 == quotient
        ]
        vector = np.sum(
            [
                direction_output_rows[direction]
                for direction in selected_directions
            ],
            axis=0,
        ) % P
        completed_high_digit_matrices.append(
            completed_partial_matrix(vector)
        )
    shared_column_rank = rank_mod_prime(
        np.concatenate(completed_high_digit_matrices, axis=1)
    )
    shared_row_rank = rank_mod_prime(
        np.concatenate(
            [matrix.T for matrix in completed_high_digit_matrices],
            axis=1,
        )
    )
    derivative_row_maps = []
    derivative_column_maps = []
    for matrix in completed_high_digit_matrices:
        value_block = matrix[:9, :9].copy()
        augmented = np.concatenate(
            [value_block, np.eye(9, dtype=np.int64)], axis=1
        ) % P
        for column in range(9):
            pivot = next(
                index
                for index in range(column, 9)
                if augmented[index, column]
            )
            augmented[[column, pivot]] = augmented[[pivot, column]]
            augmented[column] = (
                augmented[column]
                * pow(int(augmented[column, column]), -1, P)
            ) % P
            for index in range(9):
                if index != column and augmented[index, column]:
                    augmented[index] = (
                        augmented[index]
                        - augmented[index, column] * augmented[column]
                    ) % P
        inverse_value = augmented[:, 9:]
        row_map = matrix[9:, :9] @ inverse_value % P
        column_map = inverse_value @ matrix[:9, 9:] % P
        row_expander = np.concatenate(
            [
                np.eye(9, dtype=np.int64),
                row_map,
            ],
            axis=0,
        )
        column_expander = np.concatenate(
            [
                np.eye(9, dtype=np.int64),
                column_map,
            ],
            axis=1,
        )
        assert np.array_equal(
            row_expander @ value_block @ column_expander % P,
            matrix,
        )
        derivative_row_maps.append(row_map)
        derivative_column_maps.append(column_map)
    left_factors = []
    right_factors = []
    left_inverses = []
    for matrix in completed_high_digit_matrices:
        left_factor, right_factor, left_inverse = left_right_factor(matrix)
        left_factors.append(left_factor)
        right_factors.append(right_factor)
        left_inverses.append(left_inverse)
    shared_left_inverse = left_inverses[0]
    reconstructed_right_factors = []
    shared_left_reconstruction_flags = []
    for quotient in range(high_digit_blocks):
        selected_directions = [
            direction
            for direction in range(R)
            if direction // 64 == quotient
        ]
        raw_matrix = np.zeros((27, 27), dtype=np.int64)
        target_vector = np.sum(
            [
                direction_output_rows[direction]
                for direction in selected_directions
            ],
            axis=0,
        ) % P
        for direction in selected_directions:
            for bin_index in range(R):
                raw_matrix = (
                    raw_matrix
                    + np.outer(
                        profile_p[direction, bin_index],
                        profile_q[direction, bin_index],
                    )
                ) % P
        completed = completed_partial_matrix(
            selected_matrix_vector(raw_matrix)
        )
        assert np.array_equal(
            selected_matrix_vector(raw_matrix), target_vector
        )
        reconstructed = shared_left_inverse @ completed % P
        reconstructed_right_factors.append(reconstructed)
        matches_shared = np.array_equal(
            selected_matrix_vector(
                left_factors[0] @ reconstructed % P
            ),
            target_vector,
        )
        shared_left_reconstruction_flags.append(bool(matches_shared))
    veronese = []
    veronese_derivative = []
    for index in range(R):
        value = frames[index]
        derivative = derivatives[index]
        veronese.append(
            [
                int(value[i] * value[j] % P)
                for i, j in ((0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2))
            ]
        )
        veronese_derivative.append(
            [
                int(
                    (
                        derivative[i] * value[j]
                        + value[i] * derivative[j]
                    )
                    % P
                )
                for i, j in ((0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2))
            ]
        )
    right_factor_frame_matches = []
    for right in right_factors:
        column_matches = []
        for column in range(27):
            vector = right[:, column]
            matches = []
            for point in range(R):
                for kind, table in (
                    ("value", veronese),
                    ("derivative", veronese_derivative),
                ):
                    other = np.asarray(table[point], dtype=np.int64)
                    nonzero = next(
                        (
                            index
                            for index in range(6)
                            if other[index]
                        ),
                        None,
                    )
                    if nonzero is None:
                        continue
                    scale = int(
                        vector[nonzero] * pow(int(other[nonzero]), -1, P)
                        % P
                    )
                    if np.array_equal(scale * other % P, vector):
                        matches.append((point, kind, scale))
            column_matches.append(matches)
        right_factor_frame_matches.append(column_matches)
    first_block_value = completed_high_digit_matrices[0][:9, :]
    value_pivots = []
    work = first_block_value.copy()
    row = 0
    for column in range(27):
        pivot = next(
            (
                index
                for index in range(row, 9)
                if work[index, column]
            ),
            None,
        )
        if pivot is None:
            continue
        work[[row, pivot]] = work[[pivot, row]]
        work[row] = (
            work[row] * pow(int(work[row, column]), -1, P)
        ) % P
        for index in range(9):
            if index != row and work[index, column]:
                work[index] = (
                    work[index] - work[index, column] * work[row]
                ) % P
        value_pivots.append(column)
        row += 1
    value_basis = first_block_value[:, value_pivots]
    value_image_rank = len(value_pivots)
    k_rows = s11.parse_k()
    matching_points = []
    origin_candidate = None
    for point in range(R):
        fixed_value = [
            frames[point, i] * frames[point, j] % P
            for i, j in ((0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2))
        ]
        candidate = np.zeros((9, 6), dtype=np.int64)
        for input_index in range(6):
            for output_index, row_terms in enumerate(k_rows):
                candidate[output_index, input_index] = sum(
                    coefficient
                    * fixed_value[right_index]
                    for left_index, right_index, coefficient in row_terms
                    if left_index == input_index
                ) % P
        if point == 0:
            origin_candidate = candidate.copy()
        if rank_mod_prime(
            np.concatenate([value_basis, candidate], axis=1)
        ) == 6:
            matching_points.append(point)
    state_preimages = []
    if matching_points != [0] or value_image_rank > 6:
        value_basis = value_basis[:, :0]
    for basis_column in range(value_basis.shape[1]):
        target = value_basis[:, basis_column]
        solution = None
        for selected_rows in itertools.combinations(range(9), 6):
            square = origin_candidate[list(selected_rows), :].copy()
            augmented = np.concatenate(
                [
                    square,
                    np.eye(6, dtype=np.int64),
                ],
                axis=1,
            ) % P
            invertible = True
            for column in range(6):
                pivot = next(
                    (
                        index
                        for index in range(column, 6)
                        if augmented[index, column]
                    ),
                    None,
                )
                if pivot is None:
                    invertible = False
                    break
                augmented[[column, pivot]] = augmented[[pivot, column]]
                augmented[column] = (
                    augmented[column]
                    * pow(int(augmented[column, column]), -1, P)
                ) % P
                for index in range(6):
                    if index != column and augmented[index, column]:
                        augmented[index] = (
                            augmented[index]
                            - augmented[index, column] * augmented[column]
                        ) % P
            if not invertible:
                continue
            inverse = augmented[:, 6:]
            candidate_solution = inverse @ target[list(selected_rows)] % P
            if np.array_equal(
                origin_candidate @ candidate_solution % P, target
            ):
                solution = candidate_solution
                break
        assert solution is not None
        state_preimages.append([int(entry) for entry in solution])
    print(json.dumps({
        "task": "s65-p64-final-coefficients",
        "p": P,
        "r": R,
        "projective_directions": R + 1,
        "selected_outputs": 5 * 81,
        "mismatches": mismatches,
        "final_value_block_rank": final_value_rank,
        "final_derivative_row_map_shape": list(final_row_map.shape),
        "final_derivative_row_map_nonzeros": int(
            np.count_nonzero(final_row_map)
        ),
        "final_derivative_column_map_shape": list(
            final_column_map.shape
        ),
        "final_derivative_column_map_nonzeros": int(
            np.count_nonzero(final_column_map)
        ),
        "coordinate80_distinct_direction_values": (
            distinct_direction_values
        ),
        "coordinate80_finite_slope_bm_order": finite_slope_order,
        "direction_contribution_output_rank": direction_output_rank,
        "direction_child_block_ranks": block_ranks,
        "high_base64_digit_block_sizes": high_digit_sizes,
        "high_base64_digit_completion_ranks": (
            high_digit_completion_ranks
        ),
        "infinity_direction_completion_rank": (
            infinity_completion_rank
        ),
        "high_digit_completed_column_shared_rank": shared_column_rank,
        "high_digit_completed_row_shared_rank": shared_row_rank,
        "high_digit_derivative_row_maps": [
            {
                "shape": list(matrix.shape),
                "nonzero": int(np.count_nonzero(matrix)),
                "rank": rank_mod_prime(matrix),
            }
            for matrix in derivative_row_maps
        ],
        "high_digit_derivative_column_maps": [
            {
                "shape": list(matrix.shape),
                "nonzero": int(np.count_nonzero(matrix)),
                "rank": rank_mod_prime(matrix),
            }
            for matrix in derivative_column_maps
        ],
        "high_digit_right_factor_ranks": [
            rank_mod_prime(matrix) for matrix in right_factors
        ],
        "high_digit_right_factor_nonzero_counts": [
            int(np.count_nonzero(matrix)) for matrix in right_factors
        ],
        "high_digit_right_factor_veronese_match_counts": [
            [len(matches) for matches in block]
            for block in right_factor_frame_matches
        ],
        "shared_left_inverse_reconstruction_flags": (
            shared_left_reconstruction_flags
        ),
        "high_digit_value_image_matching_frame_indices": (
            matching_points
        ),
        "high_digit_value_image_rank": value_image_rank,
        "high_digit_origin_veronese_preimages": state_preimages,
        "scope": (
            "Advisor root-free line-profile identity executed on the "
            "actual p67 S133 selector for value and all four variations."
        ),
    }, indent=2))


if __name__ == "__main__":
    main()
