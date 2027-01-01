#!/usr/bin/env python3
"""Exact smaller signed-K H0 block-rank control."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "scripts")]

import s65_universal_K_small_family as universal  # noqa: E402


P = 5059
R = 5179
BASE = 4096
LEADING = 16
LOWER = 64


def rank_mod_p(matrix: np.ndarray) -> int:
    work = np.asarray(matrix, dtype=np.int64).copy() % P
    rows, columns = work.shape
    rank = 0
    for column in range(columns):
        nonzero = np.nonzero(work[rank:, column])[0]
        if len(nonzero) == 0:
            continue
        pivot = rank + int(nonzero[0])
        work[[rank, pivot]] = work[[pivot, rank]]
        work[rank] = (
            work[rank] * pow(int(work[rank, column]), -1, P)
        ) % P
        factors = work[:, column].copy()
        factors[rank] = 0
        update_rows = np.nonzero(factors)[0]
        if len(update_rows):
            work[update_rows] = (
                work[update_rows]
                - factors[update_rows, None] * work[rank]
            ) % P
        rank += 1
        if rank == rows:
            break
    return rank


def fwht(values: np.ndarray) -> np.ndarray:
    out = np.asarray(values, dtype=np.int64).copy()
    length = 1
    while length < len(out):
        for start in range(0, len(out), 2 * length):
            for index in range(length):
                left = int(out[start + index])
                right = int(out[start + length + index])
                out[start + index] = (left + right) % P
                out[start + length + index] = (left - right) % P
        length *= 2
    return out


def berlekamp_massey(sequence: np.ndarray) -> int:
    connection = [1]
    previous = [1]
    length = 0
    shift = 1
    discrepancy_value = 1
    for position, raw in enumerate(sequence):
        discrepancy = int(raw)
        for index in range(1, length + 1):
            discrepancy = (
                discrepancy
                + connection[index] * int(sequence[position - index])
            ) % P
        if discrepancy == 0:
            shift += 1
            continue
        saved = connection[:]
        factor = discrepancy * pow(discrepancy_value, -1, P) % P
        if len(connection) < len(previous) + shift:
            connection += [0] * (
                len(previous) + shift - len(connection)
            )
        for index, coefficient in enumerate(previous):
            connection[index + shift] = (
                connection[index + shift] - factor * coefficient
            ) % P
        if 2 * length <= position:
            length = position + 1 - length
            previous = saved
            discrepancy_value = discrepancy
            shift = 1
        else:
            shift += 1
    return length


def main() -> None:
    tensor = universal.signed_k_tensor()
    r, frame = universal.build_frame_map(P, tensor)
    assert (P, R, r) == (5059, 5179, 5179)
    assert [(R >> (6 * index)) & 63 for index in range(3)] == [59, 16, 1]

    frames = [[0, 0, 1], frame(1)]
    v2_frames = [
        universal.v2(frames[0], P),
        universal.v2(frames[1], P),
    ]
    inverse_seed_2 = pow(frames[1][2], -1, P)
    column_terms = [
        len(tensor[row][2]) for row in range(3)
    ]
    column_constant_products = sum(
        1
        for row in range(3)
        for _, _, coefficient in tensor[row][2]
        if coefficient not in (1, -1)
    )
    kcol2_gates = (
        sum(column_terms)
        + column_constant_products
        + sum(max(0, count - 1) for count in column_terms)
    )
    inverse_gates = (
        (P - 2).bit_length() - 1 + (P - 2).bit_count() - 1
    )
    frame_generation_gates = (
        12 + inverse_gates + (R - 2) * kcol2_gates
    )
    for index in range(2, R):
        left, right = index // 2, (index + 1) // 2
        product = universal.act(
            v2_frames[left],
            v2_frames[right],
            tensor,
            P,
        )
        value = [product[column * 3 + 2] for column in range(3)]
        if index & 1:
            value = [entry * inverse_seed_2 % P for entry in value]
            frame_generation_gates += 3
        frames.append(value)
        v2_frames.append(universal.v2(value, P))
        frame_generation_gates += 6

    for left, right in [(1, 2), (3, 5), (R - 1, 7), (123, 456)]:
        actual = universal.act(
            v2_frames[left],
            v2_frames[right],
            tensor,
            P,
        )
        expected = [
            frames[(left + right) % R][row]
            * frames[(left - right) % R][column]
            % P
            for row in range(3)
            for column in range(3)
        ]
        assert actual == expected

    def square_root(value: int) -> int | None:
        for root in range(R):
            if root * root % R == value % R:
                return root
        return None

    forms = None
    for c in range(R):
        d = square_root(-1 - c * c)
        if d is not None:
            forms = [[1, 0], [0, 1], [c, d], [d, (-c) % R]]
            break
    assert forms is not None

    cyclic_row = np.asarray(
        [
            np.prod(
                [
                    frames[(a * BASE + b * h) % R][2]
                    for a, b in forms
                ]
            )
            % P
            for h in range(R)
        ],
        dtype=np.int64,
    )
    affine_points = []
    for h in range(R):
        inverse = pow(int(frames[h][2]), -1, P)
        affine_points.append(
            (
                int(frames[h][0]) * inverse % P,
                int(frames[h][1]) * inverse % P,
            )
        )

    telescoping_tests = {}
    for degree_limit in (2, 4, 6, 8, 10):
        columns = []
        for power_u in range(degree_limit + 1):
            for power_v in range(degree_limit + 1 - power_u):
                values = np.asarray(
                    [
                        pow(u, power_u, P) * pow(v, power_v, P) % P
                        for u, v in affine_points
                    ],
                    dtype=np.int64,
                )
                columns.append((np.roll(values, -1) - values) % P)
        columns.append(np.ones(R, dtype=np.int64))
        coefficient_matrix = np.column_stack(columns)
        coefficient_rank = rank_mod_p(coefficient_matrix)
        augmented_rank = rank_mod_p(
            np.column_stack([coefficient_matrix, cyclic_row])
        )
        assert augmented_rank == coefficient_rank + 1
        telescoping_tests[str(degree_limit)] = {
            "basis_columns": len(columns),
            "coefficient_rank": coefficient_rank,
            "augmented_rank": augmented_rank,
            "consistent": False,
        }

    h0 = np.zeros((LEADING, LEADING, 81), dtype=np.int64)
    root_length = LEADING * LOWER
    integrand80 = np.empty((root_length, root_length), dtype=np.int64)
    for leading_s in range(LEADING):
        for leading_h in range(LEADING):
            accumulator = np.zeros((3, 3, 3, 3), dtype=np.int64)
            for low_s in range(LOWER):
                s = BASE + 64 * leading_s + low_s
                for low_h in range(LOWER):
                    h = BASE + 64 * leading_h + low_h
                    values = [
                        frames[(a * s + b * h) % R] for a, b in forms
                    ]
                    integrand80[
                        64 * leading_s + low_s,
                        64 * leading_h + low_h,
                    ] = (
                        values[0][2]
                        * values[1][2]
                        % P
                        * values[2][2]
                        % P
                        * values[3][2]
                        % P
                    )
                    accumulator = (
                        accumulator
                        + np.einsum(
                            "a,b,c,d->abcd",
                            values[0],
                            values[1],
                            values[2],
                            values[3],
                        )
                    ) % P
            h0[leading_s, leading_h] = accumulator.reshape(81)

    coordinate_ranks = [
        rank_mod_p(h0[:, :, coordinate]) for coordinate in range(81)
    ]
    rank_histogram = {
        str(rank): coordinate_ranks.count(rank)
        for rank in sorted(set(coordinate_ranks))
    }
    assert rank_histogram == {"16": 81}
    row_unfolding_rank = rank_mod_p(h0.reshape(LEADING, -1))
    column_unfolding_rank = rank_mod_p(
        h0.transpose(1, 0, 2).reshape(LEADING, -1)
    )
    coordinate_unfolding_rank = rank_mod_p(
        h0.transpose(2, 0, 1).reshape(81, -1)
    )
    assert row_unfolding_rank == 16
    assert column_unfolding_rank == 16
    assert coordinate_unfolding_rank == 81
    scalar_root_rank = rank_mod_p(integrand80)
    assert scalar_root_rank == root_length
    row_recurrence_order = berlekamp_massey(integrand80[0, :])
    column_recurrence_order = berlekamp_massey(integrand80[:, 0])
    assert (row_recurrence_order, column_recurrence_order) == (512, 512)
    power_orders = {}
    for exponent in range(-4, 13):
        if exponent == 0:
            continue
        sequence = np.asarray(
            [
                pow(int(value), exponent, P)
                for value in integrand80[0, :]
            ],
            dtype=np.int64,
        )
        power_orders[exponent] = berlekamp_massey(sequence)
    assert set(power_orders.values()) == {512}

    coordinate = h0[:, :, 80]
    walsh = np.asarray(
        [fwht(coordinate[:, column]) for column in range(LEADING)]
    ).T
    walsh = np.asarray(
        [fwht(walsh[row, :]) for row in range(LEADING)]
    )
    walsh_nonzero = int(np.count_nonzero(walsh))
    walsh_rank = rank_mod_p(walsh)
    assert (walsh_nonzero, walsh_rank) == (256, 16)

    root_total = np.sum(h0, axis=(0, 1)) % P
    point_gates = (
        (LEADING * LOWER) ** 2 * (99 + 81)
    )
    total_gates = frame_generation_gates + point_gates
    result_hash = sum(
        int(value) * (index + 1)
        for index, value in enumerate(root_total)
    ) & ((1 << 64) - 1)

    result = {
        "task": "s65-p64-final-coefficients",
        "p": P,
        "r": R,
        "r_base64_low_to_high": [59, 16, 1],
        "root": {
            "base": BASE,
            "length": LEADING * LOWER,
            "leading_digit_count": LEADING,
            "lower_digit_length": LOWER,
        },
        "h0_shape": [LEADING, LEADING, 81],
        "cell_points": LOWER * LOWER,
        "total_points": (LEADING * LOWER) ** 2,
        "coordinate_rank_histogram": rank_histogram,
        "row_unfolding_rank": row_unfolding_rank,
        "column_unfolding_rank": column_unfolding_rank,
        "coordinate_unfolding_rank": coordinate_unfolding_rank,
        "tensor_mode_ranks": [
            row_unfolding_rank,
            column_unfolding_rank,
            coordinate_unfolding_rank,
        ],
        "coordinate80_root_matrix_rank": scalar_root_rank,
        "coordinate80_root_matrix_dimension": root_length,
        "coordinate80_row_recurrence_order": row_recurrence_order,
        "coordinate80_column_recurrence_order": column_recurrence_order,
        "coordinate80_nonzero_power_bm_orders": {
            str(exponent): order
            for exponent, order in power_orders.items()
        },
        "cyclic_row_telescoping_tests": telescoping_tests,
        "coordinate80_walsh_nonzero": walsh_nonzero,
        "coordinate80_walsh_entries": LEADING * LEADING,
        "coordinate80_walsh_rank": walsh_rank,
        "root_value_ledger": {
            "k_col2_nonzero_terms": sum(column_terms),
            "k_col2_gates": kcol2_gates,
            "seed_inverse_gates": inverse_gates,
            "frame_generation_gates": frame_generation_gates,
            "point_tensor_gates_per_point": 99 + 81,
            "point_tensor_gates": point_gates,
            "total_gates": total_gates,
            "root_total_weighted_hash_mod_2_64": result_hash,
        },
        "scope": (
            "Exact signed-K smaller control. The q=1 H0 block is full "
            "rank in every output coordinate and its Walsh transform "
            "is dense. All three tensor unfoldings are full rank "
            "(16,16,81), and the raw scalar integrand root matrix has "
            "full rank1024. No single-mode or scalar-root linear "
            "compression exists on this control, and the first coordinate "
            "row/column both have half-maximal BM order512. Unrestricted "
            "nonlinear sums remain open; pointwise exponents -4..12 "
            "also retain BM order512."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
