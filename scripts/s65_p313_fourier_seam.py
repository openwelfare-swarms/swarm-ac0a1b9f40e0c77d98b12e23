#!/usr/bin/env python3
"""Second-scale Fourier-field and K-equation control at p313/r349."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import sympy


ROOT = Path(__file__).resolve().parents[1]
TABLE = (
    ROOT.parent
    / "majorplayer-chair/artifacts/finite-ring-tables-67-313-16693"
    / "table_313_349.json"
)
P = 313
R = 349
PAIRS = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]


def recover_k(frames):
    def lifted(frame):
        return np.asarray(
            [frame[i] * frame[j] % P for i, j in PAIRS],
            dtype=np.int64,
        )

    matrix_rows = []
    target_rows = []
    for index in range(55):
        left = index + 1
        right = (index * index + 3) % R
        left_lift = lifted(frames[left])
        right_lift = lifted(frames[right])
        target = [
            frames[(left + right) % R][i]
            * frames[(left - right) % R][j]
            % P
            for i in range(3)
            for j in range(3)
        ]
        outer = np.outer(left_lift, right_lift).reshape(36) % P
        for output in range(9):
            row = np.zeros(324, dtype=np.int64)
            row[output * 36 : (output + 1) * 36] = outer
            matrix_rows.append(row)
            target_rows.append(target[output])
    original = np.asarray(matrix_rows, dtype=np.int64)
    rhs_original = np.asarray(target_rows, dtype=np.int64)
    work = original.copy()
    rhs = rhs_original.copy()
    rank = 0
    pivots = []
    for column in range(324):
        pivot = next(
            (
                row
                for row in range(rank, len(work))
                if work[row, column]
            ),
            None,
        )
        if pivot is None:
            continue
        work[[rank, pivot]] = work[[pivot, rank]]
        rhs[[rank, pivot]] = rhs[[pivot, rank]]
        inverse = pow(int(work[rank, column]), -1, P)
        work[rank] = work[rank] * inverse % P
        rhs[rank] = rhs[rank] * inverse % P
        mask = np.arange(len(work)) != rank
        factors = work[:, column].copy()
        work[mask] = (
            work[mask] - factors[mask, None] * work[rank]
        ) % P
        rhs[mask] = (rhs[mask] - factors[mask] * rhs[rank]) % P
        pivots.append(column)
        rank += 1
    solution = np.zeros(324, dtype=np.int64)
    for row, column in enumerate(pivots):
        solution[column] = rhs[row]
    assert rank == 324
    assert not np.any((original @ solution - rhs_original) % P)
    tensor = solution.reshape(3, 3, 6, 6)
    assert np.count_nonzero(tensor) == 48
    return tensor


def main() -> None:
    frames = [
        [int(value) % P for value in row]
        for row in json.loads(TABLE.read_text())["F"]
    ]
    symbol = sympy.symbols("t")
    cyclotomic = sum(symbol**power for power in range(R))
    factors = sympy.Poly(
        cyclotomic, symbol, modulus=P
    ).factor_list()[1]
    degrees = sorted(
        sympy.Poly(factor, symbol, modulus=P).degree()
        for factor, _multiplicity in factors
    )
    assert degrees == [29] * 12
    polynomial = sympy.Poly(factors[0][0], symbol, modulus=P)
    coefficients = [
        int(value) % P for value in polynomial.all_coeffs()
    ]
    field_degree = 29

    def multiply(left, right):
        product = [0] * (2 * field_degree - 1)
        for i, x in enumerate(left):
            if x:
                for j, y in enumerate(right):
                    if y:
                        product[i + j] = (
                            product[i + j] + x * y
                        ) % P
        for degree in range(
            len(product) - 1, field_degree - 1, -1
        ):
            coefficient = product[degree] % P
            if coefficient:
                for offset in range(1, field_degree + 1):
                    product[degree - offset] = (
                        product[degree - offset]
                        - coefficient * coefficients[offset]
                    ) % P
        return product[:field_degree]

    def power_of_t(exponent):
        result = [0] * field_degree
        result[0] = 1
        base = [0] * field_degree
        base[1] = 1
        while exponent:
            if exponent & 1:
                result = multiply(result, base)
            base = multiply(base, base)
            exponent //= 2
        return result

    def evaluate_frame(point):
        results = [[0] * field_degree for _ in range(3)]
        point_power = [0] * field_degree
        point_power[0] = 1
        for frame in frames:
            for coordinate in range(3):
                coefficient = frame[coordinate]
                if coefficient:
                    result = results[coordinate]
                    for index in range(field_degree):
                        result[index] = (
                            result[index]
                            + coefficient * point_power[index]
                        ) % P
            point_power = multiply(point_power, point)
        return results

    fourier = [
        evaluate_frame(power_of_t(frequency))
        for frequency in range(R)
    ]
    tensor = recover_k(frames)
    inverse_r = pow(R, -1, P)
    sample_pairs = [(R - 1, 1)]
    needed = {
        (frequency % R)
        for left, right in sample_pairs
        for frequency in (left + right, left - right)
    }

    def quadratic_fourier(pair_index, frequency):
        left_coordinate, right_coordinate = PAIRS[pair_index]
        result = [0] * field_degree
        for intermediate in range(R):
            product = multiply(
                fourier[intermediate][left_coordinate],
                fourier[(frequency - intermediate) % R][right_coordinate],
            )
            for index in range(field_degree):
                result[index] = (
                    result[index] + product[index]
                ) % P
        return [entry * inverse_r % P for entry in result]

    quadratic = {
        (pair_index, frequency): quadratic_fourier(
            pair_index, frequency
        )
        for pair_index in range(6)
        for frequency in needed
    }
    checks = 0
    mismatches = 0
    for left_frequency, right_frequency in sample_pairs:
        plus = (left_frequency + right_frequency) % R
        minus = (left_frequency - right_frequency) % R
        for left_output in range(3):
            for right_output in range(3):
                left_side = multiply(
                    fourier[left_frequency][left_output],
                    fourier[right_frequency][right_output],
                )
                right_side = [0] * field_degree
                for left_input in range(6):
                    for right_input in range(6):
                        coefficient = int(
                            tensor[
                                left_output,
                                right_output,
                                left_input,
                                right_input,
                            ]
                        )
                        if coefficient:
                            term = multiply(
                                quadratic[(left_input, plus)],
                                quadratic[(right_input, minus)],
                            )
                            for index in range(field_degree):
                                right_side[index] = (
                                    right_side[index]
                                    + coefficient * term[index]
                                ) % P
                checks += 1
                mismatches += int(left_side != right_side)
    assert checks == 9
    assert mismatches == 0
    print(json.dumps({
        "task": "s65-p64-final-coefficients",
        "p": P,
        "r": R,
        "cyclotomic_factor_count": 12,
        "cyclotomic_factor_degree": 29,
        "recovered_K_rank": 324,
        "recovered_K_nonzeros": 48,
        "K_frequency_equation_checks": checks,
        "K_frequency_equation_mismatches": mismatches,
    }, indent=2))


if __name__ == "__main__":
    main()
