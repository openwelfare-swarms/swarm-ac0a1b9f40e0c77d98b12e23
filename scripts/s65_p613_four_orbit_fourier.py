#!/usr/bin/env python3
"""Four-Frobenius-orbit Fourier/K control with the p64 signed K tensor."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import sympy


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import s65_universal_K_small_family as family  # noqa: E402


P = 613
R = 661
PAIRS = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]


def main() -> None:
    _, frame = family.build_frame_map(P, family.signed_k_tensor())
    frames = np.asarray([frame(index) for index in range(R)], dtype=np.int64)
    symbol = sympy.symbols("t")
    cyclotomic = sum(symbol**power for power in range(R))
    factors = sympy.Poly(
        cyclotomic, symbol, modulus=P
    ).factor_list()[1]
    assert len(factors) == 4
    polynomial = sympy.Poly(factors[0][0], symbol, modulus=P)
    field_degree = polynomial.degree()
    assert field_degree == 165
    coefficients = [
        int(value) % P for value in polynomial.all_coeffs()
    ]

    powers = np.zeros((R, field_degree), dtype=np.int64)
    powers[0, 0] = 1
    for exponent in range(1, R):
        previous = powers[exponent - 1]
        leading = int(previous[field_degree - 1])
        current = np.zeros(field_degree, dtype=np.int64)
        current[1:] = previous[:-1]
        if leading:
            for offset in range(1, field_degree + 1):
                current[field_degree - offset] = (
                    current[field_degree - offset]
                    - leading * coefficients[offset]
                ) % P
        powers[exponent] = current
    def fourier(values, frequency):
        indices = (frequency * np.arange(R)) % R
        selected = powers[indices]
        if values.ndim == 1:
            return (values @ selected) % P
        return (values.T @ selected) % P

    lifted = np.asarray(
        [
            [frames[index][i] * frames[index][j] % P for i, j in PAIRS]
            for index in range(R)
        ],
        dtype=np.int64,
    )

    reduction = powers[field_degree : 2 * field_degree - 1]

    def multiply(left, right):
        product = np.convolve(left, right, mode="full") % P
        return (
            product[:field_degree] + product[field_degree:] @ reduction
        ) % P

    sparse_k = family.signed_k_tensor()
    k_lookup = {}
    for i in range(3):
        for j in range(3):
            matrix = [[0] * 6 for _ in range(6)]
            for left_input, right_input, coefficient in sparse_k[i][j]:
                matrix[left_input][right_input] = coefficient % P
            k_lookup[(i, j)] = matrix

    sample_pairs = [(0, 0), (1, 2), (3, 5), (R - 1, 7)]
    frequencies = {
        frequency % R
        for left, right in sample_pairs
        for frequency in (left, right, left + right, left - right)
    }
    frame_fourier = {
        frequency: fourier(frames, frequency)
        for frequency in frequencies
    }
    quadratic_fourier = {
        frequency: fourier(lifted, frequency)
        for frequency in frequencies
    }
    checks = 0
    mismatches = 0
    for left_frequency, right_frequency in sample_pairs:
        plus = (left_frequency + right_frequency) % R
        minus = (left_frequency - right_frequency) % R
        for left_output in range(3):
            for right_output in range(3):
                left_side = multiply(
                    frame_fourier[left_frequency][left_output],
                    frame_fourier[right_frequency][right_output],
                )
                right_side = np.zeros(field_degree, dtype=np.int64)
                matrix = k_lookup[(left_output, right_output)]
                for left_input in range(6):
                    for right_input in range(6):
                        coefficient = matrix[left_input][right_input]
                        if coefficient:
                            term = multiply(
                                quadratic_fourier[plus][left_input],
                                quadratic_fourier[minus][right_input],
                            )
                            right_side = (
                                right_side + coefficient * term
                            ) % P
                checks += 1
                mismatches += int(not np.array_equal(left_side, right_side))
    assert checks == 36
    assert mismatches == 0

    c_value = d_value = direct_support = None
    support_patterns = [
        (0, 0, 0, 0),
        (0, 1, 1, 1),
        (1, 0, 1, 1),
        (1, 1, 0, 1),
        (1, 1, 1, 0),
        (2, 2, 2, 2),
    ]
    for c in range(1, R):
        d = family.sqrt_mod(-1 - c * c, R)
        if d is None:
            continue
        direct = [0] * len(support_patterns)
        horizontal = np.arange(R, dtype=np.int64)
        for vertical in range(R):
            form2 = (c * vertical + d * horizontal) % R
            form3 = (d * vertical - c * horizontal) % R
            factors = [
                frames[:, 0],
                frames[:, 1],
                frames[:, 2],
            ]
            forms = [
                None,
                horizontal,
                form2,
                form3,
            ]
            for pattern_index, pattern in enumerate(support_patterns):
                first = frames[vertical, pattern[0]]
                second = factors[pattern[1]]
                third = frames[form2, pattern[2]]
                fourth = frames[form3, pattern[3]]
                direct[pattern_index] = (
                    direct[pattern_index]
                    + int(first)
                    * int(
                        np.sum(
                            second * third % P * fourth % P
                        )
                    )
                ) % P
        if direct[-1] == (P - 1) // 2:
            c_value, d_value, direct_support = c, d, direct
            break
    assert direct_support is not None
    assert direct_support[-1] == (P - 1) // 2

    indices_axis = np.arange(R)
    all_fourier = np.zeros(
        (R, field_degree, 3), dtype=np.int64
    )
    for coordinate in range(field_degree):
        phase = powers[
            np.outer(indices_axis, indices_axis) % R, coordinate
        ]
        for frame_coordinate in range(3):
            all_fourier[:, coordinate, frame_coordinate] = (
                phase @ frames[:, frame_coordinate]
            ) % P

    # Newton sums give the traces of 1,t,...,t^(field_degree-1).
    trace_basis = [0] * field_degree
    trace_basis[0] = field_degree % P
    for degree in range(1, field_degree):
        value = degree * coefficients[degree] % P
        for index in range(1, degree):
            value = (
                value + coefficients[index] * trace_basis[degree - index]
            ) % P
        trace_basis[degree] = (-value) % P
    trace_basis_array = np.asarray(trace_basis, dtype=np.int64)
    inverse_field_degree = pow(field_degree, -1, P)

    seen = np.zeros((R, R), dtype=bool)
    totals = [0] * len(support_patterns)
    orbit_count = 0
    for left_frequency in range(R):
        for right_frequency in range(R):
            if seen[left_frequency, right_frequency]:
                continue
            current_left, current_right = (
                left_frequency,
                right_frequency,
            )
            orbit_size = 0
            while not seen[current_left, current_right]:
                seen[current_left, current_right] = True
                orbit_size += 1
                current_left = current_left * P % R
                current_right = current_right * P % R
            form0 = (
                -c_value * left_frequency - d_value * right_frequency
            ) % R
            form1 = (
                -d_value * left_frequency + c_value * right_frequency
            ) % R
            frequencies = [
                form0,
                form1,
                left_frequency,
                right_frequency,
            ]
            for pattern_index, pattern in enumerate(support_patterns):
                product = multiply(
                    multiply(
                        multiply(
                            all_fourier[
                                frequencies[0], :, pattern[0]
                            ],
                            all_fourier[
                                frequencies[1], :, pattern[1]
                            ],
                        ),
                        all_fourier[
                            frequencies[2], :, pattern[2]
                        ],
                    ),
                    all_fourier[
                        frequencies[3], :, pattern[3]
                    ],
                )
                trace = int(product @ trace_basis_array % P)
                totals[pattern_index] = (
                    totals[pattern_index]
                    + orbit_size * trace * inverse_field_degree
                ) % P
            orbit_count += 1
    inverse_r_squared = pow(R * R, -1, P)
    fourier_support = [
        total * inverse_r_squared % P for total in totals
    ]
    assert orbit_count == 2649
    assert fourier_support == direct_support
    print(json.dumps({
        "task": "s65-p64-final-coefficients",
        "p": P,
        "r": R,
        "order_of_p_mod_r": 165,
        "frobenius_orbit_count": 4,
        "cyclotomic_factor_degree": field_degree,
        "K_frequency_equation_checks": checks,
        "K_frequency_equation_mismatches": mismatches,
        "complete_period_form_pair": [c_value, d_value],
        "complete_period_patterns": support_patterns,
        "complete_period_direct_values": direct_support,
        "complete_period_fourier_values": fourier_support,
        "simultaneous_frobenius_pair_orbits": orbit_count,
        "complete_period_match": fourier_support == direct_support,
        "scope": (
            "Small-prime control matching the p64 four-orbit Frobenius "
            "frequency type, using the same signed K tensor."
        ),
    }, indent=2))


if __name__ == "__main__":
    main()
