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

    def multiply(left, right):
        product = np.convolve(left, right, mode="full") % P
        for degree in range(2 * field_degree - 2, field_degree - 1, -1):
            coefficient = int(product[degree]) % P
            if coefficient:
                for offset in range(1, field_degree + 1):
                    product[degree - offset] = (
                        product[degree - offset]
                        - coefficient * coefficients[offset]
                    ) % P
        return product[:field_degree]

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
    print(json.dumps({
        "task": "s65-p64-final-coefficients",
        "p": P,
        "r": R,
        "order_of_p_mod_r": 165,
        "frobenius_orbit_count": 4,
        "cyclotomic_factor_degree": field_degree,
        "K_frequency_equation_checks": checks,
        "K_frequency_equation_mismatches": mismatches,
        "scope": (
            "Small-prime control matching the p64 four-orbit Frobenius "
            "frequency type, using the same signed K tensor."
        ),
    }, indent=2))


if __name__ == "__main__":
    main()
