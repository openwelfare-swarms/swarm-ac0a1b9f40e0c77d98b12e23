#!/usr/bin/env python3
"""Direct versus Fourier-trace control for a weighted strip at p67."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import sympy


ROOT = Path(__file__).resolve().parents[1]
TABLE = (
    ROOT.parent
    / "majorplayer-chair/artifacts/finite-ring-tables-67-313-16693"
    / "table_67_73.json"
)
P = 67
R = 73
FORM2 = (7, 60)
FORM3 = (60, 66)
C = 7
D = 60
INTERVAL_END = 10


def main() -> None:
    frames = np.asarray(
        [
            [int(value) % P for value in row]
            for row in json.loads(TABLE.read_text())["F"]
        ],
        dtype=np.int64,
    )
    direct = 0
    horizontal = np.arange(R, dtype=np.int64)
    for vertical in range(INTERVAL_END):
        form2 = (C * vertical + D * horizontal) % R
        form3 = (D * vertical - C * horizontal) % R
        direct = (
            direct
            + int(frames[vertical, 2])
            * int(
                np.sum(
                    frames[:, 2]
                    * frames[form2, 2]
                    % P
                    * frames[form3, 2]
                    % P
                )
            )
        ) % P

    symbol = sympy.symbols("t")
    cyclotomic = sum(symbol**power for power in range(R))
    factor = sympy.Poly(
        cyclotomic, symbol, modulus=P
    ).factor_list()[1][0][0]
    polynomial = sympy.Poly(factor, symbol, modulus=P)
    coefficients = [
        int(value) % P for value in polynomial.all_coeffs()
    ]
    field_degree = 36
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
    reduction = powers[field_degree : 2 * field_degree - 1]

    def multiply(left, right):
        product = np.convolve(left, right, mode="full") % P
        return (
            product[:field_degree] + product[field_degree:] @ reduction
        ) % P

    weights = frames[:, 2]
    indices = np.arange(R)
    fourier = np.zeros((R, field_degree), dtype=np.int64)
    for coordinate in range(field_degree):
        phase = powers[np.outer(indices, indices) % R, coordinate]
        fourier[:, coordinate] = phase @ weights % P

    weight_fourier = np.zeros((R, field_degree), dtype=np.int64)
    for frequency in range(R):
        result = np.zeros(field_degree, dtype=np.int64)
        for source in range(INTERVAL_END):
            result = (
                result
                + powers[(-frequency * source) % R]
            ) % P
        weight_fourier[frequency] = result

    trace_basis = [0] * field_degree
    trace_basis[0] = field_degree % P
    for degree in range(1, field_degree):
        value = degree * coefficients[degree] % P
        for index in range(1, degree):
            value = (
                value
                + coefficients[index] * trace_basis[degree - index]
            ) % P
        trace_basis[degree] = (-value) % P
    trace_basis = np.asarray(trace_basis, dtype=np.int64)
    inverse_degree = pow(field_degree, -1, P)

    seen = np.zeros((R, R, R), dtype=bool)
    total = 0
    orbits = 0
    for first in range(R):
        for second in range(R):
            for third in range(R):
                if seen[first, second, third]:
                    continue
                a, b, c = first, second, third
                size = 0
                while not seen[a, b, c]:
                    seen[a, b, c] = True
                    size += 1
                    a = a * P % R
                    b = b * P % R
                    c = c * P % R
                form1 = (-D * second + C * third) % R
                argument = (first + C * second + D * third) % R
                product = multiply(
                    multiply(fourier[first], fourier[form1]),
                    multiply(fourier[second], fourier[third]),
                )
                product = multiply(
                    product, weight_fourier[(-argument) % R]
                )
                trace = int(product @ trace_basis % P)
                total = (
                    total + size * trace * inverse_degree
                ) % P
                orbits += 1
    fourier_value = total * pow(R**3, -1, P) % P
    assert fourier_value == direct
    print(json.dumps({
        "task": "s65-p64-final-coefficients",
        "p": P,
        "r": R,
        "weighted_strip_interval": [0, INTERVAL_END],
        "direct_weighted_S2222": direct,
        "fourier_weighted_S2222": fourier_value,
        "frequency_triple_orbits": orbits,
        "match": fourier_value == direct,
    }, indent=2))


if __name__ == "__main__":
    main()
