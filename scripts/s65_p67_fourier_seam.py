#!/usr/bin/env python3
"""Construct the actual p67 frame Fourier frequencies in a degree-36 field."""

from __future__ import annotations

import json
from pathlib import Path

import sympy


ROOT = Path(__file__).resolve().parents[1]
TABLE = (
    ROOT.parent
    / "majorplayer-chair/artifacts/finite-ring-tables-67-313-16693"
    / "table_67_73.json"
)
P = 67
R = 73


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
    assert degrees == [36, 36]
    polynomial = sympy.Poly(
        factors[0][0], symbol, modulus=P
    )
    coefficients = [
        int(value) % P
        for value in polynomial.all_coeffs()
    ]
    assert len(coefficients) == 37
    field_degree = 36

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

    def evaluate(values, point):
        result = [0] * field_degree
        point_power = [0] * field_degree
        point_power[0] = 1
        for coefficient in values:
            if coefficient:
                for index in range(field_degree):
                    result[index] = (
                        result[index]
                        + coefficient * point_power[index]
                    ) % P
            point_power = multiply(point_power, point)
        return result

    def reciprocal(value):
        result = [0] * field_degree
        result[0] = 1
        base = value
        exponent = P**field_degree - 2
        while exponent:
            if exponent & 1:
                result = multiply(result, base)
            base = multiply(base, base)
            exponent //= 2
        return result

    nonzero = 0
    ratios_in_base = 0
    first_ratio = None
    for frequency in range(1, R):
        point = power_of_t(frequency)
        fourier = [
            evaluate(
                [frames[index][coordinate] for index in range(R)],
                point,
            )
            for coordinate in range(3)
        ]
        if any(fourier[0]):
            nonzero += 1
            ratio_first = multiply(
                fourier[1], reciprocal(fourier[0])
            )
            ratio_second = multiply(
                fourier[2], reciprocal(fourier[0])
            )
            if not any(ratio_first[1:]) and not any(ratio_second[1:]):
                ratios_in_base += 1
            if first_ratio is None:
                first_ratio = ratio_first
    assert nonzero == 72
    assert ratios_in_base == 0
    print(json.dumps({
        "task": "s65-p64-final-coefficients",
        "p": P,
        "r": R,
        "cyclotomic_factor_degrees": degrees,
        "nonzero_fourier_frequencies": nonzero,
        "coordinate_ratios_in_Fp": ratios_in_base,
        "sample_ratio_coordinates": first_ratio[:8],
        "scope": (
            "Actual p67 frequency-field seam: every nonzero Fourier vector "
            "is nonzero, while coordinate ratios are not base-field scalars."
        ),
    }, indent=2))


if __name__ == "__main__":
    main()
