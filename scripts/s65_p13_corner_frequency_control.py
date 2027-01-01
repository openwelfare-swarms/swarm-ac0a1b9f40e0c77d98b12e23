#!/usr/bin/env python3
"""Direct versus Fourier-trace control for a two-axis corner at p13/r19."""

from __future__ import annotations

import itertools
import json
import sys
from pathlib import Path

import numpy as np
import sympy


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import s65_universal_K_small_family as family  # noqa: E402


P = 13
R = 19
INTERVAL_END = 5


def main() -> None:
    _, frame = family.build_frame_map(P, family.signed_k_tensor())
    frames = np.asarray([frame(index) for index in range(R)], dtype=np.int64)
    chosen = None
    for c in range(1, R):
        d = family.sqrt_mod(-1 - c * c, R)
        if d is None:
            continue
        forms = [(1, 0), (0, 1), (c, d), (d, (-c) % R)]
        if any(
            (forms[i][0] * forms[j][1] - forms[i][1] * forms[j][0]) % R == 0
            for i in range(4)
            for j in range(i)
        ):
            continue
        direct = 0
        for s in range(INTERVAL_END):
            for h in range(INTERVAL_END):
                addresses = [
                    (a * s + b * h) % R for a, b in forms
                ]
                direct = (
                    direct
                    + int(
                        frames[addresses[0], 2]
                        * frames[addresses[1], 2]
                        % P
                        * frames[addresses[2], 2]
                        % P
                        * frames[addresses[3], 2]
                    )
                ) % P
        if direct:
            chosen = (c, d, direct)
            break
    assert chosen is not None
    c, d, direct = chosen

    symbol = sympy.symbols("t")
    cyclotomic = sum(symbol**power for power in range(R))
    factors = sympy.Poly(
        cyclotomic, symbol, modulus=P
    ).factor_list()[1]
    assert len(factors) == 1
    polynomial = sympy.Poly(factors[0][0], symbol, modulus=P)
    coefficients = [
        int(value) % P for value in polynomial.all_coeffs()
    ]
    field_degree = R - 1
    assert polynomial.degree() == field_degree
    power_count = max(R, 2 * field_degree - 1)
    powers = np.zeros((power_count, field_degree), dtype=np.int64)
    powers[0, 0] = 1
    for exponent in range(1, power_count):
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

    indices = np.arange(R)
    fourier = np.zeros((R, field_degree), dtype=np.int64)
    for coordinate in range(field_degree):
        phase = powers[np.outer(indices, indices) % R, coordinate]
        fourier[:, coordinate] = phase @ frames[:, 2] % P

    weight_fourier = np.zeros((R, field_degree), dtype=np.int64)
    for frequency in range(R):
        result = np.zeros(field_degree, dtype=np.int64)
        for source in range(INTERVAL_END):
            result = (
                result
                + powers[frequency * source % R]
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

    seen = np.zeros((R, R, R, R), dtype=bool)
    total = 0
    orbits = 0
    for first, second, third, fourth in itertools.product(range(R), repeat=4):
        if seen[first, second, third, fourth]:
            continue
        current = [first, second, third, fourth]
        size = 0
        while not seen[tuple(current)]:
            seen[tuple(current)] = True
            size += 1
            current = [entry * P % R for entry in current]
        argument_s = (first + c * third + d * fourth) % R
        argument_h = (second + d * third - c * fourth) % R
        product = multiply(
            multiply(fourier[first], fourier[second]),
            multiply(fourier[third], fourier[fourth]),
        )
        product = multiply(
            product, weight_fourier[(-argument_s) % R]
        )
        product = multiply(
            product, weight_fourier[(-argument_h) % R]
        )
        trace = int(product @ trace_basis % P)
        total = total + size * trace * inverse_degree
        total %= P
        orbits += 1
    fourier_value = total * pow(R**4, -1, P) % P
    assert fourier_value == direct
    print(json.dumps({
        "task": "s65-p64-final-coefficients",
        "p": P,
        "r": R,
        "corner_forms_c_d": [c, d],
        "corner_side": INTERVAL_END,
        "direct_corner_S2222": direct,
        "fourier_corner_S2222": fourier_value,
        "frequency_quadruple_orbits": orbits,
        "match": fourier_value == direct,
    }, indent=2))


if __name__ == "__main__":
    main()
