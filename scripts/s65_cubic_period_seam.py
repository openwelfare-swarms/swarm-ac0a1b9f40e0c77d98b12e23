#!/usr/bin/env python3
"""Executable cubic Gaussian-period seam for the p64 complete-period scalar."""

from __future__ import annotations

import json
from pathlib import Path


CONTROLS = [(67, 73, 7, 36), (139, 163, 25, 24), (163, 139, -23, 139)]
ROOT = Path(__file__).resolve().parents[1]


def primitive_root(p: int) -> int:
    return next(
        candidate
        for candidate in range(2, p)
        if len({pow(candidate, k, p) for k in range(p - 1)}) == p - 1
    )


def field_power(value, exponent: int, p: int, cubic):
    def multiply(left, right):
        product = [0] * 5
        for i in range(3):
            for j in range(3):
                product[i + j] = (
                    product[i + j] + left[i] * right[j]
                ) % p
        a, b, c = cubic[2], cubic[1], cubic[0]
        for degree in (4, 3):
            coefficient = product[degree]
            if coefficient:
                product[degree - 1] = (
                    product[degree - 1] - coefficient * a
                ) % p
                product[degree - 2] = (
                    product[degree - 2] - coefficient * b
                ) % p
                product[degree - 3] = (
                    product[degree - 3] - coefficient * c
                ) % p
        return product[:3]

    result = [1, 0, 0]
    base = [value[0] % p, value[1] % p, value[2] % p]
    while exponent:
        if exponent & 1:
            result = multiply(result, base)
        base = multiply(base, base)
        exponent //= 2
    return result


def add(left, right, p: int):
    return [(a + b) % p for a, b in zip(left, right)]


def scale(value, coefficient: int, p: int):
    return [entry * coefficient % p for entry in value]


def main() -> None:
    controls = []
    for p, r, signed_l, expected_norm in CONTROLS:
        L = signed_l if signed_l % 3 == 1 else -signed_l
        cubic = [
            (-(r * (L + 3) - 1) // 27) % p,
            (-(r - 1) // 3) % p,
            1,
        ]
        generator = [0, 1, 0]
        frobenius = field_power(generator, p, p, cubic)
        assert frobenius[1] or frobenius[2]
        periods = [
            generator,
            frobenius,
            field_power(generator, p * p, p, cubic),
        ]
        omega = pow(primitive_root(p), (p - 1) // 3, p)
        fourier = add(
            add(periods[0], scale(periods[1], omega, p), p),
            scale(periods[2], omega * omega % p, p),
            p,
        )
        conjugates = [
            field_power(fourier, p**index, p, cubic) for index in range(3)
        ]
        trace = add(add(conjugates[0], conjugates[1], p), conjugates[2], p)
        # Compute B0*B1 + B1*B2 + B2*B0 explicitly in the cubic field.
        def multiply(left, right):
            product = [0] * 5
            for i in range(3):
                for j in range(3):
                    product[i + j] = (
                        product[i + j] + left[i] * right[j]
                    ) % p
            a, b, c = cubic[2], cubic[1], cubic[0]
            for degree in (4, 3):
                coefficient = product[degree]
                if coefficient:
                    product[degree - 1] = (
                        product[degree - 1] - coefficient * a
                    ) % p
                    product[degree - 2] = (
                        product[degree - 2] - coefficient * b
                    ) % p
                    product[degree - 3] = (
                        product[degree - 3] - coefficient * c
                    ) % p
            return product[:3]

        pair_sum = add(
            add(
                multiply(conjugates[0], conjugates[1]),
                multiply(conjugates[1], conjugates[2]),
                p,
            ),
            multiply(conjugates[2], conjugates[0]),
            p,
        )
        norm = multiply(multiply(conjugates[0], conjugates[1]), conjugates[2])
        assert trace == [0, 0, 0]
        assert pair_sum == [0, 0, 0]
        assert norm[1] == norm[2] == 0
        assert norm[0] == expected_norm
        frobenius_ratio = multiply(
            field_power(fourier, p, p, cubic),
            field_power(fourier, p**3 - 2, p, cubic),
        )
        assert frobenius_ratio == [omega * omega % p, 0, 0]
        controls.append({
            "p": p,
            "r": r,
            "L": L,
            "omega": omega,
            "B": fourier,
            "B_p": conjugates[1],
            "B_p2": conjugates[2],
            "norm_B_cubed": norm[0],
            "frobenius_ratio": frobenius_ratio[0],
            "trace": trace,
            "pair_sum": pair_sum,
        })
    table = json.loads(
        (
            ROOT.parent
            / "majorplayer-chair/artifacts/finite-ring-tables-67-313-16693"
            / "table_67_73.json"
        ).read_text()
    )
    p67 = 67
    r67 = 73
    frames = [[int(value) % p67 for value in row] for row in table["F"]]
    correlations = {}
    for coordinate in (0, 2):
        values = []
        for shift in range(1, r67):
            values.append(
                sum(
                    frames[index][coordinate]
                    * frames[(index + shift) % r67][coordinate]
                    for index in range(r67)
                )
                % p67
            )
        correlations[str(coordinate)] = {
            "distinct_values": len(set(values)),
            "values": sorted(set(values)),
        }
    assert correlations["0"]["distinct_values"] == 11
    assert correlations["2"]["distinct_values"] == 12
    period_output_controls = [
        (67, 36, 27),
        (139, 24, 56),
        (163, 139, 43),
    ]
    monomial_exponents = []
    for exponent in range(-20, 21):
        if all(
            (
                pow(norm, exponent, p)
                if exponent >= 0
                else pow(pow(norm, -exponent, p), -1, p)
            )
            == output
            for p, norm, output in period_output_controls
        ):
            monomial_exponents.append(exponent)
    assert not monomial_exponents
    alignment = json.loads(
        (ROOT / "reports/s15-64bit-alignment.json").read_text()
    )
    p64, r64 = alignment["p"], alignment["r"]
    L64 = 1 + r64 - p64
    assert L64 % 3 == 1
    cubic64 = [
        (-(r64 * (L64 + 3) - 1) // 27) % p64,
        (-(r64 - 1) // 3) % p64,
        1,
    ]
    generator64 = [0, 1, 0]
    frobenius64 = field_power(generator64, p64, p64, cubic64)
    assert frobenius64[1] or frobenius64[2]
    periods64 = [
        generator64,
        frobenius64,
        field_power(generator64, p64 * p64, p64, cubic64),
    ]
    sqrt_minus_three = pow(p64 - 3, (p64 + 1) // 4, p64)
    assert sqrt_minus_three * sqrt_minus_three % p64 == p64 - 3
    omega64 = (
        (-1 + sqrt_minus_three) * pow(2, -1, p64)
    ) % p64
    assert (omega64 * omega64 + omega64 + 1) % p64 == 0
    branch_inputs64 = []
    for choice in (omega64, omega64 * omega64 % p64):
        fourier = add(
            add(
                periods64[0],
                scale(periods64[1], choice, p64),
                p64,
            ),
            scale(periods64[2], choice * choice % p64, p64),
            p64,
        )
        cube = field_power(fourier, 3, p64, cubic64)
        assert cube[1] == cube[2] == 0
        branch_inputs64.append((choice, fourier, cube[0]))
    assert branch_inputs64[1][2] == L64 - 1
    omega64 = branch_inputs64[0][0]
    fourier64 = branch_inputs64[0][1]
    conjugates64 = [
        field_power(fourier64, p64**index, p64, cubic64)
        for index in range(3)
    ]

    def multiply64(left, right):
        product = [0] * 5
        for i in range(3):
            for j in range(3):
                product[i + j] = (
                    product[i + j] + left[i] * right[j]
                ) % p64
        a, b, c = cubic64[2], cubic64[1], cubic64[0]
        for degree in (4, 3):
            coefficient = product[degree]
            if coefficient:
                product[degree - 1] = (
                    product[degree - 1] - coefficient * a
                ) % p64
                product[degree - 2] = (
                    product[degree - 2] - coefficient * b
                ) % p64
                product[degree - 3] = (
                    product[degree - 3] - coefficient * c
                ) % p64
        return product[:3]

    trace64 = add(
        add(conjugates64[0], conjugates64[1], p64),
        conjugates64[2],
        p64,
    )
    pair64 = add(
        add(
            multiply64(conjugates64[0], conjugates64[1]),
            multiply64(conjugates64[1], conjugates64[2]),
            p64,
        ),
        multiply64(conjugates64[2], conjugates64[0]),
        p64,
    )
    norm64 = multiply64(
        multiply64(conjugates64[0], conjugates64[1]),
        conjugates64[2],
    )
    assert trace64 == [0, 0, 0]
    assert pair64 == [0, 0, 0]
    assert norm64[1] == norm64[2] == 0
    ratio64 = multiply64(
        field_power(fourier64, p64, p64, cubic64),
        field_power(fourier64, p64**3 - 2, p64, cubic64),
    )
    assert ratio64 == [omega64 * omega64 % p64, 0, 0]
    other_branch64 = branch_inputs64[1][1]

    def trace64_of(value):
        return add(
            add(
                value,
                field_power(value, p64, p64, cubic64),
                p64,
            ),
            field_power(value, p64**2, p64, cubic64),
            p64,
        )[0]

    mixed_traces64 = []
    for power in (1, p64, p64**2):
        mixed_traces64.append(
            trace64_of(
                multiply64(
                    field_power(fourier64, power, p64, cubic64),
                    field_power(other_branch64, power, p64, cubic64),
                )
            )
        )
    assert len(set(mixed_traces64)) == 1
    assert mixed_traces64[0] == 3 * (L64 - 1) % p64

    e1_64 = -1 % p64
    e2_64 = (-(r64 - 1) // 3) % p64
    e3_64 = ((r64 * (L64 + 3) - 1) // 27) % p64
    discriminant64 = (
        e2_64 * e2_64
        - 4 * pow(e2_64, 3, p64)
        + 4 * e3_64
        - 27 * e3_64 * e3_64
        - 18 * e2_64 * e3_64
    ) % p64
    sqrt_discriminant64 = pow(
        discriminant64, (p64 + 1) // 4, p64
    )
    assert (
        sqrt_discriminant64 * sqrt_discriminant64
        - discriminant64
    ) % p64 == 0
    common64 = (
        e1_64 * e2_64 - 3 * e3_64
    ) % p64
    inverse_two64 = pow(2, -1, p64)
    t_minus_u64 = sqrt_discriminant64
    cyclic_t64 = (common64 + t_minus_u64) * inverse_two64 % p64
    cyclic_u64 = (common64 - t_minus_u64) * inverse_two64 % p64
    sum_cubes64 = (
        e1_64**3 - 3 * e1_64 * e2_64 + 3 * e3_64
    ) % p64
    norm_scalar_options = [
        (
            sum_cubes64
            + 3 * choice * cyclic_t64
            + 3 * choice * choice * cyclic_u64
            + 6 * e3_64
        )
        % p64
        for choice in (omega64, omega64 * omega64 % p64)
    ]
    assert set(norm_scalar_options) == {
        760666234889023755,
        L64 - 1,
    }

    print(json.dumps({
        "task": "s65-p64-final-coefficients",
        "controls": controls,
        "p64_cubic_field": {
            "p": p64,
            "r": r64,
            "L": L64,
            "cubic": cubic64,
            "omega": omega64,
            "cube_root_power": p64 + p64 * p64 + 1,
            "B": fourier64,
            "B_p": conjugates64[1],
            "B_p2": conjugates64[2],
            "norm_B_cubed": norm64[0],
            "frobenius_ratio": ratio64[0],
            "trace": trace64,
            "pair_sum": pair64,
            "branches": [
                {
                    "omega": choice,
                    "B": fourier,
                    "norm_B_cubed": norm,
                }
                for choice, fourier, norm in branch_inputs64
            ],
            "conjugate_branch_norm_is_L_minus_1": L64 - 1,
            "diagonal_mixed_traces": mixed_traces64,
            "diagonal_mixed_trace_identity": "3*(L-1)",
            "scalar_norm_formula": {
                "e1": e1_64,
                "e2": e2_64,
                "e3": e3_64,
                "discriminant": discriminant64,
                "sqrt_discriminant": sqrt_discriminant64,
                "cyclic_t": cyclic_t64,
                "cyclic_u": cyclic_u64,
                "sum_cubes": sum_cubes64,
                "norm_options": norm_scalar_options,
                "formula": (
                    "sum_cubes + 3*omega*T + 3*omega^2*U + 6*e3"
                ),
            },
        },
        "simple_cubic_character_fourier_refutation": {
            "p67_diagonal_autocorrelations": correlations,
            "scope": (
                "A single cubic multiplicative character would leave only "
                "three scaled autocorrelation values. The 11 and 12 values "
                "refute that simplified Fourier ansatz."
            ),
        },
        "period_norm_monomial_check": {
            "tested_exponents": [-20, 20],
            "matching_exponents": monomial_exponents,
            "scope": (
                "No common integer power of N=B^3 produces the executed "
                "complete-period output scalar x."
            ),
        },
        "scope": (
            "Executed cubic Gaussian-period seam. It gives the cubic-field "
            "representation of the remaining complete-period amplitude; "
            "the final formula in terms of B and the p64 selector still "
            "has to be evaluated."
        ),
    }, indent=2))


if __name__ == "__main__":
    main()
