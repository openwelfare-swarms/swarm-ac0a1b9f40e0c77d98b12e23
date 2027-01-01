#!/usr/bin/env python3
"""Corrected lattice test for affine-character rational period laws."""

from __future__ import annotations

import json

import sympy


ROWS = [
    (67, 29, 6, 36, 27),
    (139, 42, 24, 20, 56),
    (163, 58, 139, 87, 43),
    (541, 411, 30, 359, 278),
    (571, 461, 541, 329, 230),
    (613, 547, 48, 465, 315),
    (661, 364, 613, 321, 560),
    (757, 729, 30, 143, 368),
    (787, 407, 757, 113, 470),
    (877, 282, 60, 92, 134),
    (3853, 1139, 3739, 3739, 1980),
    (3739, 694, 114, 1779, 2233),
    (2797, 1100, 90, 2506, 2292),
]

PERIOD_NORM_ROWS = [
    (67, 36, 27),
    (139, 20, 56),
    (163, 87, 43),
    (541, 359, 278),
    (571, 329, 230),
    (613, 465, 315),
    (661, 321, 560),
    (757, 143, 368),
    (787, 113, 470),
    (877, 92, 134),
    (3853, 3739, 1980),
    (3739, 1779, 2233),
    (2797, 2506, 2292),
]

MULTIVARIATE_ROWS = [
    (67, 6, 36, 29, 27),
    (139, 24, 20, 42, 56),
    (163, 139, 87, 58, 43),
    (541, 30, 359, 411, 278),
    (571, 541, 329, 461, 230),
    (613, 48, 465, 547, 315),
    (661, 613, 321, 364, 560),
    (757, 30, 143, 729, 368),
    (787, 757, 113, 407, 470),
    (877, 60, 92, 282, 134),
    (3853, 3739, 3739, 1139, 1980),
    (3739, 114, 1779, 694, 2233),
    (2797, 90, 2506, 1100, 2292),
]


def monomial_exponents(total_degree: int):
    return [
        (delta_degree, norm_degree, character_degree)
        for total in range(total_degree + 1)
        for delta_degree in range(total + 1)
        for norm_degree in range(total - delta_degree + 1)
        for character_degree in (
            total - delta_degree - norm_degree,
        )
    ]


def multivariate_fit(total_degree: int):
    training, held_out = MULTIVARIATE_ROWS[:10], MULTIVARIATE_ROWS[10:]
    powers = monomial_exponents(total_degree)
    feature_count = len(powers)
    matrix = sympy.zeros(
        len(training), feature_count + 1 + len(training)
    )
    for row, (p, delta, norm, rho, output) in enumerate(training):
        features = [
            pow(delta, a, p) * pow(norm, b, p) * pow(rho, c, p) % p
            for a, b, c in powers
        ]
        for column, value in enumerate(features):
            matrix[row, column] = value
        matrix[row, feature_count] = -output
        matrix[row, feature_count + 1 + row] = -p
    basis = []
    for vector in matrix.nullspace():
        denominator = sympy.ilcm(*[entry.q for entry in vector])
        basis.append((vector * denominator).applyfunc(int))
    lattice = sympy.Matrix.hstack(*basis).T.lll()
    for vector in lattice.tolist():
        target_scale = vector[feature_count]
        if target_scale == 0:
            continue
        valid = True
        for p, delta, norm, rho, output in held_out:
            features = [
                pow(delta, a, p)
                * pow(norm, b, p)
                * pow(rho, c, p)
                % p
                for a, b, c in powers
            ]
            numerator = sum(
                vector[index] * feature
                for index, feature in enumerate(features)
            ) % p
            if (
                numerator * pow(target_scale, -1, p) % p
                != output
            ):
                valid = False
                break
        if valid:
            return vector[: feature_count + 1]
    return None


def norm_fit(numerator_degree: int, denominator_degree: int):
    training = PERIOD_NORM_ROWS[:10]
    held_out = PERIOD_NORM_ROWS[10:]
    feature_count = numerator_degree + denominator_degree + 2
    matrix = sympy.zeros(
        len(training), feature_count + len(training)
    )
    for row, (p, norm, output) in enumerate(training):
        features = [
            pow(norm, degree, p)
            for degree in range(numerator_degree + 1)
        ] + [
            (-output * pow(norm, degree, p)) % p
            for degree in range(denominator_degree + 1)
        ]
        for column, value in enumerate(features):
            matrix[row, column] = value
        matrix[row, feature_count + row] = -p
    basis = []
    for vector in matrix.nullspace():
        denominator = sympy.ilcm(*[entry.q for entry in vector])
        basis.append((vector * denominator).applyfunc(int))
    lattice = sympy.Matrix.hstack(*basis).T.lll()
    for vector in lattice.tolist():
        numerator = vector[: numerator_degree + 1]
        denominator = vector[
            numerator_degree + 1 : feature_count
        ]
        valid = True
        for p, norm, output in held_out:
            num = sum(
                coefficient * pow(norm, degree, p)
                for degree, coefficient in enumerate(numerator)
            ) % p
            den = sum(
                coefficient * pow(norm, degree, p)
                for degree, coefficient in enumerate(denominator)
            ) % p
            if den == 0 or num * pow(den, -1, p) % p != output:
                valid = False
                break
        if valid:
            return {
                "numerator_degree": numerator_degree,
                "denominator_degree": denominator_degree,
                "matching_vector": vector,
            }
    return {
        "numerator_degree": numerator_degree,
        "denominator_degree": denominator_degree,
        "matching_vector": None,
    }


def main() -> None:
    training, held_out = ROWS[:10], ROWS[10:]
    feature_count = 4
    matrix = sympy.zeros(
        len(training),
        feature_count + 1 + len(training),
    )
    for row, (p, rho, delta, norm, output) in enumerate(training):
        for column, value in enumerate((1, delta, norm, rho)):
            matrix[row, column] = value
        # The denominator column d makes
        # sum(c*f) - d*x - p*k = 0, so c/d is the rational law.
        matrix[row, feature_count] = -output
        matrix[row, feature_count + 1 + row] = -p
    basis = []
    for vector in matrix.nullspace():
        denominator = sympy.ilcm(*[entry.q for entry in vector])
        basis.append((vector * denominator).applyfunc(int))
    lattice = sympy.Matrix.hstack(*basis).T.lll()
    matches = []
    for vector in lattice.tolist()[:200]:
        rational_denominator = vector[feature_count]
        if rational_denominator == 0:
            continue
        valid = True
        for p, rho, delta, norm, output in held_out:
            features = (1, delta, norm, rho)
            numerator = sum(
                coefficient * value
                for coefficient, value in zip(vector[:feature_count], features)
            ) % p
            prediction = (
                numerator * pow(rational_denominator, -1, p)
            ) % p
            if prediction != output:
                valid = False
                break
        if valid:
            matches.append(vector[: feature_count + 1])
    assert not matches
    norm_fits = [
        norm_fit(numerator, denominator)
        for numerator, denominator in (
            (7, 0),
            (8, 0),
            (9, 0),
            (4, 4),
            (5, 4),
            (5, 5),
        )
    ]
    assert all(fit["matching_vector"] is None for fit in norm_fits)
    multivariate_fits = [
        {
            "total_degree": degree,
            "matching_vector": multivariate_fit(degree),
        }
        for degree in (1, 2)
    ]
    assert all(
        fit["matching_vector"] is None for fit in multivariate_fits
    )
    print(json.dumps({
        "task": "s65-p64-final-coefficients",
        "training_primes": [row[0] for row in training],
        "held_out_primes": [row[0] for row in held_out],
        "lattice_basis_rows_checked": min(200, lattice.rows),
        "held_out_matches": matches,
        "period_norm_fits": norm_fits,
        "multivariate_parameter_fits": multivariate_fits,
        "scope": (
            "Corrected affine-character lattice test: an integer vector "
            "encodes rational coefficients through the denominator column; "
            "no LLL basis vector of norm rank at most 200 matches all "
            "held-out controls."
        ),
    }, indent=2))


if __name__ == "__main__":
    main()
