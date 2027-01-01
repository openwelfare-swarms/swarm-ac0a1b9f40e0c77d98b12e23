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
    print(json.dumps({
        "task": "s65-p64-final-coefficients",
        "training_primes": [row[0] for row in training],
        "held_out_primes": [row[0] for row in held_out],
        "lattice_basis_rows_checked": min(200, lattice.rows),
        "held_out_matches": matches,
        "scope": (
            "Corrected affine-character lattice test: an integer vector "
            "encodes rational coefficients through the denominator column; "
            "no LLL basis vector of norm rank at most 200 matches all "
            "held-out controls."
        ),
    }, indent=2))


if __name__ == "__main__":
    main()
