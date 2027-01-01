#!/usr/bin/env python3
"""Exact frame-coordinate dimensions for the six-level radix/K state."""

from __future__ import annotations

import json
from math import comb


def homogeneous_dimension(degree: int) -> int:
    return comb(degree + 2, 2)


def quotient_dimension(degree: int) -> int:
    if degree < 3:
        return homogeneous_dimension(degree)
    return (
        homogeneous_dimension(degree)
        - homogeneous_dimension(degree - 3)
    )


def main() -> None:
    degrees = [2, 4, 8, 16, 32, 64]
    per_factor = [quotient_dimension(degree) for degree in degrees]
    assert per_factor == [6, 12, 24, 48, 96, 192]
    assert all(value == 3 * degree for value, degree in zip(per_factor, degrees))
    pair_state = [value * value for value in per_factor]
    four_factor_state = [value**4 for value in per_factor]
    gate = 1138695161
    result = {
        "task": "s65-p64-final-coefficients",
        "frame_curve": "X0*X2^2 - X1^3 - 2*X0^3 = 0",
        "doubling_degrees": degrees,
        "per_factor_frame_dimensions": per_factor,
        "two_factor_state_dimensions": pair_state,
        "four_factor_companion_state_dimensions": four_factor_state,
        "d64_four_factor_gate_excess": four_factor_state[-1] - gate,
        "scope": (
            "Exact degree-reduced homogeneous coordinate state on the "
            "cubic frame for six doubling levels; not a gate ledger."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
