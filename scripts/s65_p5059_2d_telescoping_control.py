#!/usr/bin/env python3
"""Two-dimensional telescoping test on the exact p5059 control."""

from __future__ import annotations

import json
import random
import sys
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "scripts")]

import s65_p5059_h0_rank_control as base  # noqa: E402
import s65_universal_K_small_family as universal  # noqa: E402


P = 5059
R = 5179
DEGREES = [1, 2, 3]


def exponents(degree: int) -> list[tuple[int, int, int, int]]:
    out = []
    for total in range(degree + 1):
        for a in range(total + 1):
            for b in range(total - a + 1):
                for c in range(total - a - b + 1):
                    out.append((a, b, c, total - a - b - c))
    return out


def main() -> None:
    tensor = universal.signed_k_tensor()
    r, frame = universal.build_frame_map(P, tensor)
    assert r == R
    frames = [[0, 0, 1], frame(1)]
    inverse_seed = pow(frames[1][2], -1, P)
    for index in range(2, R):
        left, right = index // 2, (index + 1) // 2
        product = universal.act(
            universal.v2(frames[left], P),
            universal.v2(frames[right], P),
            tensor,
            P,
        )
        value = [product[column * 3 + 2] for column in range(3)]
        if index & 1:
            value = [entry * inverse_seed % P for entry in value]
        frames.append(value)

    def square_root(value: int) -> int | None:
        for root in range(R):
            if root * root % R == value % R:
                return root
        return None

    forms = None
    for c in range(R):
        d = square_root(-1 - c * c)
        if d is not None:
            forms = [[1, 0], [0, 1], [c, d], [d, (-c) % R]]
            break
    assert forms is not None

    affine = np.empty((R, 2), dtype=np.int64)
    for index, frame_value in enumerate(frames):
        inverse = pow(int(frame_value[2]), -1, P)
        affine[index, 0] = int(frame_value[0]) * inverse % P
        affine[index, 1] = int(frame_value[1]) * inverse % P

    def integrand(s: int, h: int) -> int:
        product = 1
        for a, b in forms:
            product = product * frames[(a * s + b * h) % R][2] % P
        return product

    def monomial(
        exponent: tuple[int, int, int, int],
        shifted_s: int,
        shifted_h: int,
    ) -> int:
        us, vs = affine[shifted_s % R]
        uh, vh = affine[shifted_h % R]
        coordinates = (int(us), int(vs), int(uh), int(vh))
        value = 1
        for coordinate, power in zip(coordinates, exponent):
            value = value * pow(coordinate, power, P) % P
        return value

    rng = random.Random(1)
    results = {}
    for degree in DEGREES:
        monomials = exponents(degree)
        sample_count = 2 * len(monomials) + 41
        samples = [
            (rng.randrange(R), rng.randrange(R))
            for _ in range(sample_count)
        ]
        columns = []
        for exponent in monomials:
            columns.append(
                np.asarray(
                    [
                        (
                            monomial(exponent, s + 1, h)
                            - monomial(exponent, s, h)
                        )
                        % P
                        for s, h in samples
                    ],
                    dtype=np.int64,
                )
            )
        for exponent in monomials:
            columns.append(
                np.asarray(
                    [
                        (
                            monomial(exponent, s, h + 1)
                            - monomial(exponent, s, h)
                        )
                        % P
                        for s, h in samples
                    ],
                    dtype=np.int64,
                )
            )
        columns.append(np.ones(sample_count, dtype=np.int64))
        matrix = np.column_stack(columns)
        rhs = np.asarray(
            [integrand(s, h) for s, h in samples],
            dtype=np.int64,
        )
        coefficient_rank = base.rank_mod_p(matrix)
        augmented_rank = base.rank_mod_p(
            np.column_stack([matrix, rhs])
        )
        assert augmented_rank == coefficient_rank + 1
        results[str(degree)] = {
            "monomials_per_potential": len(monomials),
            "sample_rows": sample_count,
            "coefficient_rank": coefficient_rank,
            "augmented_rank": augmented_rank,
            "consistent": False,
        }

    result = {
        "task": "s65-p64-final-coefficients",
        "p": P,
        "r": R,
        "tested_degrees": DEGREES,
        "sample_seed": 1,
        "degree_results": results,
        "scope": (
            "Necessary-subsystem test for "
            "E(s,h)=C+Delta_s G(s,h)+Delta_h H(s,h), where G,H are "
            "polynomials of total degree at most d in the four affine "
            "coordinates of F(s) and F(h). Inconsistency rules out "
            "that tested class, not unrestricted nonlinear sums."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
