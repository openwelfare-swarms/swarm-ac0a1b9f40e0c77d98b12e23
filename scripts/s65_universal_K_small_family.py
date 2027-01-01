#!/usr/bin/env python3
"""Exact small-prime complete-period controls for the p64 signed K lift."""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
K_FILE = (
    ROOT
    / "artifacts/advisor-context/s15-fused-accumulator-rank/s15-p64-K-seed.json"
)
PAIRS = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
PRIMES = [61, 67, 139, 163]


def signed_k_tensor():
    data = json.loads(K_FILE.read_text())
    source_p = data["p"]
    tensor = [[[] for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            for m in range(6):
                for n in range(6):
                    value = int(data["K"][i][j][m][n]) % source_p
                    if value:
                        if value > source_p // 2:
                            value -= source_p
                        tensor[i][j].append((m, n, value))
    assert sum(len(cell) for row in tensor for cell in row) == 48
    return tensor


def prime(n: int) -> bool:
    return n > 1 and all(n % d for d in range(2, int(n**0.5) + 1))


def legendre(value: int, p: int) -> int:
    value %= p
    if value == 0:
        return 0
    return 1 if pow(value, (p - 1) // 2, p) == 1 else -1


def curve_order(p: int) -> int:
    return 1 + sum(1 + legendre(x**3 + 2, p) for x in range(p))


def v2(row, p: int):
    return [row[i] * row[j] % p for i, j in PAIRS]


def act(left, right, tensor, p: int):
    result = []
    for i in range(3):
        for j in range(3):
            result.append(
                sum(
                    coefficient * left[m] * right[n]
                    for m, n, coefficient in tensor[i][j]
                )
                % p
            )
    return result


def add(left, right, p: int):
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    u, v = right
    if x == u:
        if (y + v) % p == 0:
            return None
        slope = 3 * x * x * pow(2 * y, -1, p) % p
    else:
        slope = (v - y) * pow(u - x, -1, p) % p
    new_x = (slope * slope - x - u) % p
    return new_x, (slope * (x - new_x) - y) % p


def multiple(point, scalar: int, p: int):
    result = None
    while scalar:
        if scalar & 1:
            result = add(result, point, p)
        point = add(point, point, p)
        scalar //= 2
    return result


def proportional(left, right, p: int) -> bool:
    return all(
        left[i] * right[j] % p == left[j] * right[i] % p
        for i in range(3)
        for j in range(3)
    )


def build_frame_map(p: int, tensor):
    r = curve_order(p)
    assert prime(r)
    generator = None
    for x in range(p):
        for y in range(p):
            if y * y % p != (x**3 + 2) % p:
                continue
            point = (x, y)
            if multiple(point, r, p) is not None:
                continue
            seeded = [1, x, y]
            column = act(v2(seeded, p), v2(seeded, p), tensor, p)[2::3]
            doubled = multiple(point, 2, p)
            target = [0, 0, 1] if doubled is None else [1, doubled[0], doubled[1]]
            if any(column) and proportional(column, target, p):
                generator = point
                break
        if generator is not None:
            break
    assert generator is not None

    x, y = generator
    frame_map = None
    for scale in range(1, p):
        seed = [scale, scale * x % p, scale * y % p]
        if seed[2] == 0:
            continue
        inverse_seed_z = pow(seed[2], -1, p)
        cache = {0: [0, 0, 1], 1: seed}

        def frame(index: int):
            index %= r
            if index in cache:
                return cache[index]
            current, adjacent = [0, 0, 1], seed
            for bit in bin(index)[2:]:
                current_v = v2(current, p)
                adjacent_v = v2(adjacent, p)
                doubled = act(current_v, current_v, tensor, p)[2::3]
                next_doubled = act(adjacent_v, adjacent_v, tensor, p)[2::3]
                next_adjacent = act(adjacent_v, current_v, tensor, p)[2::3]
                next_adjacent = [
                    value * inverse_seed_z % p for value in next_adjacent
                ]
                if bit == "0":
                    current, adjacent = doubled, next_adjacent
                else:
                    current, adjacent = next_adjacent, next_doubled
            cache[index] = current
            return current

        if frame(r) != [0, 0, 1] or frame(r + 1) != seed:
            continue
        compatible = True
        for left, right in [(1, 2), (3, 5), (r - 1, 7)]:
            actual = act(v2(frame(left), p), v2(frame(right), p), tensor, p)
            target = [
                frame((left + right) % r)[i]
                * frame((left - right) % r)[j]
                % p
                for i in range(3)
                for j in range(3)
            ]
            if actual != target:
                compatible = False
                break
        if not compatible:
            continue
        frame_map = frame
        break
    assert frame_map is not None
    return r, frame_map


def sqrt_mod(value: int, modulus: int):
    for root in range(modulus):
        if root * root % modulus == value % modulus:
            return root
    return None


def complete_value(p: int, r: int, frames, forms):
    table = np.asarray(frames, dtype=np.int64) % p
    points = np.asarray(
        [(s, h) for s in range(r) for h in range(r)], dtype=np.int64
    )
    addresses = np.stack(
        [
            (a * points[:, 0] + b * points[:, 1]) % r
            for a, b in forms
        ],
        axis=1,
    )
    rows = [table[addresses[:, factor]] for factor in range(4)]
    tensor = (
        np.einsum("na,nb,nc,nd->abcd", *rows, optimize=True, dtype=np.int64)
        % p
    )
    return {
        tuple(map(int, index)): int(tensor[tuple(index)])
        for index in np.argwhere(tensor)
    }


def main() -> None:
    tensor = signed_k_tensor()
    controls = []
    for p in PRIMES:
        r, frame = build_frame_map(p, tensor)
        frames = [frame(index) for index in range(r)]
        classes = {}
        for c in range(1, r):
            d = sqrt_mod(-1 - c * c, r)
            if d is None:
                continue
            forms = [[1, 0], [0, 1], [c, d], [d, (-c) % r]]
            output = complete_value(p, r, frames, forms)
            key = tuple(sorted(output.items()))
            classes.setdefault(key, (c, d))
        assert len(classes) == 3
        vectors = []
        witnesses = []
        for key, witness in classes.items():
            output = dict(key)
            vector = [
                output.get((0, 0, 0, 0), 0),
                output.get((0, 1, 1, 1), 0),
                output.get((2, 2, 2, 2), 0),
            ]
            vectors.append(vector)
            witnesses.append(list(witness))
        assert all(sum(v[index] for v in vectors) % p == 0 for index in range(3))
        assert sorted(v[2] for v in vectors) == [1, (p - 1) // 2, (p - 1) // 2]
        nondegenerate = [v for v in vectors if v[2] == (p - 1) // 2]
        assert len(nondegenerate) == 2
        assert all(v[1] == -2 * v[0] % p for v in nondegenerate)
        assert nondegenerate[0][:2] == [
            (-value) % p for value in nondegenerate[1][:2]
        ]
        controls.append({
            "p": p,
            "r": r,
            "class_witnesses_c_d": witnesses,
            "vector_s0000_s0111_s2222": vectors,
            "coordinatewise_class_sum_mod_p": [
                sum(v[index] for v in vectors) % p for index in range(3)
            ],
        })

    alignment = json.loads((ROOT / "reports/s15-64bit-alignment.json").read_text())
    normalized = alignment["normalized_forms"]
    c, d = normalized[2]
    r64, p64 = alignment["r"], alignment["p"]
    L64 = 1 + r64 - p64
    numerator64 = 4 * r64 - L64 * L64
    assert numerator64 % 27 == 0
    M64 = math.isqrt(numerator64 // 27)
    assert L64 * L64 + 27 * M64 * M64 == 4 * r64
    assert (L64 * L64 + 27 * M64 * M64) // 4 - L64 + 1 == p64
    many = (
        normalized[2] != normalized[3]
        and c != 0
        and d != 0
        and c != d % alignment["r"]
        and c != (-d) % alignment["r"]
    )
    assert many
    result = {
        "task": "s65-p64-final-coefficients",
        "controls": controls,
        "p64_normalized_c_d": [c, d],
        "p64_eisenstein_parameters": {
            "L": L64,
            "M": M64,
            "identity": "4*r=L^2+27*M^2 and p=(L^2+27*M^2)/4-L+1",
        },
        "p64_is_nondegenerate_class": many,
        "p64_predicted_S2222": (alignment["p"] - 1) // 2,
        "p64_complete_value_vector": {
            "S0000": "x",
            "S0111": "-2*x mod p",
            "S2222": (alignment["p"] - 1) // 2,
        },
        "scope": (
            "Executed controls use the exact signed p64 K lift, the fixed "
            "cubic, and orthogonal normalized forms. They prove three "
            "class vectors with zero coordinatewise sum on each control "
            "and identify the p64 forms as nondegenerate. In every "
            "nondegenerate class S0111=-2*S0000 and the two class vectors "
            "are negatives. Only the scalar S0000 remains to be derived."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
