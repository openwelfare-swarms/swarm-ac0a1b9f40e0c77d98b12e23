#!/usr/bin/env python3
"""Sparse Walsh support of the compact base-64 selector boxes.

Each compact box has several full [0,64) digits and one partial leading
digit [0,d).  A full digit has parity counts (32,32), so its 1-bit Walsh
transform is (64,0).  A partial digit has transform (d, d mod 2).  Hence
each axis has Walsh support size 1 or 2; a two-axis box has support at
most 4.  The final functional can therefore be contracted at those few
frequencies instead of performing full inverse WHT sweeps.
"""

from __future__ import annotations

import hashlib
import json
import random


P = 9223372037854778803


def fwht(values: list[int]) -> list[int]:
    out = values[:]
    length = 1
    while length < len(out):
        for start in range(0, len(out), 2 * length):
            for j in range(length):
                a = out[start + j]
                b = out[start + length + j]
                out[start + j] = (a + b) % P
                out[start + length + j] = (a - b) % P
        length *= 2
    return out


def xor_convolution(a: list[int], b: list[int]) -> list[int]:
    aw, bw = fwht(a), fwht(b)
    inv = fwht([x * y % P for x, y in zip(aw, bw)])
    ninv = pow(len(a), -1, P)
    return [x * ninv % P for x in inv]


def box_mask_weight(ranges: list[int]) -> list[int]:
    weights = [1]
    for limit in ranges:
        even = (limit + 1) // 2
        odd = limit // 2
        weights = [
            x * y % P
            for x in weights
            for y in (even, odd)
        ]
    return weights


def sparse_transform(weights: list[int]) -> list[tuple[int, int]]:
    """Return (mask, coefficient) for nonzero Walsh coefficients."""
    transformed = fwht(weights)
    return [
        (index, value)
        for index, value in enumerate(transformed)
        if value
    ]


def character_sum(array: list[int], mask: int, bits: int) -> int:
    total = 0
    for index, value in enumerate(array):
        if (index & mask).bit_count() & 1:
            total -= value
        else:
            total += value
    return total % P


def main() -> None:
    # Six mask bits: two axes of three base-64 digits.  The leading
    # ranges include one even and two odd limits, so the sparse support
    # is nontrivial but bounded.
    ranges_s = [64, 64, 47]
    ranges_h = [64, 64, 11]
    ranges = ranges_s + ranges_h
    bits = len(ranges)
    size = 1 << bits
    weight = box_mask_weight(ranges)
    support = sparse_transform(weight)
    assert len(support) == 4
    assert {mask for mask, _ in support} == {0, 1, 8, 9}

    rng = random.Random(20270102)
    a = [rng.randrange(P) for _ in range(size)]
    b = [rng.randrange(P) for _ in range(size)]
    convolution = xor_convolution(a, b)
    separate = sum(x * y for x, y in zip(weight, convolution)) % P

    fused = 0
    for mask, coefficient in support:
        fused += (
            coefficient
            * character_sum(a, mask, bits)
            * character_sum(b, mask, bits)
        )
    fused = fused * pow(size, -1, P) % P
    assert fused == separate

    # Exact compact-box support census.
    # Use the actual six (leading limit, free digit count) classes.
    short = [
        (47, 5), (11, 4), (22, 3), (63, 2), (39, 1), (8, 0),
    ]
    full = [
        (8, 10), (5, 5), (57, 4), (26, 3), (55, 2), (60, 1), (57, 0),
    ]
    def axis_support(boxes):
        counts = {1: 0, 2: 0}
        for leading, free in boxes:
            s = 1 if leading % 2 == 0 else 2
            counts[s] += 1
        return counts
    short_support = axis_support(short)
    full_support = axis_support(full)

    def product_support(hist):
        out = {1: 0, 2: 0, 4: 0}
        for sa, ca in hist.items():
            for sb, cb in hist.items():
                out[sa * sb] += ca * cb
        return out

    corner_support = product_support(short_support)
    strip_support = {
        k: 0 for k in (1, 2, 4)
    }
    for sa, ca in short_support.items():
        for sb, cb in full_support.items():
            strip_support[sa * sb] += ca * cb
    period_support = product_support(full_support)

    m = 22
    n = 1 << m
    full_convolution = 3 * m * n + 2 * n
    sparse_character = {
        s: 2 * s * (n - 1) + 3 * s
        for s in (1, 2, 4)
    }

    result = {
        "task": "s65-p64-final-coefficients",
        "control_bits": bits,
        "separate_dot": separate,
        "sparse_dot": fused,
        "mismatches": int(separate != fused),
        "sparse_support_size": len(support),
        "output_sha256": hashlib.sha256(
            json.dumps([separate, fused], separators=(",", ":")).encode()
        ).hexdigest(),
        "box_support_distribution": {
            "short_axis": short_support,
            "full_axis": full_support,
            "corner": corner_support,
            "strip": strip_support,
            "period": period_support,
        },
        "gate_comparison_22bit_scalar": {
            "full_three_sweep_convolution": full_convolution,
            "sparse_support_1": sparse_character[1],
            "sparse_support_2": sparse_character[2],
            "sparse_support_4": sparse_character[4],
            "saving_support_1": full_convolution - sparse_character[1],
            "saving_support_4": full_convolution - sparse_character[4],
        },
        "scope": (
            "Exact scalar convolution control. Polynomial-record and K-law "
            "costs must still be charged; the support claim is about the "
            "selector-mask functional."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
