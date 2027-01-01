#!/usr/bin/env python3
"""Tensor-generated Walsh transform for the weighted parity selector.

The mask weight induced by the T/mark records factors over the 22 parity
bits as w(delta)=prod_i q_i^delta_i.  Its Walsh transform also factors:
each new bit replaces a value x by (x, x*q_i) before one WHT butterfly,
or equivalently the per-bit pair is (1+q_i, 1-q_i).  The full transform
can therefore be generated with one product per output entry instead of
one full 22-bit Walsh sweep.
"""

from __future__ import annotations

import hashlib
import json
import random


P = 9223372037854778803
M = 6
N = 1 << M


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
    inverse = fwht([x * y % P for x, y in zip(aw, bw)])
    ninv = pow(N, -1, P)
    return [x * ninv % P for x in inverse]


def factor_weight(q: list[int]) -> list[int]:
    weights = [1]
    for qi in q:
        weights = [
            value * (qi if bit else 1) % P
            for value in weights
            for bit in (0, 1)
        ]
    return weights


def tensor_walsh(q: list[int]) -> list[int]:
    transform = [1]
    for qi in q:
        transform = [
            value * multiplier % P
            for value in transform
            for multiplier in (1 + qi % P, 1 - qi % P)
        ]
    return transform


def main() -> None:
    rng = random.Random(20270103)
    q = [rng.randrange(P) for _ in range(M)]
    a = [rng.randrange(P) for _ in range(N)]
    b = [rng.randrange(P) for _ in range(N)]

    weight = factor_weight(q)
    assert tensor_walsh([x % P for x in q]) == fwht(weight)

    convolution = xor_convolution(a, b)
    separate = sum(x * y for x, y in zip(weight, convolution)) % P

    aw, bw = fwht(a), fwht(b)
    ww = tensor_walsh([x % P for x in q])
    fused = (
        pow(N, -1, P)
        * sum(x * y % P * z for x, y, z in zip(ww, aw, bw))
        % P
    )
    assert separate == fused

    m = 22
    n = 1 << m
    separate_gates = 3 * m * n + 2 * n + (n - 1)
    tensor_w_products = n - 1
    fused_gates = 2 * m * n + tensor_w_products + 2 * n + (n - 1)
    saved = separate_gates - fused_gates
    assert saved == m * n - (n - 1)

    result = {
        "task": "s65-p64-final-coefficients",
        "control_bits": M,
        "separate_dot": separate,
        "fused_dot": fused,
        "mismatches": int(separate != fused),
        "output_sha256": hashlib.sha256(
            json.dumps([separate, fused], separators=(",", ":")).encode()
        ).hexdigest(),
        "bits22_ledger": {
            "separate_three_sweeps": separate_gates,
            "tensor_walsh_products": tensor_w_products,
            "fused_two_sweeps_plus_tensor_what": fused_gates,
            "saving": saved,
            "archived_13_sweeps": 13 * m * n,
            "route_after_one_fusion": 13 * m * n - saved,
            "ceiling": 1_138_695_161,
            "margin_before_readout": (
                1_138_695_161 - (13 * m * n - saved)
            ),
            "margin_after_19845_readout": (
                1_138_695_161 - 19_845 - (13 * m * n - saved)
            ),
        },
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
