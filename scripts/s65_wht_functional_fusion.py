#!/usr/bin/env python3
"""Exact WHT functional fusion control for the p64 final-output route.

For XOR convolution G = A *_xor B and any final linear functional w,

    <w, G> = 2^-m <What, What(A) * What(B)>.

Thus a precomputed functional transform absorbs the inverse-flight sweep
when only the final scalar is needed.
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
    inv_n = pow(N, -1, P)
    return [x * inv_n % P for x in inverse]


def main() -> None:
    rng = random.Random(20270101)
    a = [rng.randrange(P) for _ in range(N)]
    b = [rng.randrange(P) for _ in range(N)]
    w = [rng.randrange(P) for _ in range(N)]

    convolution = xor_convolution(a, b)
    separate = sum(x * y for x, y in zip(w, convolution)) % P

    aw, bw, ww = fwht(a), fwht(b), fwht(w)
    fused = (
        pow(N, -1, P)
        * sum(x * y % P * z for x, y, z in zip(ww, aw, bw))
        % P
    )
    assert separate == fused

    sweep_gates = M * N
    separate_gates = 3 * sweep_gates + 2 * N + (N - 1)
    fused_gates_precomputed = 2 * sweep_gates + 2 * N + (N - 1)
    assert separate_gates - fused_gates_precomputed == sweep_gates

    bits22_sweep = 22 * (1 << 22)
    bits22_fused = 2 * bits22_sweep + 2 * (1 << 22) + ((1 << 22) - 1)
    bits22_separate = (
        3 * bits22_sweep + 2 * (1 << 22) + ((1 << 22) - 1)
    )
    result = {
        "task": "s65-p64-final-coefficients",
        "control_bits": M,
        "control_size": N,
        "separate_dot": separate,
        "fused_dot": fused,
        "mismatches": int(separate != fused),
        "output_sha256": hashlib.sha256(
            json.dumps([separate, fused], separators=(",", ":")).encode()
        ).hexdigest(),
        "control_gate_counts": {
            "forward_plus_inverse": separate_gates,
            "fused_precomputed_functional": fused_gates_precomputed,
            "saved": separate_gates - fused_gates_precomputed,
        },
        "bits22_gate_counts_precomputed_what": {
            "separate": bits22_separate,
            "fused": bits22_fused,
            "saved": bits22_separate - bits22_fused,
        },
        "scope": (
            "The inverse-flight sweep is eliminated exactly when What is "
            "precomputed or shared. Charging a separate What sweep per "
            "functional cancels the saving."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
