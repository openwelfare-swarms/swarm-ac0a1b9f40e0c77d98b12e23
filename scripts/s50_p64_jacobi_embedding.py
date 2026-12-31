#!/usr/bin/env python3
"""Evaluate the two cubic-Jacobi embeddings at the p64 CM parameters."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path


P = 9223372037854778803
R = 9223372043186831161


def run() -> dict:
    trace = P + 1 - R
    b = math.isqrt((4 * P - trace * trace) // 27)
    if trace * trace + 27 * b * b != 4 * P:
        raise AssertionError("CM norm failed")
    sqrt_minus_three = pow(P - 3, (P + 1) // 4, P)
    if (sqrt_minus_three * sqrt_minus_three + 3) % P:
        raise AssertionError("sqrt(-3) failed")
    inv2 = pow(2, -1, P)
    naked = (
        trace + 3 * b * sqrt_minus_three
    ) * inv2 % P
    conjugate = (
        trace - 3 * b * sqrt_minus_three
    ) * inv2 % P
    if {naked, conjugate} != {0, trace % P}:
        raise AssertionError(("unexpected Jacobi embeddings", naked, conjugate))
    return {
        "task": "s50-p64-jacobi-embedding",
        "p": P,
        "r": R,
        "trace": trace,
        "b": b,
        "sqrt_minus_three": sqrt_minus_three,
        "jacobi_embeddings": [naked, conjugate],
        "note": "one embedding is zero and the other is trace mod p",
        "scope": (
            "Naive cubic-Jacobi embedding baseline for the p64 CM curve; "
            "the uniform value scalar is a different character sum."
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()
    result = run()
    text = json.dumps(result, indent=2) + "\n"
    if args.json_out:
        args.json_out.write_text(text)
    print(text)


if __name__ == "__main__":
    main()
