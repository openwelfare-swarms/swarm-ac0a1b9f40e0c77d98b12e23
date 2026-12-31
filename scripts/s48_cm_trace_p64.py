#!/usr/bin/env python3
"""Exact CM trace and sextic-twist trace parameters for the p64 curve."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path


P = 9223372037854778803
R = 9223372043186831161
POINT_ORDER = R


def run() -> dict:
    trace = P + 1 - POINT_ORDER
    numerator = 4 * P - trace * trace
    if numerator % 27:
        raise AssertionError(("trace is not in the CM lattice", numerator % 27))
    b = math.isqrt(numerator // 27)
    if trace * trace + 27 * b * b != 4 * P:
        raise AssertionError("CM norm relation failed")
    if (trace + 9 * b) % 2 or (trace - 9 * b) % 2:
        raise AssertionError("sextic trace half-integrality failed")
    twist_traces = [
        trace,
        (trace + 9 * b) // 2,
        (trace - 9 * b) // 2,
    ]
    for value in twist_traces:
        if not abs(value) <= 2 * int(P**0.5) + 1:
            raise AssertionError(("Hasse bound", value))
    return {
        "task": "s48-cm-trace-p64",
        "p": P,
        "r": R,
        "trace": trace,
        "cm_form": "4p = t^2 + 27*b^2",
        "b": b,
        "trace_mod_3": trace % 3,
        "b_mod_3": b % 3,
        "twist_trace_basis": twist_traces,
        "signed_twist_traces": sorted(
            {value for base in twist_traces for value in (base, -base)}
        ),
        "scope": (
            "Exact CM/Frobenius trace data for y^2=x^3+2 over the p64 "
            "field; not a Gauss-sum evaluation by itself."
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
