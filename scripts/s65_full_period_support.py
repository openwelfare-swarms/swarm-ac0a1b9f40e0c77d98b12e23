#!/usr/bin/env python3
"""Complete-period output support and orbit count under the p64 stabilizer."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import sympy


ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [
    str(ROOT / "scripts"),
    str(ROOT / "artifacts/prime-field-formal-source"),
]

import s27_s7_generic_interface as s27  # noqa: E402


def orbit_analysis(r, p, forms, omega, rho):
    omega2 = omega * omega % r
    allowed = []
    for j, (x, y) in enumerate(forms):
        for sign in (1, -1):
            for exponent, scale in enumerate((1, omega, omega2)):
                allowed.append((
                    sign * scale * x % r,
                    sign * scale * y % r,
                    j, sign, exponent,
                ))
    by_vector = {item[:2]: item[2:] for item in allowed}
    matrices = []
    for a, b, *_ in allowed:
        for c, d, *_ in allowed:
            if (a * d - b * c) % r == 0:
                continue
            rows = []
            for x, y in forms:
                key = ((x * a + y * c) % r, (x * b + y * d) % r)
                if key not in by_vector:
                    break
                rows.append(by_vector[key])
            else:
                matrices.append(((a, b, c, d), tuple(rows)))
    matrices = list({entry[0]: entry for entry in matrices}.values())
    assert len(matrices) == 24

    def char(component, sign, exponent, derivative):
        if not derivative:
            diagonal = [
                sign % p,
                sign * pow(rho, exponent, p) % p,
                1,
            ]
        else:
            root = pow(rho, (-exponent) % 3, p)
            diagonal = [root, 1, root]
            if sign == -1:
                diagonal = [
                    diagonal[0],
                    diagonal[1],
                    -diagonal[2] % p,
                ]
        return diagonal[component]

    objects = []
    for slot in (-1, 0, 1, 2, 3):
        for a in range(3):
            for b in range(3):
                for c in range(3):
                    for d in range(3):
                        objects.append((slot, (a, b, c, d)))

    def act(obj, rows):
        slot, tup = obj
        out = [None] * 4
        target_slot = None
        multiplier = 1
        for i, (target, sign, exponent) in enumerate(rows):
            out[target] = tup[i]
            is_derivative = slot == i
            multiplier = (
                multiplier
                * char(tup[i], sign, exponent, is_derivative)
            ) % p
            if is_derivative:
                target_slot = target
        return (
            (-1 if slot == -1 else target_slot, tuple(out)),
            multiplier,
        )

    seen = set()
    returning_orbits = 0
    zero_orbits = 0
    value_entries = value_orbits = 0
    derivative_entries = derivative_orbits = 0
    for start in objects:
        if start in seen:
            continue
        orbit = {start: 1}
        stack = [(start, 1)]
        zero = False
        while stack:
            current, coefficient = stack.pop()
            for _, rows in matrices:
                target, multiplier = act(current, rows)
                new_coefficient = coefficient * multiplier % p
                if target == current and multiplier != 1:
                    zero = True
                if target not in orbit:
                    orbit[target] = new_coefficient
                    stack.append((target, new_coefficient))
                elif orbit[target] != new_coefficient:
                    zero = True
        seen.update(orbit)
        if zero:
            zero_orbits += 1
            continue
        returning_orbits += 1
        if start[0] == -1:
            value_entries += len(orbit)
            value_orbits += 1
        else:
            derivative_entries += len(orbit)
            derivative_orbits += 1
    return {
        "matrices": len(matrices),
        "total_objects": len(objects),
        "returning_orbits": returning_orbits,
        "zero_orbits": zero_orbits,
        "value_support_upper_bound": value_entries,
        "value_independent_orbits": value_orbits,
        "derivative_support_upper_bound": derivative_entries,
        "derivative_independent_orbits": derivative_orbits,
        "total_support_upper_bound": value_entries + derivative_entries,
        "total_independent_scalars": value_orbits + derivative_orbits,
    }


def p67_direct_support():
    p, r, frames, derivs, forms = s27.p67_fixture()
    frames = np.asarray(frames, dtype=np.int64) % p
    derivs = np.asarray(derivs, dtype=np.int64) % p
    counts = [0] * 5
    output = np.zeros((5, 81), dtype=np.int64)
    for s in range(r):
        for h in range(r):
            addresses = [(a * s + b * h) % r for a, b in forms]
            for channel in range(5):
                selected = []
                for factor in range(4):
                    source = (
                        derivs
                        if channel and factor == channel - 1
                        else frames
                    )
                    selected.append(source[addresses[factor]])
                tensor = np.einsum(
                    "i,j,k,l->ijkl", *selected, dtype=np.int64
                )
                output[channel] = (
                    output[channel] + tensor.reshape(81)
                ) % p
    counts = [int(np.count_nonzero(row)) for row in output]
    assert counts == [6, 16, 16, 16, 16]
    return counts


def main() -> None:
    alignment = json.loads(
        (ROOT / "reports/s15-64bit-alignment.json").read_text()
    )
    p64, r64 = alignment["p"], alignment["r"]
    root = int(sympy.sqrt_mod(-3, r64))
    omega64 = (-1 + root) * pow(2, -1, r64) % r64
    rho64 = 2041472731235713554
    p64_result = orbit_analysis(
        r64, p64, alignment["normalized_forms"], omega64, rho64
    )

    p67_forms = json.loads(
        (
            ROOT.parent
            / "majorplayer-chair/artifacts/finite-ring-tables-67-313-16693"
            / "table_67_73.json"
        ).read_text()
    )["L_normalized"]
    p67_result = orbit_analysis(73, 67, p67_forms, 8, 37)
    p67_counts = p67_direct_support()
    assert p67_result["total_support_upper_bound"] == 70
    assert p67_result["total_independent_scalars"] == 19

    result = {
        "task": "s65-p64-final-coefficients",
        "p64": p64_result,
        "p67_control": {
            **p67_result,
            "direct_channel_supports": p67_counts,
            "direct_total_support": sum(p67_counts),
        },
        "scope": (
            "Complete-period only. The 24-element stabilizer leaves at "
            "most70 nonzero value+variation coordinates in19 independent "
            "orbits for both p64 and the executed p67 control."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
