#!/usr/bin/env python3
"""p313/r349 full-plane moment support and 24-orbit replay."""

from __future__ import annotations

import itertools
import json
from pathlib import Path

import numpy as np
import sympy


ROOT = Path(__file__).resolve().parents[1]
TABLE = (
    ROOT.parent
    / "majorplayer-chair/artifacts/finite-ring-tables-67-313-16693"
    / "table_313_349.json"
)
PAIRS = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]


def main() -> None:
    p, r = 313, 349
    table = json.loads(TABLE.read_text())
    frames = np.asarray(table["F"], dtype=np.int64) % p
    forms = table["L_normalized"]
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
    features = []
    for factor in range(4):
        x = frames[addresses[:, factor]]
        features.append(
            np.array(
                [x[:, i] * x[:, j] % p for i, j in PAIRS],
                dtype=np.int64,
            ).T
        )
    moment = (
        np.einsum(
            "ni,nj,nk,nl->ijkl", *features, optimize=True, dtype=np.int64
        )
        % p
    )
    assert np.count_nonzero(moment) == 193

    root = int(sympy.sqrt_mod(-3, r))
    omega = (-1 + root) * pow(2, -1, r) % r
    fw = frames[omega]
    f1 = frames[1]
    assert fw[0] == f1[0] and fw[2] == f1[2]
    rho = int(fw[1]) * pow(int(f1[1]), -1, p) % p
    assert rho == 98 and (rho * rho + rho + 1) % p == 0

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

    def component_char(component, sign, exponent):
        i, j = PAIRS[component]
        diagonal = [
            sign % p,
            sign * pow(rho, exponent, p) % p,
            1,
        ]
        return diagonal[i] * diagonal[j] % p

    def grade(index):
        return (
            int(index % 3 < 2) ^ int(index >= 3),
            (int(index % 3 == 1) - int(index >= 3)) % 3,
        )

    quadratic_grades = []
    for i, j in PAIRS:
        gi, gj = grade(i), grade(j)
        quadratic_grades.append(
            ((gi[0] + gj[0]) % 2, (gi[1] + gj[1]) % 3)
        )
    grade_support = {
        t for t in itertools.product(range(6), repeat=4)
        if (
            sum(quadratic_grades[x][0] for x in t) % 2 == 0
            and sum(quadratic_grades[x][1] for x in t) % 3 == 0
        )
    }

    def act(tup, rows):
        out = [None] * 4
        multiplier = 1
        for i, (target, sign, exponent) in enumerate(rows):
            out[target] = tup[i]
            multiplier = (
                multiplier * component_char(tup[i], sign, exponent)
            ) % p
        return tuple(out), multiplier

    seen = set()
    orbit_count = 0
    predicted_nonzero = 0
    nonzero_orbits = 0
    relation_failures = 0
    representative_values = []
    for start in sorted(grade_support):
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
        orbit_count += 1
        if not zero:
            predicted_nonzero += len(orbit)
            nonzero_orbits += 1
            representative_values.append(
                [list(start), int(moment[start])]
            )
        for index, coefficient in orbit.items():
            expected = int(moment[index]) * coefficient % p
            if int(moment[start]) != expected:
                relation_failures += 1
    assert relation_failures == 0
    assert predicted_nonzero == 199
    assert nonzero_orbits == 55

    result = {
        "task": "s65-p64-final-coefficients",
        "control": "p313-r349-full-plane",
        "p": p,
        "r": r,
        "rho": rho,
        "moment_actual_nonzero": int(np.count_nonzero(moment)),
        "moment_candidate_support": len(grade_support),
        "orbits": orbit_count,
        "predicted_nonzero_entries": predicted_nonzero,
        "nonzero_representative_orbits": nonzero_orbits,
        "relation_failures": relation_failures,
        "representative_values": representative_values,
        "scope": (
            "Independent larger-prime replay of the p64 moment compression: "
            "193 actual nonzero entries, 199 symmetry-compatible entries, "
            "55 independent orbits, zero orbit-relation failures."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
