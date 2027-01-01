#!/usr/bin/env python3
"""24-element stabilizer orbits of the p64 full-period quadratic moment."""

from __future__ import annotations

import itertools
import json
from pathlib import Path

import sympy


ROOT = Path(__file__).resolve().parents[1]
ALIGNMENT = ROOT / "reports/s15-64bit-alignment.json"
K_FILE = (
    ROOT
    / "artifacts/advisor-context/s15-fused-accumulator-rank"
    / "s15-p64-K-seed.json"
)
PAIRS = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]


def main() -> None:
    alignment = json.loads(ALIGNMENT.read_text())
    p, r = alignment["p"], alignment["r"]
    forms = alignment["normalized_forms"]
    seed = json.loads(K_FILE.read_text())
    K = [[[[int(value) % p for value in row] for row in plane]
          for plane in tensor] for tensor in seed["K"]]
    F1 = [int(value) % p for value in seed["F_seed"]]
    F0 = [0, 0, 1]

    root = int(sympy.sqrt_mod(-3, r))
    omega = (-1 + root) * pow(2, -1, r) % r
    omega2 = omega * omega % r

    # K(V(F(a)),V(F(b))) in output column 2.  For doubling this returns
    # F(2a) exactly because F(0)_2=1.
    def v2(frame) -> list[int]:
        return [frame[i] * frame[j] % p for i, j in PAIRS]

    def k_col2(a, b) -> list[int]:
        out = []
        for i in range(3):
            total = 0
            for m in range(6):
                for n in range(6):
                    coefficient = K[i][2][m][n]
                    if coefficient:
                        total += coefficient * a[m] * b[n]
            out.append(total % p)
        return out

    inv_f1_2 = pow(F1[2], -1, p)
    cache = {}

    def frame(index: int) -> list[int]:
        index %= r
        if index in cache:
            return cache[index]
        cur, nxt = F0.copy(), F1.copy()
        for bit in bin(index % r)[2:]:
            doubled = k_col2(v2(cur), v2(cur))
            adjacent = [
                value * inv_f1_2 % p
                for value in k_col2(v2(nxt), v2(cur))
            ]
            if bit == "0":
                cur, nxt = doubled, adjacent
            else:
                cur, nxt = adjacent, k_col2(v2(nxt), v2(nxt))
        result = [int(value) % p for value in cur]
        cache[index] = result
        return result
        return cur

    # Determine the linear character of F(omega*x) on the three frame
    # coordinates.  Coordinate 1 is the only nonconstant character.
    fw = frame(omega)
    assert fw[0] == F1[0] and fw[2] == F1[2]
    rho = fw[1] * pow(F1[1], -1, p) % p
    assert (rho * rho + rho + 1) % p == 0

    # 24 signed/scalar stabilizer matrices of the normalized forms.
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

    # V2 coordinate character for scaling index by sign*omega^exponent.
    def component_char(component: int, sign: int, exponent: int) -> int:
        i, j = PAIRS[component]
        diagonal = [
            sign % p,
            sign * pow(rho, exponent, p) % p,
            1,
        ]
        return diagonal[i] * diagonal[j] % p

    # Verify local covariance on several p64 plane points.
    for point in ((1, 2), (1234567, 89), (r - 1, 42)):
        original_values = [
            v2(frame((a * point[0] + b * point[1]) % r))
            for a, b in forms
        ]
        for (a, b, c, d), rows in matrices:
            moved = (
                (a * point[0] + b * point[1]) % r,
                (c * point[0] + d * point[1]) % r,
            )
            for i, (target, sign, exponent) in enumerate(rows):
                transformed = (
                    component_char(0, sign, exponent),
                    component_char(1, sign, exponent),
                    component_char(2, sign, exponent),
                    component_char(3, sign, exponent),
                    component_char(4, sign, exponent),
                    component_char(5, sign, exponent),
                )
                compare = [
                    value * multiplier % p
                    for value, multiplier in zip(
                        original_values[target], transformed
                    )
                ]
                actual_address = (
                    forms[i][0] * moved[0] + forms[i][1] * moved[1]
                ) % r
                assert v2(frame(actual_address)) == compare

    def grade(index: int) -> tuple[int, int]:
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
    assert len(grade_support) == 217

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
    nonzero_orbits = []
    all_orbits = []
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
        all_orbits.append((orbit, zero))
        if not zero:
            nonzero_orbits.append(orbit)

    remaining_entries = sum(len(orbit) for orbit in nonzero_orbits)
    assert remaining_entries == 199
    assert len(nonzero_orbits) == 55
    orbit_table = []
    for orbit in nonzero_orbits:
        representative = min(orbit)
        members = []
        for index, coefficient in sorted(orbit.items()):
            members.append({
                "index": list(index),
                "multiplier": int(coefficient),
            })
        orbit_table.append({
            "representative": list(representative),
            "members": members,
        })

    result = {
        "task": "s65-p64-final-coefficients",
        "p": p,
        "r": r,
        "stabilizer_order": len(matrices),
        "rho": rho,
        "local_covariance_points_checked": 3,
        "local_covariance_failures": 0,
        "grade_support": len(grade_support),
        "orbits": len(all_orbits),
        "forced_zero_entries": len(grade_support) - remaining_entries,
        "surviving_orbit_count": len(nonzero_orbits),
        "surviving_entry_upper_bound": remaining_entries,
        "orbit_sizes": sorted(len(orbit) for orbit in nonzero_orbits),
        "independent_orbit_table": orbit_table,
        "compression_from_1296": 1296 / remaining_entries,
        "scope": (
            "The 24-element signed/scalar stabilizer action is locally "
            "verified on three p64 plane points and applied to the global "
            "full-period moment sum. It leaves at most 199 entries in 55 "
            "orbits (from 1296). This is a proven symmetry upper bound, "
            "not the numerical values or a complete field-gate ledger."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
