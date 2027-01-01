#!/usr/bin/env python3
"""Symmetry support and unfolding ranks of the full-period moment tensor."""

from __future__ import annotations

import hashlib
import itertools
import json
import sys
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [
    str(ROOT / "scripts"),
    str(ROOT / "artifacts/prime-field-formal-source"),
]

import s27_s7_generic_interface as s27  # noqa: E402
import s5_fourpoint_matrix_circuit as fp  # noqa: E402
import s30_s133_gmix_actual_p67 as s30  # noqa: E402


PAIRS = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]


def rank_mod(matrix: np.ndarray, p: int) -> int:
    matrix = np.asarray(matrix, dtype=np.int64) % p
    rows, columns = matrix.shape
    rank = 0
    for column in range(columns):
        nz = np.nonzero(matrix[rank:, column])[0]
        if not len(nz):
            continue
        pivot = rank + int(nz[0])
        matrix[[rank, pivot]] = matrix[[pivot, rank]]
        inv = pow(int(matrix[rank, column]), -1, p)
        matrix[rank] = matrix[rank] * inv % p
        below = np.nonzero(matrix[rank + 1:, column])[0] + rank + 1
        if len(below):
            matrix[below] = (
                matrix[below] - matrix[below, column][:, None] * matrix[rank]
            ) % p
        rank += 1
        if rank == rows:
            break
    return rank


def grade(index: int) -> tuple[int, int]:
    return (
        int(index % 3 < 2) ^ int(index >= 3),
        (int(index % 3 == 1) - int(index >= 3)) % 3,
    )


def main() -> None:
    p, r, frames, derivs, forms = s27.p67_fixture()
    frames = np.asarray(frames, dtype=np.int64) % p
    moment = np.zeros((6,) * 4, dtype=np.int64)
    for s in range(r):
        for h in range(r):
            addresses = [(a * s + b * h) % r for a, b in forms]
            features = []
            for address in addresses:
                x = frames[address]
                features.append(
                    np.array(
                        [x[i] * x[j] % p for i, j in PAIRS],
                        dtype=np.int64,
                    )
                )
            moment = (
                moment
                + np.einsum(
                    "i,j,k,l->ijkl", *features, dtype=np.int64
                )
            ) % p

    nonzero = [
        list(map(int, index))
        for index in np.argwhere(moment)
    ]
    support_hash = hashlib.sha256(
        json.dumps(nonzero, separators=(",", ":")).encode()
    ).hexdigest()

    # Quadratic component grade is the sum of the two frame grades.
    quadratic_grades = []
    for i, j in PAIRS:
        gi, gj = grade(i), grade(j)
        quadratic_grades.append(
            ((gi[0] + gj[0]) % 2, (gi[1] + gj[1]) % 3)
        )
    grade_support = []
    for a in range(6):
        for b in range(6):
            for c in range(6):
                for d in range(6):
                    even = (
                        quadratic_grades[a][0]
                        + quadratic_grades[b][0]
                        + quadratic_grades[c][0]
                        + quadratic_grades[d][0]
                    ) % 2
                    third = (
                        quadratic_grades[a][1]
                        + quadratic_grades[b][1]
                        + quadratic_grades[c][1]
                        + quadratic_grades[d][1]
                    ) % 3
                    if (even, third) == (0, 0):
                        grade_support.append((a, b, c, d))
    assert len(grade_support) == 217
    assert len(nonzero) == 193
    assert all(tuple(index) in set(grade_support) for index in nonzero)

    unfolding_ranks = {}
    for permutation in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
        rank = rank_mod(
            moment.transpose(permutation).reshape(36, 36), p
        )
        unfolding_ranks[str(permutation)] = rank

    # p67 exact stabilizer-orbit consistency check.
    omega, rho = 8, 37
    normalized = json.loads(
        (
            ROOT.parent
            / "majorplayer-chair/artifacts/finite-ring-tables-67-313-16693"
            / "table_67_73.json"
        ).read_text()
    )["L_normalized"]
    allowed = []
    for j, (x, y) in enumerate(normalized):
        for sign in (1, -1):
            for exponent, scale in enumerate(
                (1, omega, omega * omega % r)
            ):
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
            for x, y in normalized:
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

    # Recompute M for the normalized forms used by the matrix action.
    normalized_moment = np.zeros((6,) * 4, dtype=np.int64)
    for s in range(r):
        for h in range(r):
            vectors = []
            for a, b in normalized:
                x = frames[(a * s + b * h) % r]
                vectors.append(
                    np.array(
                        [int(x[i]) * int(x[j]) % p for i, j in PAIRS],
                        dtype=np.int64,
                    )
                )
            normalized_moment = (
                normalized_moment
                + np.einsum(
                    "i,j,k,l->ijkl", *vectors, dtype=np.int64
                )
            ) % p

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
    relation_failures = 0
    predicted_nonzero_entries = 0
    orbit_count = 0
    nonzero_orbit_list = []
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
            predicted_nonzero_entries += len(orbit)
            nonzero_orbit_list.append(orbit)
        for index, coefficient in orbit.items():
            expected = (
                int(normalized_moment[index]) * coefficient % p
            )
            if int(normalized_moment[start]) != expected:
                relation_failures += 1
    assert relation_failures == 0
    assert predicted_nonzero_entries == 199
    assert np.count_nonzero(normalized_moment) == 193

    reconstructed = np.zeros((6,) * 4, dtype=np.int64)
    reconstruction_multiplications = 0
    independent_nonzero_reps = 0
    representative_values = []
    for orbit in nonzero_orbit_list:
        start = next(iter(orbit))
        representative = int(normalized_moment[start])
        if representative:
            independent_nonzero_reps += 1
            representative_values.append([list(start), representative])
        for index, coefficient in orbit.items():
            if representative and coefficient != 1:
                reconstruction_multiplications += 1
            reconstructed[index] = representative * coefficient % p
    assert np.array_equal(reconstructed, normalized_moment)

    # Exact RREF pivot minor in the 36x36 pair unfolding.  Count how many
    # independent orbit parameters that just one invertible minor already
    # touches.
    unfolding = normalized_moment.reshape(36, 36)
    work = unfolding.copy() % p
    row_labels = list(range(36))
    pivot_rows = []
    pivot_columns = []
    rank = 0
    for column in range(36):
        nz = np.nonzero(work[rank:, column])[0]
        if not len(nz):
            continue
        swap = rank + int(nz[0])
        work[[rank, swap]] = work[[swap, rank]]
        row_labels[rank], row_labels[swap] = (
            row_labels[swap],
            row_labels[rank],
        )
        pivot_columns.append(column)
        pivot_rows.append(row_labels[rank])
        inverse = pow(int(work[rank, column]), -1, p)
        work[rank] = work[rank] * inverse % p
        below = np.nonzero(work[rank + 1:, column])[0] + rank + 1
        if len(below):
            work[below] = (
                work[below] - work[below, column][:, None] * work[rank]
            ) % p
        rank += 1
    orbit_label = {}
    for orbit_number, orbit in enumerate(nonzero_orbit_list):
        for index, coefficient in orbit.items():
            orbit_label[index] = (orbit_number, int(coefficient))
    pivot_orbit_ids = set()
    pivot_coefficient_pairs = set()
    for rrow in pivot_rows:
        ra, rb = divmod(int(rrow), 6)
        for column in pivot_columns:
            cc, dd = divmod(int(column), 6)
            key = (ra, rb, cc, dd)
            if key in orbit_label:
                oid, coefficient = orbit_label[key]
                pivot_orbit_ids.add(oid)
                pivot_coefficient_pairs.add((oid, coefficient))
    assert rank == 25
    assert len(pivot_orbit_ids) == 40
    assert len(pivot_coefficient_pairs) == 54

    K_tensor = np.asarray(fp.load_fixture("p67")["K"], dtype=np.int64) % p
    actual_B2 = np.einsum(
        "ijkl,abcd->ijklabcd", normalized_moment, normalized_moment
    ).reshape(1296, 1296)
    reconstructed_B2 = np.einsum(
        "ijkl,abcd->ijklabcd", reconstructed, reconstructed
    ).reshape(1296, 1296)
    actual_terminal = s30.apply_k4_to_b2(actual_B2, K_tensor, p=p)
    reconstructed_terminal = s30.apply_k4_to_b2(
        reconstructed_B2, K_tensor, p=p
    )
    assert np.array_equal(actual_terminal, reconstructed_terminal)

    result = {
        "task": "s65-p64-final-coefficients",
        "control": "p67-r73-full-plane",
        "moment_entries": 1296,
        "symmetry_grade_support_upper_bound": len(grade_support),
        "actual_nonzero_support": len(nonzero),
        "support_sha256": support_hash,
        "pair_unfolding_ranks_36x36": unfolding_ranks,
        "stabilizer_orbit_check": {
            "matrices": len(matrices),
            "orbits": orbit_count,
            "predicted_nonzero_entries": predicted_nonzero_entries,
            "actual_nonzero_entries": int(np.count_nonzero(normalized_moment)),
            "extra_zero_entries_not_forced_by_linear_characters": (
                predicted_nonzero_entries
                - int(np.count_nonzero(normalized_moment))
            ),
            "orbit_relation_failures": relation_failures,
            "reconstructed_entries": int(np.count_nonzero(reconstructed)),
            "reconstruction_multiplications": (
                reconstruction_multiplications
            ),
            "independent_nonzero_representatives": (
                independent_nonzero_reps
            ),
            "representative_values": representative_values,
            "terminal_replay_mismatches": int(
                np.count_nonzero(actual_terminal - reconstructed_terminal)
            ),
            "unfolding_rank": rank,
            "orbit_parameters_in_pivot_minor": len(pivot_orbit_ids),
            "coefficient_instances_in_pivot_minor": len(
                pivot_coefficient_pairs
            ),
        },
        "scope": (
            "The equal-character scalar symmetry cuts the 1296-entry "
            "quadratic moment tensor to at most 217 coordinates (193 in "
            "the p67 control). Pair unfoldings have rank 25. This is a "
            "structural compression of the full-period moment, not a "
            "field-gate construction."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
