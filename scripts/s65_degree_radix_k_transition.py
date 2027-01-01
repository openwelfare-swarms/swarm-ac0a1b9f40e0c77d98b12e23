#!/usr/bin/env python3
"""Verify and charge degree-D radix/K transitions without a dense K_D tensor."""

from __future__ import annotations

import itertools
import json
import random
import sys
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [
    str(ROOT / "scripts"),
    str(ROOT / "artifacts/prime-field-formal-source"),
]

import s5_fourpoint_matrix_circuit as fp  # noqa: E402


P = 67
R = 73
GATE = 1_138_695_161
PAIRS = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]


def monomial_exponents(degree: int) -> list[tuple[int, int, int]]:
    return [
        (a, b, degree - a - b)
        for a in range(degree + 1)
        for b in range(degree - a + 1)
    ]


def v2(x: np.ndarray) -> np.ndarray:
    return np.asarray(
        [x[i] * x[j] % P for i, j in PAIRS], dtype=np.int64
    )


def dv2(x: np.ndarray, dx: np.ndarray) -> np.ndarray:
    out = []
    for i, j in PAIRS:
        if i == j:
            out.append(2 * int(x[i]) * int(dx[i]) % P)
        else:
            out.append(
                (int(dx[i]) * int(x[j]) + int(x[i]) * int(dx[j])) % P
            )
    return np.asarray(out, dtype=np.int64)


def kcol2(kernel: np.ndarray, a: np.ndarray, b: np.ndarray) -> np.ndarray:
    out = []
    for row in range(3):
        total = 0
        for m in range(6):
            for n in range(6):
                coefficient = int(kernel[row, 2, m, n])
                if coefficient:
                    total += coefficient * int(a[m]) * int(b[n])
        out.append(total % P)
    return np.asarray(out, dtype=np.int64)


def vd_jet(
    x: np.ndarray, dx: np.ndarray, degree: int
) -> tuple[list[int], list[int]]:
    """Homogeneous Veronese value and derivative in the monomial basis."""
    powers = []
    dpowers = []
    for coordinate, tangent in zip(x, dx):
        pows = [1]
        dps = [0]
        for _ in range(degree):
            pows.append(pows[-1] * int(coordinate) % P)
            dps.append(
                (dps[-1] * int(coordinate) + pows[-2] * int(tangent))
                % P
            )
        powers.append(pows)
        dpowers.append(dps)

    values = []
    derivatives = []
    for exponents in monomial_exponents(degree):
        active = [
            index for index, exponent in enumerate(exponents) if exponent
        ]
        value = 1
        for index, exponent in enumerate(exponents):
            value = value * powers[index][exponent] % P
        derivative = 0
        for position, index in enumerate(active):
            product = dpowers[index][exponents[index]]
            for other in active:
                if other != index:
                    product = (
                        product
                        * powers[other][exponents[other]]
                        % P
                    )
            derivative = (derivative + product) % P
        values.append(value)
        derivatives.append(derivative)
    return values, derivatives


def degree_edge_charge(degree: int) -> dict:
    """Conservative power-table charge for one four-form jet transition."""
    m = (degree + 2) * (degree + 1) // 2
    exponents = monomial_exponents(degree)

    value_multiplies = 3 * max(0, degree - 1)
    derivative_multiplies = 6 * max(0, degree - 1)
    derivative_adds = 3 * max(0, degree - 1)
    for exponent in exponents:
        nonzero = sum(value > 0 for value in exponent)
        if nonzero == 2:
            value_multiplies += 1
            derivative_multiplies += 2
            derivative_adds += 1
        elif nonzero == 3:
            value_multiplies += 2
            derivative_multiplies += 4
            derivative_adds += 2

    veronese_gates = (
        value_multiplies + derivative_multiplies + derivative_adds
    )
    scale_gates = 2 * m
    # Per form: two parent 21-gate jet features, one value and two tangent
    # K column calls, one 3-entry tangent sum, then feature and scale gates.
    per_form = 42 + 3 * 40 + 3 + veronese_gates + scale_gates
    edge = 4 * per_form
    return {
        "degree": degree,
        "monomials": m,
        "value_multiplies": value_multiplies,
        "derivative_multiplies": derivative_multiplies,
        "derivative_adds": derivative_adds,
        "veronese_jet_gates": veronese_gates,
        "scale_gates": scale_gates,
        "per_form": per_form,
        "four_form_edge": edge,
    }


def p67_checks() -> dict:
    table = json.loads(
        (
            ROOT.parent
            / "majorplayer-chair/artifacts"
            / "finite-ring-tables-67-313-16693/table_67_73.json"
        ).read_text()
    )
    frames = np.asarray(table["F"], dtype=np.int64) % P
    derivs = np.asarray(table["dF"], dtype=np.int64) % P
    forms = table["L_normalized"]
    kernel = np.asarray(fp.load_fixture("p67")["K"], dtype=np.int64) % P

    exact_rows = {}
    for degree in (1, 2, 4):
        mismatches = 0
        for u0 in range(R):
            for u1 in range(R):
                for e0, e1 in ((0, 0), (1, 0), (0, 1), (1, 1)):
                    shifted = ((u0 + e0) % R, (u1 + e1) % R)
                    child = ((2 * u0 + e0) % R, (2 * u1 + e1) % R)
                    for a, b in forms:
                        ua = (a * u0 + b * u1) % R
                        ub = (a * shifted[0] + b * shifted[1]) % R
                        uz = (a * child[0] + b * child[1]) % R
                        ue = (a * e0 + b * e1) % R
                        fa, fb = frames[ua], frames[ub]
                        dfa, dfb = derivs[ua], derivs[ub]
                        va, vb = v2(fa), v2(fb)
                        dva, dvb = dv2(fa, dfa), dv2(fb, dfb)
                        m = kcol2(kernel, va, vb)
                        dm = (
                            kcol2(kernel, dva, vb)
                            + kcol2(kernel, va, dvb)
                        ) % P
                        value, tangent = vd_jet(m, dm, degree)
                        inverse = pow(int(frames[ue, 2]), -degree, P)
                        inverse2 = pow(2, -1, P) * inverse % P
                        expected_value, expected_tangent = vd_jet(
                            frames[uz], derivs[uz], degree
                        )
                        mismatches += int(
                            np.any(
                                np.asarray(value) * inverse % P
                                != np.asarray(expected_value)
                            )
                        )
                        mismatches += int(
                            np.any(
                                np.asarray(tangent) * inverse2 % P
                                != np.asarray(expected_tangent)
                            )
                        )
        exact_rows[str(degree)] = {
            "degree": degree,
            "checked_transition_states": R * R * 4 * 4,
            "value_and_tangent_mismatches": mismatches,
        }
        assert mismatches == 0

    rng = random.Random(20270102)
    sampled = {}
    for degree in (8, 16, 32, 64):
        mismatches = 0
        for _ in range(100):
            u0, u1 = rng.randrange(R), rng.randrange(R)
            e0, e1 = rng.choice(((0, 0), (1, 0), (0, 1), (1, 1)))
            shifted = ((u0 + e0) % R, (u1 + e1) % R)
            child = ((2 * u0 + e0) % R, (2 * u1 + e1) % R)
            a, b = rng.choice(forms)
            ua = (a * u0 + b * u1) % R
            ub = (a * shifted[0] + b * shifted[1]) % R
            uz = (a * child[0] + b * child[1]) % R
            ue = (a * e0 + b * e1) % R
            fa, fb = frames[ua], frames[ub]
            dfa, dfb = derivs[ua], derivs[ub]
            va, vb = v2(fa), v2(fb)
            dva, dvb = dv2(fa, dfa), dv2(fb, dfb)
            m = kcol2(kernel, va, vb)
            dm = (kcol2(kernel, dva, vb) + kcol2(kernel, va, dvb)) % P
            value, tangent = vd_jet(m, dm, degree)
            inverse = pow(int(frames[ue, 2]), -degree, P)
            inverse2 = pow(2, -1, P) * inverse % P
            expected_value, expected_tangent = vd_jet(
                frames[uz], derivs[uz], degree
            )
            mismatches += int(
                np.any(
                    np.asarray(value) * inverse % P
                    != np.asarray(expected_value)
                )
            )
            mismatches += int(
                np.any(
                    np.asarray(tangent) * inverse2 % P
                    != np.asarray(expected_tangent)
                )
            )
        sampled[str(degree)] = {
            "degree": degree,
            "checked_transition_states": 100,
            "value_and_tangent_mismatches": mismatches,
        }
        assert mismatches == 0
    return {"exhaustive": exact_rows, "sampled": sampled}


def main() -> None:
    charges = {
        degree: degree_edge_charge(degree)
        for degree in (1, 2, 4, 8, 16, 32, 64)
    }
    assert charges[1]["four_form_edge"] == 684

    # Corrected ordered Walsh tree from the verified advisor certificate
    # s133-character-tree.  For a root length ell=2^t q, q odd, the number
    # of surviving character prefixes at depth j is 2^max(0,j-t).
    root_lengths = [8, 5, 57, 26, 55, 60, 57, 47, 11, 22, 63, 39, 8]
    axis_labels = []
    for depth in range(7):
        count = 0
        for length in root_lengths:
            valuation = 0
            remaining = length
            while remaining % 2 == 0:
                remaining //= 2
                valuation += 1
            count += 2 ** max(0, depth - valuation)
        axis_labels.append(count)
    assert axis_labels == [13, 21, 39, 76, 152, 304, 608]
    depth_nodes = [count * count for count in axis_labels]
    assert depth_nodes == [169, 441, 1521, 5776, 23104, 92416, 369664]
    depth_edges = {
        depth: depth_nodes[depth] for depth in range(1, 7)
    }
    assert sum(depth_edges.values()) == 492922

    nominal_degrees = {depth: 2 ** (6 - depth) for depth in range(1, 7)}
    upper_degrees = {depth: 2 ** (7 - depth) for depth in range(1, 7)}
    nominal_edges = sum(
        depth_edges[depth] * charges[nominal_degrees[depth]]["four_form_edge"]
        for depth in range(1, 7)
    )
    upper_edges = sum(
        depth_edges[depth] * charges[upper_degrees[depth]]["four_form_edge"]
        for depth in range(1, 7)
    )
    assert nominal_edges == 388_011_288
    assert upper_edges == 571_082_328

    leaves = 369664
    boxes = 169
    nodes = 493091
    stages = {
        "degree_weighted_edges_upper_schedule": upper_edges,
        "leaf_value_and_four_separate_variations": leaves * 459,
        "leaf_selector_weighting": leaves * 405,
        "tree_accumulation": (leaves - 1) * 405,
        "root_frame_initialization": boxes * 16 * 15872,
        "unrolled_addressing": nodes * 32,
        "final_405_postprocessing": 20_000,
        "shared_constants_and_inverse": 1_000_000,
    }
    total = sum(stages.values())
    assert total == 1_099_902_339
    assert total < GATE

    result = {
        "task": "s65-p64-final-coefficients",
        "identity": (
            "M=K_{:,2}(V2(F(a)),V2(F(b))) is F2(a-b)*F(a+b); "
            "therefore VD(F(a+b))=VD(M)/F2(a-b)^D and "
            "dVD(F(a+b))=dVD(M,dM)/(2*F2(a-b)^D)."
        ),
        "p67_verification": p67_checks(),
        "degree_edge_charges": {
            str(degree): charge for degree, charge in charges.items()
        },
        "depth_edge_counts": {
            str(depth): count for depth, count in depth_edges.items()
        },
        "ordered_tree_nodes": {
            str(depth): count for depth, count in enumerate(depth_nodes)
        },
        "degree_schedules": {
            "nominal": {
                "degrees": nominal_degrees,
                "edge_gates": nominal_edges,
            },
            "upper": {
                "degrees": upper_degrees,
                "edge_gates": upper_edges,
            },
        },
        "p64_upper_ledger": {
            "charged_stages": stages,
            "total_charged_gates": total,
            "gate": GATE,
            "margin": GATE - total,
        },
        "scope": (
            "The degree-D transition is executed on p67 for all 85,264 "
            "states at D=1,2,4 and on 100 sampled states at each of "
            "D=8,16,32,64. The upper p64 ledger charges the corrected "
            "369,664-leaf ordered Walsh tree, with one extra degree-"
            "doubling level at every depth. It is post-H0 transform "
            "arithmetic and still fits below the gate. The root H0 cell "
            "data-generation circuit is not supplied by this ledger."
        ),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
