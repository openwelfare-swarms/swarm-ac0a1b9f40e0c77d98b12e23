#!/usr/bin/env python3
"""Exact p67 seed-law multiplier identifiability referee.

Builds the 405 value/variation diagonal pairs directly from the public
ordered K law, the seven public seed inputs, the fixed L rows and the
endpoint weights.  It never reads a reference output file to construct
the U/V multipliers.  The optional matrices.tsv check is comparison only.
"""

from __future__ import annotations

import csv
import json
import re
import time
from itertools import combinations_with_replacement
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
CTX_CANDIDATES = (
    Path("/tmp/advisor-k-law-complete-package/context"),
    ROOT / ".workflow-probes/advisor-k-law-complete-package/context",
    ROOT / "artifacts/advisor-context",
)
CTX = next((path for path in CTX_CANDIDATES if path.exists()), CTX_CANDIDATES[0])
ONE_CANDIDATES = (
    Path("/tmp/one-leg-extraction"),
    ROOT / ".workflow-probes/one-leg-extraction",
)
ONE = next((path for path in ONE_CANDIDATES if path.exists()), ONE_CANDIDATES[0])
TRACE = Path("/tmp/finite-trace-transfer")

P = 67
R = 73
BOX = 128
HALF = 64


def parse_k() -> list:
    text = (CTX / "K-LAW-ORDERED-DEPTH-CONTEXT.md").read_text()
    rows = re.findall(r"row 3\*\d\+\d = \d+: (.+)", text)
    parsed = [
        [tuple(map(int, item)) for item in re.findall(r"\((\d+),(\d+)\)=(\d+)", row)]
        for row in rows
    ]
    if len(parsed) != 9 or sum(map(len, parsed)) != 48:
        raise AssertionError("unexpected K1 context")
    return parsed


def parse_l() -> list[tuple[int, int]]:
    text = (CTX / "K-LAW-FOURFOLD-FRAME-CONTEXT.md").read_text()
    rows = re.findall(r"= (\d+)\*s\s*\+\s*(\d+)\*t\s*mod 73", text)
    out = [(int(a), int(b)) for a, b in rows]
    if len(out) != 4:
        raise AssertionError("unexpected L rows")
    return out


def recover_rows(k_law: list, seed: list[int]) -> tuple[list[list[int]], list[list[int]]]:
    pairs = list(combinations_with_replacement(range(3), 2))

    def v2(x):
        return [x[i] * x[j] % P for i, j in pairs]

    def dv2(x, dx):
        return [
            (dx[i] * x[j] + x[i] * dx[j]) % P for i, j in pairs
        ]

    def act(x, y):
        return [
            sum(c * x[i] * y[j] for i, j, c in row) % P
            for row in k_law
        ]

    ladder = [seed]
    for _ in range(9):
        ladder.append(act(v2(ladder[-1]), v2(ladder[-1]))[2::3])
    if ladder[-1] != seed:
        raise AssertionError("seed ladder did not close")
    c0 = pow(seed[0], -1, P)
    d0 = [
        -value * c0 % P
        for value in act([0, 0, 0, 0, 1, 0], v2(seed))[::3]
    ]
    d_scaled = d0
    for value in ladder[:-1]:
        d_scaled = act(dv2(value, d_scaled), v2(value))[2::3]
    z_norm = -d_scaled[0] * pow(511, -1, P) % P
    frames = [[0, 0, 1], seed]
    derivs = [
        [0, 1, 0],
        [(a + c0 * z_norm * b) % P for a, b in zip(d0, seed)],
    ]
    for n in range(2, R):
        a, b = (n + 1) // 2, n // 2
        offset = 0 if n % 2 else 2
        f = act(v2(frames[a]), v2(frames[b]))[offset::3]
        d = act(dv2(frames[a], derivs[a]), v2(frames[b]))[offset::3]
        if n % 2:
            f = [x * c0 % P for x in f]
            d = [(x - z_norm * y) * c0 % P for x, y in zip(d, f)]
        frames.append(f)
        derivs.append(d)
    return frames, derivs


def output_type(c: int) -> tuple[int, int]:
    channel, index = divmod(c, 81)
    digits = [(index // (3**i)) % 3 for i in range(4)]
    return (
        (sum(x < 2 for x in digits) + int(channel != 0)) % 2,
        (digits.count(1) - int(channel != 0)) % 3,
    )


def features(seed: list[int]) -> list[int]:
    f0, f1, f2, d0, d1, d2 = seed
    return [1, d0 * d0 % P, d0, f0, f1, d2, (f2 - 38) % P]


def rank_mod(matrix: list[list[int]]) -> int:
    m = [[x % P for x in row] for row in matrix]
    if not m:
        return 0
    rank = 0
    for col in range(len(m[0])):
        pivot = next(
            (i for i in range(rank, len(m)) if m[i][col]), None
        )
        if pivot is None:
            continue
        m[rank], m[pivot] = m[pivot], m[rank]
        inv = pow(m[rank][col], -1, P)
        m[rank] = [x * inv % P for x in m[rank]]
        for i in range(rank + 1, len(m)):
            if not m[i][col]:
                continue
            f = m[i][col]
            m[i] = [(m[i][j] - f * m[rank][j]) % P for j in range(len(m[i]))]
        rank += 1
    return rank


def diag_pairs(k_law: list, l_rows: list[tuple[int, int]],
               seed: list[int]) -> list[tuple[int, int]]:
    frames, derivs = recover_rows(k_law, seed[:3])
    weights = [1 + int(i < 55) for i in range(R)]
    beta = weights + [0] * (BOX - R)
    out: list[tuple[int, int]] = []
    for channel in range(5):
        for coord in range(81):
            digits = [
                (coord // (3**i)) % 3 for i in range(4)
            ]
            arr = []
            for factor in range(4):
                source = derivs if channel == factor + 1 else frames
                arr.append([source[u][digits[factor]] for u in range(R)])
            m00 = m11 = 0
            for u in range(R):
                au = weights[u]
                for t in range(HALF):
                    addresses = [
                        [
                            (l_rows[i][0] * u + l_rows[i][1] * (t + shift)) % R
                            for shift in (0, HALF)
                        ]
                        for i in range(4)
                    ]
                    a0 = arr[0][addresses[0][0]] * arr[2][addresses[2][0]] % P
                    a1 = arr[0][addresses[0][1]] * arr[2][addresses[2][1]] % P
                    b0 = (
                        beta[t]
                        * arr[1][addresses[1][0]]
                        * arr[3][addresses[3][0]]
                        % P
                    )
                    b1 = (
                        beta[t + HALF]
                        * arr[1][addresses[1][1]]
                        * arr[3][addresses[3][1]]
                        % P
                    )
                    m00 = (m00 + au * (a0 + a1) * (b0 + b1)) % P
                    m11 = (m11 + au * (a0 - a1) * (b0 - b1)) % P
            inv2 = pow(2, -1, P)
            out.append((m00 * inv2 % P, m11 * inv2 % P))
    return out


def _scale_small(value: int, weight: int) -> int:
    """Multiply by 1, 2, or 4 using additions only."""

    if weight not in (1, 2, 4):
        raise AssertionError(f"unexpected weight {weight}")
    while weight > 1:
        value = (value + value) % P
        weight //= 2
    return value


def diag_pairs_fast(
    k_law: list, l_rows: list[tuple[int, int]], seed: list[int]
) -> list[tuple[int, int]]:
    """Two-sign diagonal schedule sharing both pair products and weights.

    The endpoint weight at t+64 is nonzero only for t=0..8.  For the
    remaining 55 values, only the two ``B0`` products are formed and the
    two diagonal signs share the same ``A0``/``A1`` tables.  The five value
    and variation channels share those tables as well.
    """

    frames, derivs = recover_rows(k_law, seed[:3])
    common0 = [[0] * 81 for _ in range(5)]
    common1 = [[0] * 81 for _ in range(5)]
    special0 = [[0] * 81 for _ in range(5)]
    special1 = [[0] * 81 for _ in range(5)]
    out_indices = [
        (row // 3, row % 3, col // 3, col % 3)
        for row in range(9)
        for col in range(9)
    ]
    out_index = [
        d0 + 3 * d1 + 9 * d2 + 27 * d3
        for d0, d2, d1, d3 in out_indices
    ]

    for u in range(R):
        alpha = 2 if u < 55 else 1
        for t in range(HALF):
            has_second = t < 9
            weight0 = alpha * (2 if t < 55 else 1)

            # Shift t. All six value/derivative pair tables are needed.
            points = [
                (frames[(a * u + b * t) % R], derivs[(a * u + b * t) % R])
                for a, b in l_rows
            ]
            value_a0 = [
                points[0][0][d0] * points[2][0][d2] % P
                for d0 in range(3)
                for d2 in range(3)
            ]
            deriv_a0 = [
                points[0][1][d0] * points[2][0][d2] % P
                for d0 in range(3)
                for d2 in range(3)
            ]
            deriv_a2 = [
                points[0][0][d0] * points[2][1][d2] % P
                for d0 in range(3)
                for d2 in range(3)
            ]
            value_b0 = [
                points[1][0][d1] * points[3][0][d3] % P
                for d1 in range(3)
                for d3 in range(3)
            ]
            deriv_b1 = [
                points[1][1][d1] * points[3][0][d3] % P
                for d1 in range(3)
                for d3 in range(3)
            ]
            deriv_b3 = [
                points[1][0][d1] * points[3][1][d3] % P
                for d1 in range(3)
                for d3 in range(3)
            ]
            value_b0 = [_scale_small(x, weight0) for x in value_b0]
            deriv_b1 = [_scale_small(x, weight0) for x in deriv_b1]
            deriv_b3 = [_scale_small(x, weight0) for x in deriv_b3]

            # Shift t+64. The B tables vanish after t=8.
            points1 = [
                (
                    frames[(a * u + b * (t + HALF)) % R],
                    derivs[(a * u + b * (t + HALF)) % R],
                )
                for a, b in l_rows
            ]
            value_a1 = [
                points1[0][0][d0] * points1[2][0][d2] % P
                for d0 in range(3)
                for d2 in range(3)
            ]
            deriv_a1 = [
                points1[0][1][d0] * points1[2][0][d2] % P
                for d0 in range(3)
                for d2 in range(3)
            ]
            deriv_a3 = [
                points1[0][0][d0] * points1[2][1][d2] % P
                for d0 in range(3)
                for d2 in range(3)
            ]

            if has_second:
                value_b1 = [
                    points1[1][0][d1] * points1[3][0][d3] % P
                    for d1 in range(3)
                    for d3 in range(3)
                ]
                deriv_b2 = [
                    points1[1][1][d1] * points1[3][0][d3] % P
                    for d1 in range(3)
                    for d3 in range(3)
                ]
                deriv_b4 = [
                    points1[1][0][d1] * points1[3][1][d3] % P
                    for d1 in range(3)
                    for d3 in range(3)
                ]
                value_b1 = [_scale_small(x, alpha) for x in value_b1]
                deriv_b2 = [_scale_small(x, alpha) for x in deriv_b2]
                deriv_b4 = [_scale_small(x, alpha) for x in deriv_b4]

            a0_tables = [
                value_a0,
                deriv_a0,
                value_a0,
                deriv_a2,
                value_a0,
            ]
            a1_tables = [
                value_a1,
                deriv_a1,
                value_a1,
                deriv_a3,
                value_a1,
            ]
            b0_tables = [
                value_b0,
                value_b0,
                deriv_b1,
                value_b0,
                deriv_b3,
            ]
            if has_second:
                b1_tables = [
                    value_b1,
                    value_b1,
                    deriv_b2,
                    value_b1,
                    deriv_b4,
                ]

            for channel in range(5):
                a0 = a0_tables[channel]
                a1 = a1_tables[channel]
                b0 = b0_tables[channel]
                if has_second:
                    b1 = b1_tables[channel]
                    a_plus = [(a0[i] + a1[i]) % P for i in range(9)]
                    a_minus = [(a0[i] - a1[i]) % P for i in range(9)]
                    b_plus = [(b0[i] + b1[i]) % P for i in range(9)]
                    b_minus = [(b0[i] - b1[i]) % P for i in range(9)]
                    acc0 = special0[channel]
                    acc1 = special1[channel]
                    for cell, oi in enumerate(out_index):
                        ai, bi = divmod(cell, 9)
                        acc0[oi] = (
                            acc0[oi] + a_plus[ai] * b_plus[bi]
                        ) % P
                        acc1[oi] = (
                            acc1[oi] + a_minus[ai] * b_minus[bi]
                        ) % P
                else:
                    acc0 = common0[channel]
                    acc1 = common1[channel]
                    for cell, oi in enumerate(out_index):
                        ai, bi = divmod(cell, 9)
                        b = b0[bi]
                        acc0[oi] = (acc0[oi] + a0[ai] * b) % P
                        acc1[oi] = (acc1[oi] + a1[ai] * b) % P

    inv2 = pow(2, -1, P)
    out: list[tuple[int, int]] = []
    for channel in range(5):
        for oi in range(81):
            m00 = (
                common0[channel][oi]
                + common1[channel][oi]
                + special0[channel][oi]
            ) * inv2 % P
            m11 = (
                common0[channel][oi]
                - common1[channel][oi]
                + special1[channel][oi]
            ) * inv2 % P
            out.append((m00, m11))
    return out


def read_seeds() -> dict[int, list[int]]:
    cases = json.loads((ONE / "checks.json").read_text())["cases"]
    return {
        int(key): row["F1"] + row["D1"] for key, row in cases.items()
    }


def main() -> None:
    started = time.perf_counter()
    k_law = parse_k()
    l_rows = parse_l()
    seeds = read_seeds()
    ordered = sorted(seeds)
    values = {v: diag_pairs_fast(k_law, l_rows, seeds[v]) for v in ordered}

    # Optional comparison only; never used to construct U/V.
    reference = {}
    matrices = TRACE / "matrices.tsv"
    if matrices.exists():
        with matrices.open() as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                if not row["ordering"].isdigit():
                    continue
                v = int(row["ordering"])
                if v not in values:
                    continue
                idx = 81 * int(row["channel"]) + int(row["coordinate"])
                reference[v, idx] = (int(row["M00"]), int(row["M11"]))
    reference_mismatches = sum(
        values[v][c] != reference[v, c]
        for v in ordered
        for c in range(405)
        if (v, c) in reference
    )

    full = {
        v: features(seeds[v]) for v in ordered
    }
    types = sorted({output_type(c) for c in range(405)})
    rank_rows = {}
    for typ in types:
        e, k = typ
        col = 3 * e + k
        rows = [[full[v][-1], full[v][col]] for v in ordered]
        six_rows = [[full[v][-1], full[v][col]] for v in ordered if v != 1]
        rank_rows[str(typ)] = {
            "seven_seed_rank": rank_mod(rows),
            "seven_seed_nullity": 2 - rank_mod(rows),
            "six_rotation_rank": rank_mod(six_rows),
            "six_rotation_nullity": 2 - rank_mod(six_rows),
            "unit1_unit6_minor": 6 * full[6][col] % P,
        }

    # Unique solve from the two independent representative rows unit1/unit6.
    ucoef = {}
    vcoef = {}
    mismatches = 0
    for c in range(405):
        e, k = output_type(c)
        col = 3 * e + k
        h1, h6 = full[1][col], full[6][col]
        for sign in range(2):
            vv = values[6][c][sign] * pow(h6, -1, P) % P
            uu = (values[1][c][sign] - vv * h1) * pow(6, -1, P) % P
            ucoef[c, sign] = uu
            vcoef[c, sign] = vv
    for v in ordered:
        for c in range(405):
            e, k = output_type(c)
            col = 3 * e + k
            for sign in range(2):
                got = (
                    ucoef[c, sign] * full[v][-1]
                    + vcoef[c, sign] * full[v][col]
                ) % P
                mismatches += int(got != values[v][c][sign])

    old_iterations = len(ordered) * 405 * R * HALF
    old_m = old_iterations * 8
    old_a = old_iterations * 6
    # Exact two-row construction schedule: u in Z_73 and t=0..63,
    # sharing the four pair tables across all five channels.  The t+64
    # branch is evaluated only for t=0..8.
    fast_m = fast_a = 0
    for u in range(R):
        alpha = 2 if u < 55 else 1
        for t in range(HALF):
            second = t < 9
            fast_m += (108 if second else 81) + 5 * 2 * 81
            fast_a += (990 if second else 810)
            weight0 = alpha * (2 if t < 55 else 1)
            fast_a += 27 * (weight0.bit_length() - 1)
            if second:
                fast_a += 27 * (alpha.bit_length() - 1)
    fast_m += 5 * 81 * 2
    fast_a += 5 * 81 * 4
    construction_m = 2 * fast_m
    construction_a = 2 * fast_a
    replay_m = len(ordered) * fast_m
    replay_a = len(ordered) * fast_a
    direct_ops = construction_m + construction_a
    result = {
        "task": "s11-seed-multiplier-referee",
        "p": P,
        "r": R,
        "ordered_seeds": ordered,
        "diagonal_pairs": 405 * 2,
        "multipliers": 405 * 2 * 2,
        "reference_matrix_mismatches": reference_mismatches,
        "base_reference_rows": len(reference),
        "rank_equations": rank_rows,
        "full_seed_rank_all_types": all(
            row["seven_seed_rank"] == 2 for row in rank_rows.values()
        ),
        "six_rotation_rank_all_types": all(
            row["six_rotation_rank"] == 1 for row in rank_rows.values()
        ),
        "unique_solution_mismatches": mismatches,
        "nonzero_U": sum(value != 0 for value in ucoef.values()),
        "nonzero_V": sum(value != 0 for value in vcoef.values()),
        "direct_construction": {
            "required_seed_rows": [1, 6],
            "rows_used": 2,
            "old_seven_seed_iterations": old_iterations,
            "old_seven_seed_M": old_m,
            "old_seven_seed_A": old_a,
            "old_seven_seed_field_ops": old_m + old_a,
            "fast_construction_M": construction_m,
            "fast_construction_A": construction_a,
            "fast_construction_field_ops": direct_ops,
            "fast_all_seven_replay_M": replay_m,
            "fast_all_seven_replay_A": replay_a,
            "fast_all_seven_replay_field_ops": replay_m + replay_a,
            "improvement_over_old_seven_seed": (old_m + old_a) / direct_ops,
            "improvement_all_seven_replay": (old_m + old_a) / (replay_m + replay_a),
            "scope": (
                "charged public construction of U/V from seeds 1 and 6; "
                "all seven rows are still evaluated for the public replay check"
            ),
        },
        "budget_comparison": {
            "p67_trace_circuit_gates": 221250,
            "p67_published_combined_gates": 253538,
            "hundred_x_milestone": 46571,
            "advisor_multiplier_gates": 19678662,
            "direct_multiplier_ops_hit_253538": direct_ops < 253538,
            "direct_multiplier_ops_hit_46571": direct_ops < 46571,
            "direct_multiplier_ops_below_advisor": direct_ops < 19678662,
            "note": (
                "The optimized two-row schedule is below the advisor's "
                "19,678,662 gates but still above both circuit budgets."
            ),
        },
        "verdict": (
            "For the full seven ordered seeds all 810 diagonal targets and "
            "1,620 U/V multipliers are uniquely determined: every output "
            "type has rank 2 and nullity 0. The six rotation seeds alone "
            "have rank 1 and nullity 1 (U arbitrary); the unit-1 seed is "
            "necessary. The construction is public and uncalibrated, but "
            "the charged two-row construction is 16,604,622 field operations, "
            "below the advisor's 19,678,662 but above 253,538 and 46,571."
        ),
        "wall_seconds": time.perf_counter() - started,
    }
    out = ROOT / "reports/s11-seed-multiplier-referee.json"
    out.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
