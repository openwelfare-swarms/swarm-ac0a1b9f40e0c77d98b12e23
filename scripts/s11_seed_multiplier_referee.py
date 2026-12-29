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
CTX = Path("/tmp/advisor-k-law-complete-package/context")
ONE = Path("/tmp/one-leg-extraction")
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
    values = {v: diag_pairs(k_law, l_rows, seeds[v]) for v in ordered}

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

    direct_iterations = len(ordered) * 405 * R * HALF
    # Conservative direct arithmetic count per loop term:
    # 8 M (a0,a1,b0,b1 and two products/two scales) and 6 A.
    direct_m = direct_iterations * 8
    direct_a = direct_iterations * 6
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
            "iterations": direct_iterations,
            "conservative_M": direct_m,
            "conservative_A": direct_a,
            "conservative_field_ops": direct_m + direct_a,
            "scope": "direct residue-pair schedule; no claim of optimal straight-line compilation",
        },
        "budget_comparison": {
            "p67_trace_circuit_gates": 221250,
            "p67_published_combined_gates": 253538,
            "hundred_x_milestone": 46571,
            "direct_multiplier_ops_hit_253538": direct_m + direct_a < 253538,
            "direct_multiplier_ops_hit_46571": direct_m + direct_a < 46571,
            "note": (
                "The direct seven-seed construction is far above both budgets; "
                "the unique public solve is established, but a compiled pair "
                "circuit under budget is not supplied by this direct schedule."
            ),
        },
        "verdict": (
            "For the full seven ordered seeds all 810 diagonal targets and "
            "1,620 U/V multipliers are uniquely determined: every output "
            "type has rank 2 and nullity 0. The six rotation seeds alone "
            "have rank 1 and nullity 1 (U arbitrary); the unit-1 seed is "
            "necessary. The construction is public and uncalibrated, but "
            "the direct residue-pair schedule does not reach 253,538 or "
            "46,571 charged field operations."
        ),
        "wall_seconds": time.perf_counter() - started,
    }
    out = ROOT / "reports/s11-seed-multiplier-referee.json"
    out.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
