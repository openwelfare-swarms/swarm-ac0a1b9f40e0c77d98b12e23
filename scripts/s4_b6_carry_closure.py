#!/usr/bin/env python3
"""Exact B=6 carry/stride closure obstruction for the supplied p=37, r=31 table.

All linear algebra and matrix weights are exact over F_37, Z, or Fraction.
Only the final displayed power iteration uses binary floating point.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
import tempfile
import zipfile
from collections import Counter, deque
from fractions import Fraction
from itertools import product
from pathlib import Path


P = 37
R = 31
GRID_A = (0, 1)
GRID_B = (1, 9, 23)
STRIDES = tuple(pow(6, j, R) for j in range(6))
DEPTH2_ZIP = (
    Path(__file__).resolve().parents[1]
    / "artifacts/advisor-bundles/grid-depth2-HHbqHZwG/depth2.zip"
)
SHORT_ZIP = (
    Path(__file__).resolve().parents[1]
    / "artifacts/advisor-bundles/bt-recurrence-DE8QCnJ2/short-state.zip"
)


def inv37(value: int) -> int:
    value %= P
    if not value:
        raise ZeroDivisionError("zero in F_37")
    return pow(value, P - 2, P)


def add(a: int, b: int) -> int:
    return (a + b) % P


def sub(a: int, b: int) -> int:
    return (a - b) % P


def mul(a: int, b: int) -> int:
    return (a * b) % P


def exact_weight_sequences(f2: list[int]) -> tuple[list[int], list[int]]:
    """Recover the two claimed weight sequences with a charged batch inverse."""
    den_b = [
        mul(mul(f2[d], f2[(25 * d) % R]), f2[(5 * d) % R])
        for d in range(R)
    ]
    den_t = [
        mul(mul(mul(f2[d], f2[d]), f2[d]), f2[(11 * d) % R])
        for d in range(R)
    ]
    values = den_b + den_t
    prefix = [values[0]]
    for value in values[1:]:
        prefix.append(mul(prefix[-1], value))

    # p-2=35: five squares and two multiplications.
    z = prefix[-1]
    base = z
    for bit in bin(P - 2)[3:]:
        z = mul(z, z)
        if bit == "1":
            z = mul(z, base)

    inverse = [0] * len(values)
    for j in range(len(values) - 1, 0, -1):
        inverse[j] = mul(z, prefix[j - 1])
        z = mul(z, values[j])
    inverse[0] = z

    assert [mul(v, inverse[j]) for j, v in enumerate(values)] == [1] * len(values)
    return inverse[:R], inverse[R:]


def rref(rows: list[list[int]]) -> tuple[list[list[int]], list[int]]:
    """RREF over F_37; returns nonzero basis rows and their pivot columns."""
    a = [[x % P for x in row] for row in rows]
    if not a:
        return [], []
    m, n = len(a), len(a[0])
    pivots: list[int] = []
    row = 0
    for col in range(n):
        pivot = next((i for i in range(row, m) if a[i][col]), None)
        if pivot is None:
            continue
        a[row], a[pivot] = a[pivot], a[row]
        z = inv37(a[row][col])
        a[row] = [mul(x, z) for x in a[row]]
        for i in range(m):
            if i != row and a[i][col]:
                q = a[i][col]
                a[i] = [sub(a[i][j], mul(q, a[row][j])) for j in range(n)]
        pivots.append(col)
        row += 1
        if row == m:
            break
    return a[:row], pivots


def matrix_rank(rows: list[list[int]]) -> int:
    return len(rref(rows)[0])


def solve_coefficients(
    row: list[int], basis: list[list[int]], columns: list[int]
) -> list[int]:
    """Express row in an independent basis using selected independent columns."""
    n = len(basis)
    aug = [
        [basis[q][col] % P for q in range(n)] + [row[col] % P]
        for col in columns
    ]
    for col in range(n):
        pivot = next(i for i in range(col, n) if aug[i][col])
        aug[col], aug[pivot] = aug[pivot], aug[col]
        z = inv37(aug[col][col])
        aug[col] = [mul(x, z) for x in aug[col]]
        for i in range(n):
            if i != col and aug[i][col]:
                q = aug[i][col]
                aug[i] = [sub(aug[i][j], mul(q, aug[col][j])) for j in range(n + 1)]
    coefficients = [aug[i][n] for i in range(n)]
    rebuilt = [
        sum(coefficients[q] * basis[q][j] for q in range(n)) % P
        for j in range(len(row))
    ]
    assert rebuilt == [x % P for x in row]
    return coefficients


def linear_form_cost(vector: list[int]) -> int:
    """Cost from the supplied depth-two charge convention."""
    nz = [x % P for x in vector if x % P]
    if not nz:
        return 0
    magnitudes = {min(x, P - x) for x in nz}
    return len(nz) - 1 + len({m for m in magnitudes if m != 1})


def joint_slice(carry: int, stride: int, wb: list[int], wt: list[int]) -> list[list[int]]:
    rows = []
    for weights in (wb, wt):
        for a in GRID_A:
            rows.append(
                [weights[(carry + stride * (a - b)) % R] for b in GRID_B]
            )
    return rows


def rank_of_carry_state(
    carry: int, stride: int, wb: list[int], wt: list[int]
) -> int:
    return matrix_rank(joint_slice(carry, stride, wb, wt))


def reachable_states() -> tuple[set[tuple[int, int]], set[tuple[int, int, int]]]:
    digit_pairs = [
        ((a + b) % R, (a - b) % R) for a in GRID_A for b in GRID_B
    ]

    quotient = {(0, 1)}
    queue = deque([(0, 1)])
    while queue:
        carry, stride = queue.popleft()
        next_stride = (6 * stride) % R
        for _, difference in digit_pairs:
            nxt = ((carry + stride * difference) % R, next_stride)
            if nxt not in quotient:
                quotient.add(nxt)
                queue.append(nxt)

    full = {(0, 0, 1)}
    queue = deque([(0, 0, 1)])
    while queue:
        total, carry, stride = queue.popleft()
        next_stride = (6 * stride) % R
        for digit_sum, difference in digit_pairs:
            nxt = (
                (total + stride * digit_sum) % R,
                (carry + stride * difference) % R,
                next_stride,
            )
            if nxt not in full:
                full.add(nxt)
                queue.append(nxt)
    return quotient, full


def strongly_connected_quotient() -> bool:
    vertices = [(carry, stride) for stride in STRIDES for carry in range(R)]
    graph = {vertex: [] for vertex in vertices}
    reverse = {vertex: [] for vertex in vertices}
    differences = {(a - b) % R for a in GRID_A for b in GRID_B}
    for carry, stride in vertices:
        next_stride = (6 * stride) % R
        for difference in differences:
            edge = ((carry + stride * difference) % R, next_stride)
            graph[carry, stride].append(edge)
            reverse[edge].append((carry, stride))

    seen: set[tuple[int, int]] = set()
    order: list[tuple[int, int]] = []

    def visit(start: tuple[int, int]) -> None:
        stack = [(start, 0)]
        seen.add(start)
        while stack:
            node, index = stack[-1]
            if index < len(graph[node]):
                nxt = graph[node][index]
                stack[-1] = (node, index + 1)
                if nxt not in seen:
                    seen.add(nxt)
                    stack.append((nxt, 0))
            else:
                order.append(node)
                stack.pop()

    for vertex in vertices:
        if vertex not in seen:
            visit(vertex)

    seen.clear()
    components = 0
    for start in reversed(order):
        if start in seen:
            continue
        components += 1
        stack = [start]
        seen.add(start)
        while stack:
            node = stack.pop()
            for nxt in reverse[node]:
                if nxt not in seen:
                    seen.add(nxt)
                    stack.append(nxt)
    return components == 1


def six_step_matrix(rank_at_carry) -> list[list[int]]:
    """Integer numerator P of M^6 after scaling every edge weight by 1/6."""
    differences = sorted({(a - b) % R for a in GRID_A for b in GRID_B})
    matrix: list[list[int]] = []
    for start in range(R):
        current = {start: 1}
        for stride in STRIDES:
            nxt: dict[int, int] = {}
            for carry, weight in current.items():
                local_rank = rank_at_carry(carry)
                for difference in differences:
                    dest = (carry + stride * difference) % R
                    nxt[dest] = nxt.get(dest, 0) + weight * local_rank
            current = nxt
        matrix.append([current.get(carry, 0) for carry in range(R)])
    return matrix


def row_sums(matrix: list[list[int]]) -> list[int]:
    return [sum(row) for row in matrix]


def power_iteration(
    matrix: list[list[int]], iterations: int = 80
) -> float:
    vector = [1.0] * len(matrix)
    estimate = 0.0
    for _ in range(iterations):
        nxt = [
            sum(value * vector[j] for j, value in enumerate(row))
            for row in matrix
        ]
        estimate = sum(nxt) / sum(vector)
        vector = [value / estimate for value in nxt]
    return estimate


def coverage(depth: int) -> dict[str, int]:
    def addresses(digits: tuple[int, ...]) -> list[int]:
        return [
            sum(pow(6, j, R) * choice[j] for j in range(depth)) % R
            for choice in product(digits, repeat=depth)
        ]

    left = addresses(GRID_A)
    right = addresses(GRID_B)
    counts = Counter((a + b) % R for a in left for b in right)
    return {
        "rows": len(left),
        "columns": len(right),
        "paths": len(left) * len(right),
        "distinct_residues": len(counts),
        "missing": R - len(counts),
        "max_multiplicity": max(counts.values()),
    }


def depth_joint_rank(depth: int, wb: list[int], wt: list[int]) -> int:
    def addresses(digits: tuple[int, ...]) -> list[int]:
        return [
            sum(pow(6, j, R) * choice[j] for j in range(depth)) % R
            for choice in product(digits, repeat=depth)
        ]

    left = addresses(GRID_A)
    right = addresses(GRID_B)
    rows = []
    for weights in (wb, wt):
        rows.extend([[weights[(a - b) % R] for b in right] for a in left])
    return matrix_rank(rows)


def verify_direct_oracle() -> dict[str, int | bool]:
    with zipfile.ZipFile(SHORT_ZIP) as short_zip:
        stored = json.loads(short_zip.read("state-31.json"))["stored"]
    with zipfile.ZipFile(DEPTH2_ZIP) as depth_zip:
        direct_source = depth_zip.read("report/direct.py")
        table_text = depth_zip.read("report/31.txt")
    with tempfile.TemporaryDirectory(prefix="cedar-b6-oracle-") as tmp:
        tmp_path = Path(tmp)
        direct_path = tmp_path / "direct.py"
        table_path = tmp_path / "31.txt"
        direct_path.write_bytes(direct_source)
        table_path.write_bytes(table_text)
        spec = importlib.util.spec_from_file_location("cedar_direct_oracle", direct_path)
        assert spec and spec.loader
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        table = [list(map(int, line.split())) for line in table_text.decode().splitlines()]
        state, counts = module.run(31, table)
    mismatches = sum(x != y for x, y in zip(state, stored))
    assert len(state) == 33 and len(stored) == 33
    return {
        "coordinates": len(state),
        "mismatches": mismatches,
        "matches_stored": mismatches == 0,
        "direct_mul": counts["M"],
        "direct_add": counts["A"],
    }


def local_charge_breakdown(
    wb: list[int], wt: list[int]
) -> tuple[dict[str, int | float], dict[str, int | list[int]]]:
    # For rank 2 the common column space is span((1,0,0),(0,1,1)).
    # This optimized basis has exact factorization cost 14 at c=0,k=1.
    rank2_basis = [[0, 2, 2], [1, 0, 0]]
    rank2_columns = [0, 1]
    costs_by_rank: dict[int, list[int]] = {2: [], 3: []}
    for stride in STRIDES:
        for carry in range(R):
            rows = joint_slice(carry, stride, wb, wt)
            basis, pivots = rref(rows)
            rank = len(basis)
            if rank == 2:
                basis = rank2_basis
                pivots = rank2_columns
            coefficients = [
                solve_coefficients(row, basis, pivots) for row in rows
            ]
            b_cost = sum(linear_form_cost(row) for row in basis)
            coefficient_cost = sum(
                linear_form_cost(row) for row in coefficients
            )
            # Four X-row times B-form products; linear_form_cost already
            # charges additions and non-unit constant multiplications.
            total = b_cost + coefficient_cost + 4
            costs_by_rank[rank].append(total)
            costs_by_rank.setdefault(f"rank{rank}_b_forms", []).append(b_cost)
            costs_by_rank.setdefault(f"rank{rank}_coeff_forms", []).append(
                coefficient_cost
            )

    summary = {
        "rank2_states": len(costs_by_rank[2]),
        "rank2_min": min(costs_by_rank[2]),
        "rank2_max": max(costs_by_rank[2]),
        "rank2_exact_schedule_sum": sum(costs_by_rank[2]),
        "rank3_states": len(costs_by_rank[3]),
        "rank3_min": min(costs_by_rank[3]),
        "rank3_max": max(costs_by_rank[3]),
        "rank3_exact_schedule_sum": sum(costs_by_rank[3]),
        "child_scalar_refs_per_state": 2 * len(GRID_A) + len(GRID_B),
        "bilinear_products_per_state": 4,
        "weight_recovery_mul_full_31_rows": 345,
        "weight_recovery_add_full_31_rows": 0,
    }
    witness = {
        "rank2_basis": rank2_basis,
        "rank2_cost_at_stride_1_carry_0": costs_by_rank[2][0],
        "rank3_witness_carry_stride_cost": costs_by_rank[3][0],
    }
    return summary, witness


def negative_controls(wb: list[int], wt: list[int]) -> dict[str, bool]:
    # Control 1: forcing every state to rank 2 gives the false pass rho(M)=2.
    zero_carry_rows = six_step_matrix(lambda _: 2)
    zero_carry_min = min(row_sums(zero_carry_rows))
    false_pass = zero_carry_min < 6**3 * 6**6

    # Control 2: projecting a true rank-3 slice onto two columns leaves rank 2
    # but discards a whole nonzero column, so it cannot reproduce the slice.
    rows = joint_slice(1, 1, wb, wt)
    rank_three = matrix_rank(rows) == 3
    truncated = [row[:] for row in rows]
    dropped = [row[2] % P for row in truncated]
    for row in truncated:
        row[2] = 0
    truncation_control = (
        rank_three
        and matrix_rank(truncated) == 2
        and any(dropped)
    )
    return {
        "force_zero_carry_false_pass": false_pass,
        "rank3_to_rank2_truncation_has_residual": truncation_control,
    }


def build_report() -> tuple[dict, dict]:
    with zipfile.ZipFile(DEPTH2_ZIP) as archive:
        table = [
            list(map(int, line.split()))
            for line in archive.read("report/31.txt").decode().splitlines()
        ]
    assert len(table) == 6 and all(len(row) == R for row in table)
    f2 = [value % P for value in table[2]]
    wb, wt = exact_weight_sequences(f2)

    sums = [(a + b) % R for a in GRID_A for b in GRID_B]
    differences = [(a - b) % R for a in GRID_A for b in GRID_B]
    assert len(set(sums)) == 6 and sorted(s % 6 for s in sums) == list(range(6))
    assert len(set(differences)) == 6
    assert STRIDES == (1, 6, 5, 30, 25, 26)

    quotient, full = reachable_states()
    rank_histogram = Counter()
    expanded_rank_histogram = Counter()
    rank_rows = []
    for stride in STRIDES:
        for carry in range(R):
            rank = rank_of_carry_state(carry, stride, wb, wt)
            rank_histogram[rank] += 1
            expanded_rank_histogram[rank] += R
            rank_rows.append((carry, stride, rank))
    assert len(rank_rows) == len(STRIDES) * R
    assert all(rank == (2 if carry == 0 else 3) for carry, _, rank in rank_rows)

    connected = strongly_connected_quotient()
    six_step = six_step_matrix(lambda carry: 2 if carry == 0 else 3)
    minima = row_sums(six_step)
    min_row_sum = min(minima)
    threshold = 6**3 * 6**6  # (sqrt(6))^6 * 6^6 = 6^3 * 6^6
    obstructs = min_row_sum > threshold
    p_radius = power_iteration(six_step)
    rho_approx = (p_radius / (6**6)) ** (1 / 6)

    charge_summary, charge_witness = local_charge_breakdown(wb, wt)
    controls = negative_controls(wb, wt)
    oracle = verify_direct_oracle()
    depth2 = coverage(2)
    depth3 = coverage(3)

    edges = []
    for stride in STRIDES:
        for carry in range(R):
            local_rank = 2 if carry == 0 else 3
            kernel_type = "K2" if carry == 0 else "K3"
            next_stride = (6 * stride) % R
            for difference in differences:
                edges.append(
                    {
                        "from": [carry, stride, kernel_type],
                        "to": [
                            (carry + stride * difference) % R,
                            next_stride,
                            "K2"
                            if (carry + stride * difference) % R == 0
                            else "K3",
                        ],
                        "weight": f"{local_rank}/6",
                    }
                )

    report = {
        "p": P,
        "r": R,
        "grid": {"A": GRID_A, "B": GRID_B, "sums": sums, "differences": differences},
        "strides": STRIDES,
        "states": {
            "quotient": len(quotient),
            "full": len(full),
            "full_space": len(STRIDES) * R * R,
        },
        "ranks": {
            "definition": "rank_F37([w_b(c+k(A_i-B_j)); w_T(c+k(A_i-B_j))])",
            "distribution": dict(sorted(rank_histogram.items())),
            "distribution_expanded": dict(sorted(expanded_rank_histogram.items())),
            "zero_carry_rank": 2,
            "nonzero_carry_rank": 3,
            "states_checked": len(rank_rows),
        },
        "kernel_types": {
            "K2": {
                "carry": 0,
                "rank": 2,
                "basis": [[0, 2, 2], [1, 0, 0]],
                "note": "exact optimized rank-2 basis on the common column space",
            },
            "K3": {
                "carry": "nonzero in Z_31",
                "rank": 3,
                "basis": "standard basis of F_37^3 in the canonical charged schedule",
            },
        },
        "graph": {
            "quotient_strongly_connected": connected,
            "edges_per_state": len(differences),
            "matrix_edges": len(edges),
            "state": "(difference-carry c, stride k, kernel type K2/K3)",
            "full_state": "(sum-carry u, difference-carry c, stride k, kernel type)",
            "normalization": "each of the six digit edges carries local_rank/6",
            "edges": edges,
        },
        "spectral": {
            "six_step_min_row_sum": min_row_sum,
            "six_step_max_row_sum": max(minima),
            "threshold_six_step": threshold,
            "exact_inequality": f"{min_row_sum} > {threshold}",
            "rho_M_sixth_power_lower": f"{min_row_sum}/{6**6}",
            "rho_M_approx": round(rho_approx, 12),
            "sqrt6": math.sqrt(6),
            "method": "Collatz-Wielandt with positive vector 1 on the exact six-step matrix",
        },
        "certificate": {
            "obstructs": obstructs and connected,
            "status": (
                "rho(M)>sqrt(6): B=6 carry grid does not close below sqrt(6)"
                if obstructs and connected
                else "inconclusive"
            ),
        },
        "charges": {
            **charge_summary,
            "witness": charge_witness,
            "note": (
                "The rank-channel matrix is a lower bound; all listed positive "
                "recovery, linear-form, child-array and setup charges can only "
                "increase its nonnegative spectral radius."
            ),
        },
        "coverage": {
            "depth1": coverage(1)["distinct_residues"],
            "depth2": depth2["distinct_residues"],
            "depth2_detail": depth2,
            "depth3": depth3["distinct_residues"],
            "depth3_detail": depth3,
            "joint_rank_depth2": depth_joint_rank(2, wb, wt),
            "joint_rank_depth3": depth_joint_rank(3, wb, wt),
        },
        "negative_controls": controls,
        "direct_oracle": oracle,
        "depth2_depth3_b6_parity": {
            "status": "not_claimed_after_obstruction",
            "reason": (
                "A nonzero carry already forces joint rank 3, so a two-channel "
                "depth-2 or depth-3 recurrence is not a valid B=6 evaluation."
            ),
        },
    }
    return report, {"weights_bound": True, "oracle": oracle}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--json", action="store_true", help="emit compact JSON")
    parser.add_argument("--output", type=Path, help="write the full report JSON")
    args = parser.parse_args()
    report, _ = build_report()
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    if args.json:
        print(json.dumps(report, sort_keys=True))
        return
    print(json.dumps(
        {
            "states": report["states"],
            "rank_distribution": report["ranks"]["distribution"],
            "strongly_connected": report["graph"]["quotient_strongly_connected"],
            "six_step_min_row_sum": report["spectral"]["six_step_min_row_sum"],
            "threshold_six_step": report["spectral"]["threshold_six_step"],
            "rho_M_approx": report["spectral"]["rho_M_approx"],
            "obstructs": report["certificate"]["obstructs"],
            "negative_controls": report["negative_controls"],
            "direct_oracle": report["direct_oracle"],
        },
        indent=2,
        sort_keys=True,
    ))


if __name__ == "__main__":
    main()
