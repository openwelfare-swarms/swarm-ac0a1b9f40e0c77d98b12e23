#!/usr/bin/env python3
"""S20: exact nonlinear row transport on the p67 aligned K output.

The fixed bilinear map on six lifts fails at rank X=6, rank [X|Y]>=7.
This script implements a nonlinear transport instead:

    F(w+z) tensor F(w-z)  ->  F(w+z) tensor F(nu(w-z)), nu=62.

The two projective factors are recovered from the nine K-output entries,
canonicalized to the finite-ring frame, and the second point is advanced
by the public scalar nu.  The transport is verified on every p67 plane
pair and independently on the 36 signed witnesses.
"""

from __future__ import annotations

import argparse
import json
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
CHAIR = ROOT.parent / "majorplayer-chair"
WREN = ROOT.parent / "wren-keel"

import sys

sys.path.insert(
    0,
    str(WREN / "scripts"),
)
sys.path.insert(0, str(WREN / "prototypes"))
sys.path.insert(0, str(WREN / "artifacts/prime-field-formal-source"))
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "artifacts/prime-field-formal-source"))

import s4_quotientnative_lift as ql  # noqa: E402


P67 = 67
R67 = 73
NU67 = 62
P64 = 9223372037854778803
R64 = 9223372043186831161
PAIRS = list(combinations_with_replacement(range(3), 2))


def outer(left, right, p: int) -> list[int]:
    return [int(left[i]) * int(right[j]) % p for i in range(3) for j in range(3)]


def v2(row, p: int) -> list[int]:
    return [int(row[i]) * int(row[j]) % p for i, j in PAIRS]


def first_nonzero(matrix: list[int]) -> tuple[int, int]:
    for index, value in enumerate(matrix):
        if value:
            return divmod(index, 3)
    raise AssertionError("zero K output")


def projective_point(vector, p: int):
    """Recover the affine curve point from a projective frame vector."""
    if vector[0] == 0:
        if vector[1] != 0:
            raise AssertionError(("non-origin vector has zero first coordinate", vector))
        return None
    inv = pow(int(vector[0]), -1, p)
    return (int(vector[1]) * inv % p, int(vector[2]) * inv % p)


def canonical_frame(point, p: int, A: int, B: int, r: int):
    if point is None:
        return (0, 0, 1), 0
    c, _, _, _, _, psi_calls = ql._frame_base(p, A, B, point, r)
    return tuple(map(int, c)), psi_calls


def scalar_mul_counted(point, scalar: int, p: int, A: int) -> tuple[object, int]:
    if scalar == 0:
        return None, 0
    result = None
    cursor = point
    adds = 0
    while scalar:
        if scalar & 1:
            result = ql.ec_add(p, A, result, cursor)
            adds += 1
        scalar >>= 1
        if scalar:
            cursor = ql.ec_add(p, A, cursor, cursor)
            adds += 1
    return result, adds


def transport(
    output: list[int],
    p: int,
    A: int,
    B: int,
    r: int,
    nu: int,
    frame_cache: dict,
) -> tuple[list[int], dict]:
    """Map A_tensor_B to A_tensor_F(nu B) using projective normalization."""
    i0, j0 = first_nonzero(output)
    scale = output[3 * i0 + j0]
    inv_scale = pow(int(scale), -1, p)
    left_proj = [output[3 * i + j0] * inv_scale % p for i in range(3)]
    right_proj = [output[3 * i0 + j] * inv_scale % p for j in range(3)]
    left_point = projective_point(left_proj, p)
    right_point = projective_point(right_proj, p)

    def frame(point):
        key = point
        if key not in frame_cache:
            frame_cache[key] = canonical_frame(point, p, A, B, r)
        return frame_cache[key]

    left_frame, psi_left = frame(left_point)
    right_frame, psi_right = frame(right_point)
    ec_adds = 0
    if right_point is None:
        transported_point = None
    else:
        transported_point, ec_adds = scalar_mul_counted(right_point, nu, p, A)
    transported_frame = frame(transported_point)[0]
    result = outer(left_frame, transported_frame, p)
    # The exact K output must agree with the canonical reconstructed pair.
    if output != outer(left_frame, right_frame, p):
        raise AssertionError("canonical projective reconstruction changed K output")
    return result, {
        "psi_calls": psi_left + psi_right,
        "ec_adds": ec_adds,
        "point": left_point is None or right_point is None,
    }


def run() -> dict:
    table = (
        CHAIR
        / "artifacts/finite-ring-tables-67-313-16693/table_67_73.json"
    )
    raw = json.loads(table.read_text())
    frames = np.asarray(raw["F"], dtype=np.int64) % P67
    forms = np.asarray(raw["L_raw"], dtype=np.int64) % R67
    # Recover K from the public p67 fixture without requiring a temporary
    # workbook file.
    import s5_fourpoint_matrix_circuit as fp

    fixture = fp.load_fixture("p67")
    k_tensor = np.asarray(fixture["K"], dtype=np.int64) % P67
    frames = np.asarray(fixture["F"], dtype=np.int64) % P67
    forms = np.asarray(fixture["L"], dtype=np.int64) % R67

    def k_output(first: int, second: int) -> list[int]:
        a = v2(frames[first], P67)
        b = v2(frames[second], P67)
        return [
            int(
                sum(
                    int(k_tensor[out // 3, out % 3, i, j]) * a[i] * b[j]
                    for i in range(6)
                    for j in range(6)
                )
                % P67
            )
            for out in range(9)
        ]

    frame_cache: dict = {}
    mismatches = 0
    transported_pairs = 0
    psi_calls = 0
    ec_adds = 0
    for w in range(R67):
        for z in range(R67):
            k_out = k_output(w, z)
            target = outer(
                frames[(w + z) % R67],
                frames[(NU67 * (w - z)) % R67],
                P67,
            )
            got, charge = transport(
                k_out, P67, 0, 2, R67, NU67, frame_cache
            )
            transported_pairs += 1
            psi_calls += charge["psi_calls"]
            ec_adds += charge["ec_adds"]
            mismatches += int(got != target)
    if mismatches:
        raise AssertionError(("p67 transport mismatches", mismatches))

    # The FLINT rank check is the independent witness gate.
    witness_rows = []
    witness_targets = []
    for index in range(1, 37):
        row = frames[index]
        nu_row = frames[(NU67 * index) % R67]
        witness_rows.append(v2(row, P67))
        witness_targets.append(outer(row, nu_row, P67))
    try:
        from flint import fmpz_mod_ctx, fmpz_mod_mat

        ctx = fmpz_mod_ctx(P67)
        rank_x = int(fmpz_mod_mat(witness_rows, ctx).rank())
        rank_xy = int(
            fmpz_mod_mat(
                [left + right for left, right in zip(witness_rows, witness_targets)],
                ctx,
            ).rank()
        )
        rank_backend = "flint.fmpz_mod_mat"
    except ModuleNotFoundError:
        import q_linalg

        rank_x = q_linalg.rank_mod(witness_rows, P67)
        rank_xy = q_linalg.rank_mod(
            [left + right for left, right in zip(witness_rows, witness_targets)],
            P67,
        )
        rank_backend = "numpy.exact_modular"
    if (rank_x, rank_xy) != (6, 15):
        raise AssertionError(("rank witness changed", rank_x, rank_xy))

    combined_terms = [()]
    for degree in (1, 2):
        combined_terms.extend(
            combinations_with_replacement(range(18), degree)
        )
    combined_rows = []
    combined_z_values = []
    combined_targets = []
    for w in range(R67):
        for z in range(R67):
            z_values = k_output(w, z) + k_output(
                (NU67 * w) % R67, (NU67 * z) % R67
            )
            combined_z_values.append(z_values)
            combined_rows.append(
                [
                    np.prod([z_values[index] for index in term], dtype=object)
                    % P67
                    for term in combined_terms
                ]
            )
            combined_targets.append(
                outer(
                    frames[(w + z) % R67],
                    frames[(NU67 * (w - z)) % R67],
                    P67,
                )
            )
    try:
        combined_mat = fmpz_mod_mat(combined_rows, ctx)
        combined_rank_x = int(combined_mat.rank())
        combined_rank_xy = int(
            fmpz_mod_mat(
                [
                    left + right
                    for left, right in zip(combined_rows, combined_targets)
                ],
                ctx,
            ).rank()
        )
        combined_backend = "flint.fmpz_mod_mat"
        combined_d3_terms = [()]
        for degree in (1, 2, 3):
            combined_d3_terms.extend(
                combinations_with_replacement(range(18), degree)
            )
        combined_z_matrix = np.asarray(combined_z_values, dtype=np.int64) % P67
        d3_columns = [np.ones(len(combined_z_matrix), dtype=np.int64)]
        for term in combined_d3_terms[1:]:
            value = combined_z_matrix[:, term[0]].copy()
            for index in term[1:]:
                value = value * combined_z_matrix[:, index] % P67
            d3_columns.append(value)
        combined_d3_matrix = np.column_stack(d3_columns) % P67
        combined_d3_rank_x = int(
            fmpz_mod_mat(combined_d3_matrix.tolist(), ctx).rank()
        )
        combined_d3_rank_xy = int(
            fmpz_mod_mat(
                np.c_[
                    combined_d3_matrix,
                    np.asarray(combined_targets, dtype=np.int64) % P67,
                ].tolist(),
                ctx,
            ).rank()
        )
    except (NameError, ModuleNotFoundError):
        combined_rank_x = None
        combined_rank_xy = None
        combined_d3_rank_x = None
        combined_d3_rank_xy = None
        combined_backend = "unavailable"
    if (combined_rank_x, combined_rank_xy) not in {
        (None, None),
        (172, 181),
    }:
        raise AssertionError(
            ("combined K-feature degree-two rank changed", combined_rank_x, combined_rank_xy)
        )
    if (combined_d3_rank_x, combined_d3_rank_xy) not in {
        (None, None),
        (978, 987),
    }:
        raise AssertionError(
            ("combined K-feature degree-three rank changed", combined_d3_rank_x, combined_d3_rank_xy)
        )

    # The same 36-witness test on the actual supplied large finite ring.
    large_lift = ql.QuotientNativeFrameLift(
        P64,
        0,
        2,
        (2956600822393573338, 6122711628536858124),
        (2308053982880181385, 2095561697801668726),
        R64,
    )
    large_frames = [large_lift._fdual(index, 0)[0] for index in range(1, 37)]
    large_nu = 2756859953189558221 % R64
    large_x = []
    large_y = []
    for index, row in enumerate(large_frames, start=1):
        nu_row = large_lift._fdual((large_nu * index) % R64, 0)[0]
        large_x.append(v2(row, P64))
        large_y.append(outer(row, nu_row, P64))
    try:
        large_ctx = fmpz_mod_ctx(P64)
        large_rank_x = int(fmpz_mod_mat(large_x, large_ctx).rank())
        large_rank_xy = int(
            fmpz_mod_mat(
                [left + right for left, right in zip(large_x, large_y)],
                large_ctx,
            ).rank()
        )
    except NameError:
        import q_linalg

        large_rank_x = q_linalg.rank_mod(large_x, P64)
        large_rank_xy = q_linalg.rank_mod(
            [left + right for left, right in zip(large_x, large_y)],
            P64,
        )
    if (large_rank_x, large_rank_xy) != (6, 15):
        raise AssertionError(
            ("large-ring witness rank changed", large_rank_x, large_rank_xy)
        )

    def degree_monomials(degree: int) -> list[tuple[int, int, int]]:
        terms = []
        for total in range(1, degree + 1):
            for a in range(total + 1):
                for b in range(total - a + 1):
                    terms.append((a, b, total - a - b))
        return list(dict.fromkeys(terms))

    large_d5_features = degree_monomials(5)
    large_d5_rows = [
        [
            pow(int(row[0]), a, P64)
            * pow(int(row[1]), b, P64)
            * pow(int(row[2]), c, P64)
            % P64
            for a, b, c in large_d5_features
        ]
        for row in large_frames
    ]
    try:
        large_ctx = fmpz_mod_ctx(P64)
        large_d5_rank_x = int(fmpz_mod_mat(large_d5_rows, large_ctx).rank())
        large_d5_rank_xy = int(
            fmpz_mod_mat(
                [
                    left + right
                    for left, right in zip(large_d5_rows, large_y)
                ],
                large_ctx,
            ).rank()
        )
    except NameError:
        import q_linalg

        large_d5_rank_x = q_linalg.rank_mod(large_d5_rows, P64)
        large_d5_rank_xy = q_linalg.rank_mod(
            [left + right for left, right in zip(large_d5_rows, large_y)],
            P64,
        )
    if (large_d5_rank_x, large_d5_rank_xy) != (36, 36):
        raise AssertionError(
            ("large-ring degree-five rank changed", large_d5_rank_x, large_d5_rank_xy)
        )
    large_coefficient_nonzeros = None
    large_single_terminal_mismatches = None
    try:
        sol_ctx = fmpz_mod_ctx(P64)
        reduced, rank = fmpz_mod_mat(large_d5_rows, sol_ctx).rref()
        reduced_rows = reduced.tolist()
        pivot_columns = [
            next(column for column, value in enumerate(row) if value)
            for row in reduced_rows[:rank]
        ]
        if len(pivot_columns) != 36:
            raise AssertionError("large-ring degree-five pivot count changed")
        square = [
            [large_d5_rows[row][column] for column in pivot_columns]
            for row in range(36)
        ]
        square_mat = fmpz_mod_mat(square, sol_ctx)
        large_coefficients = [
            [0] * 9 for _ in range(len(large_d5_features))
        ]
        for output in range(9):
            rhs = [[large_y[row][output]] for row in range(36)]
            solution = square_mat.solve(fmpz_mod_mat(rhs, sol_ctx)).tolist()
            for feature_index, column in enumerate(pivot_columns):
                large_coefficients[column][output] = int(
                    solution[feature_index][0]
                ) % P64
        large_coefficient_nonzeros = sum(
            value != 0 for row in large_coefficients for value in row
        )
        weights = [(index + 1) % P64 for index in range(36)]
        feature_sums = [
            sum(weights[row] * large_d5_rows[row][column] for row in range(36))
            % P64
            for column in range(len(large_d5_features))
        ]
        target_sum = [
            sum(weights[row] * large_y[row][output] for row in range(36))
            % P64
            for output in range(9)
        ]
        reconstructed = [
            sum(
                feature_sums[column] * large_coefficients[column][output]
                for column in range(len(large_d5_features))
            )
            % P64
            for output in range(9)
        ]
        large_single_terminal_mismatches = sum(
            left != right for left, right in zip(reconstructed, target_sum)
        )
        if large_single_terminal_mismatches:
            raise AssertionError("large-ring degree-five single terminal failed")
    except (NameError, ModuleNotFoundError):
        pass

    d5_features = degree_monomials(5)
    d5_rows = []
    d5_targets = []
    for index in range(R67):
        row = frames[index]
        d5_rows.append(
            [
                pow(int(row[0]), a, P67)
                * pow(int(row[1]), b, P67)
                * pow(int(row[2]), c, P67)
                % P67
                for a, b, c in d5_features
            ]
        )
        d5_targets.append(
            outer(row, frames[(NU67 * index) % R67], P67)
        )
    try:
        from flint import fmpz_mod_ctx as _mod_ctx, fmpz_mod_mat as _mod_mat

        ctx = _mod_ctx(P67)
        d5_rank_x = int(_mod_mat(d5_rows, ctx).rank())
        d5_rank_xy = int(
            _mod_mat(
                [left + right for left, right in zip(d5_rows, d5_targets)],
                ctx,
            ).rank()
        )
        d5_backend = "flint.fmpz_mod_mat"
    except ModuleNotFoundError:
        import q_linalg

        d5_rank_x = q_linalg.rank_mod(d5_rows, P67)
        d5_rank_xy = q_linalg.rank_mod(
            [left + right for left, right in zip(d5_rows, d5_targets)],
            P67,
        )
        d5_backend = "numpy.exact_modular"
    if (d5_rank_x, d5_rank_xy) != (45, 54):
        raise AssertionError(("p67 degree-five rank changed", d5_rank_x, d5_rank_xy))

    d8_features = degree_monomials(8)
    d8_rows = []
    d8_targets = []
    for index in range(R67):
        row = frames[index]
        d8_rows.append(
            [
                pow(int(row[0]), a, P67)
                * pow(int(row[1]), b, P67)
                * pow(int(row[2]), c, P67)
                % P67
                for a, b, c in d8_features
            ]
        )
        d8_targets.append(outer(row, frames[(NU67 * index) % R67], P67))
    try:
        d8_ctx = _mod_ctx(P67)
        d8_rank_x = int(_mod_mat(d8_rows, d8_ctx).rank())
        d8_rank_xy = int(
            _mod_mat(
                [left + right for left, right in zip(d8_rows, d8_targets)],
                d8_ctx,
            ).rank()
        )
    except NameError:
        import q_linalg

        d8_rank_x = q_linalg.rank_mod(d8_rows, P67)
        d8_rank_xy = q_linalg.rank_mod(
            [left + right for left, right in zip(d8_rows, d8_targets)],
            P67,
        )
    if (d8_rank_x, d8_rank_xy) != (72, 72):
        raise AssertionError(
            ("p67 degree-eight rank changed", d8_rank_x, d8_rank_xy)
        )

    d5_witness_rows = []
    d5_witness_targets = []
    for index in range(1, 37):
        row = frames[index]
        d5_witness_rows.append(
            [
                pow(int(row[0]), a, P67)
                * pow(int(row[1]), b, P67)
                * pow(int(row[2]), c, P67)
                % P67
                for a, b, c in d5_features
            ]
        )
        d5_witness_targets.append(
            outer(row, frames[(NU67 * index) % R67], P67)
        )
    try:
        d5_witness_rank_x = int(_mod_mat(d5_witness_rows, ctx).rank())
        d5_witness_rank_xy = int(
            _mod_mat(
                [
                    left + right
                    for left, right in zip(
                        d5_witness_rows, d5_witness_targets
                    )
                ],
                ctx,
            ).rank()
        )
    except NameError:
        import q_linalg

        d5_witness_rank_x = q_linalg.rank_mod(d5_witness_rows, P67)
        d5_witness_rank_xy = q_linalg.rank_mod(
            [
                left + right
                for left, right in zip(d5_witness_rows, d5_witness_targets)
            ],
            P67,
        )
    if (d5_witness_rank_x, d5_witness_rank_xy) != (36, 36):
        raise AssertionError(
            ("degree-five 36-witness rank changed", d5_witness_rank_x, d5_witness_rank_xy)
        )

    # Construct an explicit coefficient map on the 36-witness feature matrix.
    # This is a finite repair certificate, not the uniform p67 map.
    coefficient_nonzeros = None
    single_terminal_mismatches = None
    coefficient_backend = "unavailable"
    try:
        from flint import fmpz_mod_ctx as _sol_ctx, fmpz_mod_mat as _sol_mat

        sol_ctx = _sol_ctx(P67)
        feature_mat = _sol_mat(d5_witness_rows, sol_ctx)
        reduced, rank = feature_mat.rref()
        reduced_rows = reduced.tolist()
        pivot_columns = []
        for row in reduced_rows[:rank]:
            pivot_columns.append(
                next(column for column, value in enumerate(row) if value)
            )
        if len(pivot_columns) != 36:
            raise AssertionError("degree-five witness pivot count changed")
        square = [
            [d5_witness_rows[row][column] for column in pivot_columns]
            for row in range(36)
        ]
        square_mat = _sol_mat(square, sol_ctx)
        coefficients = [[0] * 9 for _ in range(len(d5_features))]
        for output in range(9):
            rhs = [[d5_witness_targets[row][output]] for row in range(36)]
            solution = square_mat.solve(_sol_mat(rhs, sol_ctx)).tolist()
            for feature_index, column in enumerate(pivot_columns):
                coefficients[column][output] = int(solution[feature_index][0]) % P67
        for row, target in zip(d5_witness_rows, d5_witness_targets):
            recovered = [
                sum(row[column] * coefficients[column][output]
                    for column in range(len(d5_features))) % P67
                for output in range(9)
            ]
            if recovered != target:
                raise AssertionError("degree-five coefficient repair failed")
        coefficient_nonzeros = sum(
            value != 0 for row in coefficients for value in row
        )
        witness_weights = [(index + 1) % P67 for index in range(36)]
        feature_sums = [
            sum(
                witness_weights[row] * d5_witness_rows[row][column]
                for row in range(36)
            )
            % P67
            for column in range(len(d5_features))
        ]
        target_sum = [
            sum(
                witness_weights[row] * d5_witness_targets[row][output]
                for row in range(36)
            )
            % P67
            for output in range(9)
        ]
        reconstructed = [
            sum(
                feature_sums[column] * coefficients[column][output]
                for column in range(len(d5_features))
            )
            % P67
            for output in range(9)
        ]
        single_terminal_mismatches = sum(
            left != right for left, right in zip(reconstructed, target_sum)
        )
        if single_terminal_mismatches:
            raise AssertionError("degree-five single-terminal aggregation failed")
        coefficient_backend = "flint.fmpz_mod_mat"
    except ModuleNotFoundError:
        # The rank checks above already establish exact consistency; the
        # coefficient construction is optional when FLINT is unavailable.
        pass

    nu64 = 2756859953189558221
    point_adds = 2 * nu64.bit_length()
    inverse_mults = (P64 - 2).bit_length() + (P64 - 2).bit_count() - 2
    transport_lower_bound = point_adds * inverse_mults
    large_ring_point_transports = 9223372043186831161
    table_lower_bound = transport_lower_bound * large_ring_point_transports

    return {
        "task": "s20-nonlinear-row-transport",
        "field": {"p": P67, "r": R67, "nu": NU67},
        "transport": {
            "pairs_checked": transported_pairs,
            "mismatches": mismatches,
            "canonical_frame_cache_points": len(frame_cache),
            "psi_calls": psi_calls,
            "ec_scalar_adds": ec_adds,
            "definition": (
                "Recover projective F(w+z) and F(w-z) from the 9 K-output "
                "entries, canonicalize both with the finite-ring frame, "
                "advance the second point by nu, and form the outer product."
            ),
            "scope": (
                "Exact nonlinear row transport on p67; per-pair transport "
                "uses point maps and is not a degree-five aggregate circuit."
            ),
        },
        "witness_rank": {
            "rank_X": rank_x,
            "rank_XY": rank_xy,
            "samples": 36,
            "backend": rank_backend,
        },
        "large_ring_witness_rank": {
            "rank_X": large_rank_x,
            "rank_XY": large_rank_xy,
            "degree5_rank_X": large_d5_rank_x,
            "degree5_rank_XY": large_d5_rank_xy,
            "degree5_coefficient_nonzeros": large_coefficient_nonzeros,
            "degree5_single_terminal_mismatches": large_single_terminal_mismatches,
            "degree5_single_terminal_terms": large_coefficient_nonzeros,
            "degree5_single_terminal_gate_upper_bound": (
                (large_coefficient_nonzeros or 0) + 36 * 55
            ),
            "samples": 36,
            "scope": (
                "Actual supplied large finite-ring 36-witness support; not "
                "the full S133 support yet."
            ),
        },
        "degree_five_feature_test": {
            "monomials": len(d5_features),
            "rank_X_36_witness": d5_witness_rank_x,
            "rank_XY_36_witness": d5_witness_rank_xy,
            "coefficient_nonzeros_36_witness": coefficient_nonzeros,
            "coefficient_backend": coefficient_backend,
            "single_terminal_mismatches": single_terminal_mismatches,
            "single_terminal_terms": coefficient_nonzeros,
            "rank_X_all_r": d5_rank_x,
            "rank_XY_all_r": d5_rank_xy,
            "uniform_degree_five_repair": d5_rank_x == d5_rank_xy,
            "degree8_full_p67_monomials": len(d8_features),
            "degree8_full_p67_rank_X": d8_rank_x,
            "degree8_full_p67_rank_XY": d8_rank_xy,
            "backend": d5_backend,
            "scope": (
                "Degree-five monomials repair the 36 symbolic rank witness "
                "but do not repair the complete p67 ring; the nonlinear "
                "point transport is therefore required for the uniform map."
            ),
        },
        "combined_k_feature_test": {
            "variables": 18,
            "degree": 2,
            "terms": len(combined_terms),
            "pairs": R67 * R67,
            "rank_X": combined_rank_x,
            "rank_XY": combined_rank_xy,
            "target_cols_added": (
                None
                if combined_rank_xy is None
                else combined_rank_xy - combined_rank_x
            ),
            "degree3_terms": (
                None if combined_d3_rank_x is None else 1330
            ),
            "degree3_rank_X": combined_d3_rank_x,
            "degree3_rank_XY": combined_d3_rank_xy,
            "degree3_target_cols_added": (
                None
                if combined_d3_rank_xy is None
                else combined_d3_rank_xy - combined_d3_rank_x
            ),
            "backend": combined_backend,
            "scope": (
                "Degree-two and degree-three monomials of the combined P=K(v_w,v_z) and "
                "Q=K(v_nu w,v_nu z) outputs still do not realize the "
                "required pointwise target; the nonlinear point map is needed."
            ),
        },
        "large_ring_transport_ledger": {
            "nu_bit_length": nu64.bit_length(),
            "point_add_lower_bound": point_adds,
            "base_field_inverse_multiplier_lower_bound": inverse_mults,
            "field_ops_per_point_transport_lower_bound": transport_lower_bound,
            "point_transports_for_full_r_table": large_ring_point_transports,
            "full_r_table_lower_bound": table_lower_bound,
        },
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json-out", type=Path)
    args = ap.parse_args()
    result = run()
    if args.json_out:
        args.json_out.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
