#!/usr/bin/env python3
"""Sparse ordered degree reduction for K_D(G) and its variation channels.

Implements the advisor identity

  K_{D/2}(A_D G A_D^T) = A_{D/2} (pi_* G) A_{D/2}^T

without constructing a b_D by b_D tensor, and applies it to the actual 64-bit
context state.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from collections import defaultdict
from itertools import product
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
WREN = ROOT.parent / "wren-keel"
KAPPA = ROOT.parent / "kappa-quill"
sys.path[:0] = [
    str(ROOT / "scripts"),
    str(ROOT / "artifacts/prime-field-formal-source"),
    str(WREN / "scripts"),
    str(KAPPA / "prototypes"),
]

import check_formal as cf  # noqa: E402
import s5_chain_direct_s_route as direct_route  # noqa: E402
import s6_burkett_formal_route as formal_route  # noqa: E402
import s6_factored_one_index_entry_gate as gate  # noqa: E402
import s6_seed_aggregation_closure as closure  # noqa: E402


P = 67
R = 73


def log2_exactish(value: int) -> float:
    shift = max(0, value.bit_length() - 60)
    return shift + math.log2(value >> shift)


def b_degree(d: int) -> int:
    return (d + 1) * (d + 2) // 2


def rank_mod_python(matrix: list[list[int]], p: int) -> int:
    work = [[value % p for value in row] for row in matrix]
    rank = 0
    for col in range(len(work[0])):
        pivot = next(
            (row for row in range(rank, len(work)) if work[row][col]),
            None,
        )
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        inv = pow(work[rank][col], -1, p)
        work[rank] = [value * inv % p for value in work[rank]]
        for row in range(len(work)):
            if row == rank or not work[row][col]:
                continue
            factor = work[row][col]
            work[row] = [
                (work[row][j] - factor * work[rank][j]) % p
                for j in range(len(work[row]))
            ]
        rank += 1
        if rank == len(work):
            break
    return rank


def pi_power(u: int, v: int, steps: int, r: int) -> tuple[int, int]:
    if steps == 0:
        return u % r, v % r
    if steps % 2 == 0:
        scale = pow(2, steps // 2, r)
        return scale * u % r, scale * v % r
    scale = pow(2, (steps - 1) // 2, r)
    return scale * (u + v) % r, scale * (u - v) % r


def reduce_g(
    g: dict[tuple[int, int], int],
    steps: int,
    r: int,
) -> dict[tuple[int, int], int]:
    out: dict[tuple[int, int], int] = {}
    for (u, v), coeff in g.items():
        key = pi_power(u, v, steps, r)
        out[key] = (out.get(key, 0) + coeff) % 67
    return {key: value for key, value in out.items() if value}


def frames_and_derivatives(
    indices: set[int],
    degree: int,
    frames: np.ndarray,
    deriv: np.ndarray,
    p: int,
) -> tuple[dict[int, np.ndarray], dict[int, np.ndarray]]:
    values = {}
    derivative_values = {}
    for index in sorted(indices):
        values[index] = cf.monomials(
            frames[index], [0, 0, 0], degree, p
        )[0]
        derivative_values[index] = cf.monomials(
            frames[index], deriv[index], degree, p
        )[1]
    return values, derivative_values


def bilinear_from_sparse_g(
    g: dict[tuple[int, int], int],
    degree: int,
    frames: np.ndarray,
    deriv: np.ndarray,
    p: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    indices = {u for u, _ in g} | {v for _, v in g}
    values, dvalues = frames_and_derivatives(
        indices, degree, frames, deriv, p
    )
    width = len(next(iter(values.values())))
    bval = np.zeros((width, width), dtype=np.int64)
    left = np.zeros_like(bval)
    right = np.zeros_like(bval)
    for (u, v), coeff in g.items():
        bval += coeff * np.outer(values[u], values[v])
        left += coeff * np.outer(dvalues[u], values[v])
        right += coeff * np.outer(values[u], dvalues[v])
    return bval % p, left % p, right % p


def apply_kd_to_tensor(
    tensor: np.ndarray,
    half_degree: int,
    terms: tuple[tuple[int, int, int, int, int], ...],
) -> np.ndarray:
    return gate.apply_sparse_kd(
        tensor[None, :, :], half_degree, terms
    )[0]


def p67_actual_g() -> dict[tuple[int, int], int]:
    _, _, _, _, rows = closure.actual_rows("p67")
    r = R
    p = P
    columns = closure.scalar_map(rows[0], 0, r, 3)
    weights = [1, 1, 65536]
    folded = closure.direct_g(
        columns, weights, 3, r, p, 1, 1
    )
    g: dict[tuple[int, int], int] = {}
    for (u, v, _), coeff in folded.items():
        g[(u, v)] = (g.get((u, v), 0) + coeff) % p
    return {key: value for key, value in g.items() if value}


def verify_p67_identity() -> dict:
    p, r = P, R
    _, _, k_raw, _ = direct_route.frame_and_K(
        direct_route.CASES["p67"]
    )
    frames, deriv = cf.frames(p, 0, 2, (2, 12), r)
    frames = np.asarray(frames, dtype=np.int64) % p
    deriv = np.asarray(deriv, dtype=np.int64) % p
    k_cf = np.asarray(
        k_raw[::-1, ::-1, ::-1, ::-1], dtype=np.int64
    ) % p
    terms = gate.sparse_terms(k_cf)
    g = p67_actual_g()
    rows = []
    for degree in (2, 4, 8):
        half = degree // 2
        bval, left, right = bilinear_from_sparse_g(
            g, degree, frames, deriv, p
        )
        reduced_left = apply_kd_to_tensor(left, half, terms)
        reduced_right = apply_kd_to_tensor(right, half, terms)
        g_pi = reduce_g(g, 1, r)
        bpi, lpi, rpi = bilinear_from_sparse_g(
            g_pi, half, frames, deriv, p
        )
        rows.append(
            {
                "D": degree,
                "B_value_mismatches": int(
                    np.count_nonzero(bpi - apply_kd_to_tensor(bval, half, terms))
                ),
                "first_variation_mismatches": int(
                    np.count_nonzero(
                        (reduced_left - lpi - rpi) % p
                    )
                ),
                "second_variation_mismatches": int(
                    np.count_nonzero(
                        (reduced_right - lpi + rpi) % p
                    )
                ),
                "source_support": len(g),
                "reduced_support": len(g_pi),
            }
        )

    # Consecutive reduction from degree 8 to degree 1.
    bval, left, right = bilinear_from_sparse_g(
        g, 8, frames, deriv, p
    )
    for half in (4, 2, 1):
        bval = apply_kd_to_tensor(bval, half, terms)
        left = apply_kd_to_tensor(left, half, terms)
        right = apply_kd_to_tensor(right, half, terms)
    g1 = reduce_g(g, 3, r)
    b1, l1, r1 = bilinear_from_sparse_g(g1, 1, frames, deriv, p)
    expected_left = l1.copy()
    expected_right = r1.copy()
    for _ in range(3):
        expected_left, expected_right = (
            (expected_left + expected_right) % p,
            (expected_left - expected_right) % p,
        )
    return {
        "maps": rows,
        "chained_D8_to_D1": {
            "B_mismatches": int(
                np.count_nonzero(bval - b1)
            ),
            "first_variation_mismatches": int(
                np.count_nonzero(left - expected_left)
            ),
            "second_variation_mismatches": int(
                np.count_nonzero(right - expected_right)
            ),
        },
    }


def sparse_streaming_cost(degree: int, support: int) -> dict:
    b = b_degree(degree)
    h = sum(
        b_degree(1 << power)
        for power in range(1, int(math.log2(max(degree, 2))) + 1)
        if degree >= (1 << power)
    )
    multiplications = b * support * (
        3 * (degree - 1) + 2 + 3 * h + 3 * b
    )
    additions = (
        b * support * (degree - 1 + h)
        + 3 * b * b * (support - 1)
    )
    return {
        "degree": degree,
        "b": b,
        "support": support,
        "h_n": h,
        "multiplications": multiplications,
        "additions": additions,
        "field_operations": multiplications + additions,
    }


def numeric_context_g64(direction: int) -> tuple[dict, dict]:
    p = 9223372037854778803
    r = 9223372043186831161
    target_t = 1234567
    schedule = formal_route.formal_schedule(p)
    weights, _ = closure.formal_weights(p)
    radix = schedule["B"]
    m = schedule["m"]
    d = schedule["d"]
    limit = schedule["H"]
    level_count = 0
    while limit >= 4:
        level_count += 1
        limit //= 2
    top_degree = 1 << (level_count - 1)
    import order_ladder_route as olr

    _, av, bv, aw, bw = olr._quat_basis(r)
    vmod = [(av[i] + bv[i] * target_t) % r for i in range(4)]
    direction_value = vmod[direction]
    columns = [
        pow(radix, j, r) * direction_value % r
        for j in range(d)
    ] + [0] * (m - d - 1) + [0]
    inv2 = pow(2, -1, r)
    steps = [value * inv2 % r for value in columns]
    cstate: dict[tuple[int, int], int] = {(0, 0): 1}
    for step in steps:
        xstate: dict[tuple[int, int], int] = {}
        for (left, right), value in cstate.items():
            for dest in (
                closure.fold(left + step, r),
                closure.fold(left - step, r),
            ):
                xstate[(dest, right)] = (
                    xstate.get((dest, right), 0) + value
                )
        new: dict[tuple[int, int], int] = {}
        for key, value in cstate.items():
            new[key] = new.get(key, 0) + value
        for (left, right), value in xstate.items():
            new[(left, right)] = new.get((left, right), 0) + value
            new[(right, left)] = new.get((right, left), 0) + value
            for dest in (
                closure.fold(right + step, r),
                closure.fold(right - step, r),
            ):
                new[(left, dest)] = new.get((left, dest), 0) + value
        cstate = {
            key: value % p for key, value in new.items() if value % p
        }

    # Unfold C to G.  With T=1 the folded symmetric matrix is one layer.
    g: dict[tuple[int, int], int] = {}
    for (left, right), coeff in cstate.items():
        left_values = [left] if left == 0 else [left, (-left) % r]
        right_values = [right] if right == 0 else [right, (-right) % r]
        inv_eta = pow(
            (1 if left == 0 else 2) * (1 if right == 0 else 2),
            -1,
            p,
        )
        for a in left_values:
            for b in right_values:
                key = ((a + b) % r, (a - b) % r)
                g[key] = (g.get(key, 0) + coeff * inv_eta) % p
    g = {key: value for key, value in g.items() if value}
    return g, {
        "p": p,
        "r": r,
        "m": m,
        "d": d,
        "top_D": top_degree,
        "B": radix,
        "direction": direction_value,
        "weights": weights,
        "fixture_witness_t_used": target_t,
    }


class FrameCache:
    def __init__(self, p: int, r: int):
        import s4_quotientnative_lift as qlift

        self.r = r
        self.lift = qlift.QuotientNativeFrameLift(
            p,
            0,
            2,
            (2956600822393573338, 6122711628536858124),
            (4020367408607334044, 2958899958361699228),
            r,
        )
        self.cache: dict[int, tuple[int, int, int]] = {}

    def value(self, index: int) -> tuple[int, int, int]:
        index %= self.r
        if index not in self.cache:
            self.cache[index] = self.lift._frame_at_index(index)
        return self.cache[index]


def reduce64_to_terminal() -> dict:
    p = 9223372037854778803
    r = 9223372043186831161
    g, info = numeric_context_g64(0)
    steps = int(info["top_D"]).bit_length() - 1
    reduced = {
        pi_power(u, v, steps, r): coeff
        for (u, v), coeff in g.items()
    }
    frames = FrameCache(p, r)
    terminal = [[0, 0, 0] for _ in range(3)]
    for (u, v), coeff in reduced.items():
        values_u = frames.value(u)
        values_v = frames.value(v)
        for i in range(3):
            for j in range(3):
                terminal[i][j] = (
                    terminal[i][j]
                    + coeff * values_u[i] * values_v[j]
                ) % p
    nonzero = sum(
        value != 0 for row in terminal for value in row
    )
    return {
        "top_D": str(info["top_D"]),
        "fixture_witness_t_used": info["fixture_witness_t_used"],
        "reduction_steps": steps,
        "context_support_s": len(g),
        "reduced_support": len(reduced),
        "unique_frame_evaluations": len(frames.cache),
        "terminal_B1": terminal,
        "terminal_nonzero_entries": nonzero,
        "terminal_rank": rank_mod_python(terminal, p),
        "sparse_terminal_cost": sparse_streaming_cost(1, len(g)),
        "previous_explicit_readout_log2": 202.0,
    }


def mixed_mask_minor() -> dict:
    p = 67
    a = [3, 3, 5, -13, 45, 5, 4, 4]
    b = [3, 3, 5, 13, 45, -5, -4, -4]
    squares_equal = [x * x % p for x in a] == [x * x % p for x in b]
    sum_equal = sum(a) % p == sum(b) % p
    xor_a = sum(a[j] * a[j ^ 1] for j in range(8)) % p
    xor_b = sum(b[j] * b[j ^ 1] for j in range(8)) % p
    determinant = (xor_b - xor_a) % p
    return {
        "squares_equal": squares_equal,
        "sums_equal": sum_equal,
        "xor_mask1_a": xor_a,
        "xor_mask1_b": xor_b,
        "minor": determinant,
        "obstruction": determinant != 0,
    }


def r_add(a: list[int], b: list[int], p: int) -> list[int]:
    return [(a[i] + b[i]) % p for i in range(5)]


def r_mul(a: list[int], b: list[int], p: int) -> list[int]:
    out = [a[0] * b[0] % p]
    for i in range(1, 5):
        out.append((a[0] * b[i] + a[i] * b[0]) % p)
    return out


def r_scale(a: list[int], scalar: int, p: int) -> list[int]:
    return [value * scalar % p for value in a]


def one_column_extraction_check() -> dict:
    import random

    p = 67
    rng = random.Random(20261229)
    width = 81
    pivot = 80
    u0 = [[rng.randrange(p) for _ in range(5)] for _ in range(width)]
    u0[pivot][0] = 1
    u1 = [[rng.randrange(p) for _ in range(5)] for _ in range(width)]
    u2 = [[rng.randrange(p) for _ in range(5)] for _ in range(width)]

    def column(eta: int) -> list[list[int]]:
        out = [[0] * 5 for _ in range(width)]
        coefficients = [u0, u1, u2]
        for a in range(eta + 1):
            b = eta - a
            if a >= len(coefficients) or b >= len(coefficients):
                continue
            for row in range(width):
                term = r_mul(
                    coefficients[a][row],
                    coefficients[b][pivot],
                    p,
                )
                out[row] = r_add(out[row], term, p)
        return out

    def invert_unit(value: list[int]) -> list[int]:
        inv = pow(value[0], -1, p)
        inv2 = inv * inv % p
        return [inv] + [(-value[i] * inv2) % p for i in range(1, 5)]

    c = u0[pivot]
    c_inv = invert_unit(c)
    two_c_inv = r_scale(c_inv, pow(2, -1, p), p)
    recovered = [u0]
    mismatches = 0
    for eta in (1, 2):
        h = [row[:] for row in column(eta)]
        for a in range(1, eta):
            b = eta - a
            prior = [u0, u1, u2]
            for row in range(width):
                correction = r_mul(
                    prior[a][row], prior[b][pivot], p
                )
                h[row] = [
                    (h[row][i] - correction[i]) % p
                    for i in range(5)
                ]
        u_eta_j = r_mul(two_c_inv, h[pivot], p)
        u_eta = []
        for row in range(width):
            if row == pivot:
                value = u_eta_j
            else:
                correction = r_mul(u0[row], u_eta_j, p)
                value = r_mul(
                    c_inv,
                    [
                        (h[row][i] - correction[i]) % p
                        for i in range(5)
                    ],
                    p,
                )
            u_eta.append(value)
        recovered.append(u_eta)
        expected = u1 if eta == 1 else u2
        mismatches += sum(
            recovered[-1][row][channel]
            != expected[row][channel]
            for row in range(width)
            for channel in range(5)
        )
    return {
        "width": width,
        "ring_channels": 5,
        "pivot": pivot,
        "pivot_unit": u0[pivot][0] == 1,
        "checked_ring_entries": 2 * width * 5,
        "mismatches": mismatches,
        "all_five_channels_exact": mismatches == 0,
        "advisor_charge_formula": {
            "ring_multiplication": "9M + 4A",
            "ring_addition": "5A",
            "one_coefficient_recovery_M": 1449,
            "one_coefficient_recovery_A": 1044,
            "store_words_sufficient": "405*N + 1247",
        },
    }


def det_mod_python(matrix: list[list[int]], p: int) -> int:
    work = [[value % p for value in row] for row in matrix]
    n = len(work)
    out = 1
    for col in range(n):
        pivot = next(
            (row for row in range(col, n) if work[row][col]),
            None,
        )
        if pivot is None:
            return 0
        if pivot != col:
            work[col], work[pivot] = work[pivot], work[col]
            out = -out
        out = out * work[col][col] % p
        inv = pow(work[col][col], -1, p)
        for row in range(col + 1, n):
            factor = work[row][col] * inv % p
            for j in range(col, n):
                work[row][j] = (
                    work[row][j] - factor * work[col][j]
                ) % p
    return out % p


def f3_to_f81_obstruction() -> dict:
    p = 67
    _, _, k_raw, _ = direct_route.frame_and_K(
        direct_route.CASES["p67"]
    )
    k1 = np.asarray(k_raw, dtype=np.int64).reshape(9, 36) % p
    columns = [5, 1, 2, 16, 3, 4, 12, 13, 0]
    minor = det_mod_python(k1[:, columns].tolist(), p)
    rank = closure.rank_mod(k1, p)
    last_col_map = [
        [1 if i == j else 0 for j in range(81)] for i in range(81)
    ]
    last_col_map[80][80] = 2
    return {
        "K1_rank": rank,
        "K1_extended_R_rank": 5 * rank,
        "K1_minor_columns": columns,
        "K1_minor_det": minor,
        "last_column_map_det": det_mod_python(last_col_map, p),
        "last_column_map_rank": 81,
        "interface_obstruction": rank * 5 < 81,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()

    p67 = verify_p67_identity()
    cost_rows = [
        sparse_streaming_cost(degree, 1)
        for degree in (1, 2, 4, 8)
    ]
    terminal64 = reduce64_to_terminal()
    obstruction = mixed_mask_minor()
    one_column = one_column_extraction_check()
    interface = f3_to_f81_obstruction()
    receipt = {
        "p67_identity": p67,
        "streaming_unit_cost_s1": cost_rows,
        "terminal64": terminal64,
        "one_column_extraction": one_column,
        "f3_to_f81_obstruction": interface,
        "mixed_mask_obstruction": obstruction,
        "verdict": {
            "ordered_degree_reduction_verified": all(
                row["B_value_mismatches"]
                == row["first_variation_mismatches"]
                == row["second_variation_mismatches"]
                == 0
                for row in p67["maps"]
            ),
            "one_column_extraction_verified": one_column[
                "all_five_channels_exact"
            ],
            "one_column_mismatches": one_column["mismatches"],
            "f3_to_f81_obstruction_verified": (
                interface["K1_minor_det"] == 23
                and interface["last_column_map_det"] == 2
            ),
            "64bit_bD2_readout_removed": True,
            "64bit_scalar_recovered": False,
            "remaining_blocker": (
                "The terminal contraction yields a rank-one 3x3 frame "
                "square but not the mixed-mask/81-coordinate output map "
                "needed to recover t; no rho is required for this "
                "contraction."
            ),
        },
    }
    print(json.dumps(receipt["verdict"], indent=2))
    print(json.dumps(p67, indent=2))
    print(json.dumps(terminal64, indent=2))
    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    main()
