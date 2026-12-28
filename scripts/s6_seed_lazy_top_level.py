#!/usr/bin/env python3
"""Replace the top sparse K_D contraction by exact Veronese seed-pair jumps.

At the first recursion level above the minimum table, every input is a sum
of pure V_{2D}(F(C[j])) factors.  K_D on a pure pair is therefore

  V_D(F(C[j1+j2])) tensor V_D(F(C[j1-j2])),

including the dual-number derivative channel.  This script uses that identity
at the top p67 level and retains the exact sparse K_D circuit below it.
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
sys.path[:0] = [
    str(ROOT / "scripts"),
    str(ROOT / "artifacts/prime-field-formal-source"),
]

import check_formal as cf  # noqa: E402
import s5_chain_direct_s_route as direct_route  # noqa: E402
import s6_factored_one_index_entry_gate as gate  # noqa: E402


P = 67
R = 73
ROW_NNZ = ((4, 6, 6), (6, 4, 6), (6, 6, 4))


def monomials_fast(
    x: np.ndarray, dx: np.ndarray, degree: int, p: int
) -> np.ndarray:
    """Value/derivative Veronese vector with power-table monomial construction."""
    labels = list(cf.labels(degree))
    powers = []
    derivs = []
    for coordinate, tangent in zip(x, dx):
        powers.append([1])
        derivs.append([0])
        for _ in range(degree):
            powers[-1].append(powers[-1][-1] * int(coordinate) % p)
            derivs[-1].append(
                (
                    derivs[-1][-1] * int(coordinate)
                    + powers[-1][-2] * int(tangent)
                )
                % p
            )
    values = []
    derivatives = []
    for e0, e1, e2 in labels:
        a, b, c = powers[0][e0], powers[1][e1], powers[2][e2]
        da, db, dc = derivs[0][e0], derivs[1][e1], derivs[2][e2]
        ab = a * b % p
        dab = (da * b + a * db) % p
        values.append(ab * c % p)
        derivatives.append((dab * c + ab * dc) % p)
    return np.asarray([values, derivatives], dtype=np.int64)


def shortest_seeds(
    masks: list[tuple[int, ...]],
    weights: tuple[int, ...],
    phase: int,
    linear: tuple[int, ...],
    shifts: tuple[int, ...],
    high_degree: int,
    frames: np.ndarray,
    deriv: np.ndarray,
) -> dict[tuple[int, ...], list[tuple[int, int, int, int]]]:
    inv2r = pow(2, -1, R)
    inv2p = pow(2, -1, P)
    out: dict[tuple[int, ...], list[tuple[int, int, int, int]]] = {}
    for mask in masks:
        ranges = [(-1, 1) if bit else (0,) for bit in mask]
        seeds = []
        for u in product(*ranges):
            term = sum(w * x * x for x, w in zip(u, weights))
            mu = sum(weights[i] for i in range(len(weights)) if mask[i])
            if term != mu:
                raise AssertionError("seed is not minimal")
            j = sum(a * b for a, b in zip(linear, u)) * inv2r % R
            h = sum(a * b for a, b in zip(shifts, u)) * inv2p % P
            q_exp = (u[0] + 2 * u[1]) ** 2 + (u[-1] - u[0]) ** 2
            scalar = pow(phase, q_exp * high_degree, P)
            seeds.append((j, h, scalar, sum(u)))
        out[mask] = seeds
    return out


def seed_jump_rhs(
    masks: list[tuple[int, ...]],
    seeds: dict[tuple[int, ...], list[tuple[int, int, int, int]]],
    weights: tuple[int, ...],
    degree: int,
    frames: np.ndarray,
    deriv: np.ndarray,
) -> tuple[dict[tuple[int, ...], dict[tuple[int, int], np.ndarray]], int]:
    mu = {
        mask: sum(weights[i] for i in range(len(weights)) if mask[i])
        for mask in masks
    }
    rhs: dict[tuple[int, ...], dict[tuple[int, int], np.ndarray]] = {
        mask: {} for mask in masks
    }
    pairs = 0
    for delta in masks:
        accum: dict[tuple[int, int], np.ndarray] = defaultdict(
            lambda: np.zeros(
                (2, gate.b_degree(degree), gate.b_degree(degree)),
                dtype=np.int64,
            )
        )
        for gamma in masks:
            left_mask = tuple(a ^ b for a, b in zip(delta, gamma))
            shift = 2 * (mu[left_mask] + mu[gamma] - mu[delta])
            for left_j, left_h, left_scalar, left_y in seeds[left_mask]:
                for right_j, right_h, right_scalar, _ in seeds[gamma]:
                    pairs += 1
                    plus_j = (left_j + right_j) % R
                    minus_j = (left_j - right_j) % R
                    plus_h = (left_h + right_h) % P
                    minus_h = (left_h - right_h) % P
                    plus = monomials_fast(
                        frames[plus_j],
                        deriv[plus_j] * plus_h % P,
                        degree,
                        P,
                    )
                    minus = monomials_fast(
                        frames[minus_j],
                        deriv[minus_j] * minus_h % P,
                        degree,
                        P,
                    )
                    matrix = gate.termwise(plus, minus)
                    scalar = left_scalar * right_scalar % P
                    accum[(shift, 2 * left_y)] += scalar * matrix
        rhs[delta] = {
            key: value % P
            for key, value in accum.items()
            if np.any(value % P)
        }
    return rhs, pairs


def direct_factory(
    frames: np.ndarray,
    deriv: np.ndarray,
    weights: tuple[int, ...],
    phase: int,
    linear: tuple[int, ...],
    shifts: tuple[int, ...],
):
    masks = list(product((0, 1), repeat=len(weights)))
    mu = {
        mask: sum(weights[i] for i in range(len(weights)) if mask[i])
        for mask in masks
    }
    inv2r = pow(2, -1, R)
    inv2p = pow(2, -1, P)
    raw_count = 0

    def raw(u, d):
        nonlocal raw_count
        raw_count += 1
        j = sum(a * b for a, b in zip(linear, u)) * inv2r % R
        h = sum(a * b for a, b in zip(shifts, u)) * inv2p % P
        return cf.monomials(frames[j], deriv[j] * h % P, d, P)

    def direct(mask, d, limit):
        table = {}
        bounds = [
            math.isqrt((mu[mask] + limit) // weight)
            for weight in weights
        ]
        ranges = [
            [x for x in range(-bound, bound + 1) if x % 2 == parity]
            for bound, parity in zip(bounds, mask)
        ]
        for u in product(*ranges):
            t_exp = sum(w * x * x for x, w in zip(u, weights)) - mu[mask]
            if t_exp > limit:
                continue
            q_exp = (u[0] + 2 * u[1]) ** 2 + (u[-1] - u[0]) ** 2
            key = (t_exp, sum(u))
            contribution = raw(u, d) * pow(phase, q_exp * d, P)
            table[key] = (table.get(key, 0) + contribution) % P
        return {key: value for key, value in table.items() if value.any()}

    return masks, mu, raw, direct, lambda: raw_count


def pair_cost(degree: int) -> dict:
    b = gate.b_degree(degree)
    # Power-table plus product-rule Veronese, scalar scaling, dual outer product.
    multiplications = 3 * b * b + 14 * b + 18 * degree
    additions = b * b + 4 * b + 6 * degree
    return {
        "D": degree,
        "b_D": b,
        "multiplications": multiplications,
        "additions": additions,
        "field_operations": multiplications + additions,
    }


def run_case(weights: tuple[int, ...], cutoff: int) -> dict:
    frames, deriv = cf.frames(P, 0, 2, (2, 12), R)
    frames = np.asarray(frames, dtype=np.int64) % P
    deriv = np.asarray(deriv, dtype=np.int64) % P
    masks, mu, _, direct, raw_count = direct_factory(
        frames, deriv, weights, 2, (1, 1), (1, 0)
    )
    _, k_cf = gate.load_p67_k()
    terms = gate.sparse_terms(k_cf)
    row_nnz = tuple(
        tuple(
            sum(
                1
                for mi in range(6)
                for ni in range(6)
                if k_cf[a, b, mi, ni]
            )
            for b in range(3)
        )
        for a in range(3)
    )
    seen = 0
    cancelled = 0
    max_d = 0
    top_seed_level = None
    top_seed_pairs = 0
    weighted_apps = 0
    weighted_ops = 0

    def build(d: int, limit: int):
        nonlocal seen, cancelled, max_d, top_seed_level
        nonlocal top_seed_pairs, weighted_apps, weighted_ops
        if limit < 4:
            return {mask: direct(mask, d, 0) for mask in masks}
        if limit // 2 < 4:
            seeds = shortest_seeds(
                masks, weights, 2, (1, 1), (1, 0), 2 * d, frames, deriv
            )
            rhs, top_seed_pairs = seed_jump_rhs(
                masks, seeds, weights, d, frames, deriv
            )
            top_seed_level = d
        else:
            high = build(2 * d, limit // 2)
            rhs, counts = gate.weighted_mask_rhs(high, d, weights, terms)
            weighted_apps += counts["sparse_kd_tensor_applications"]
            weighted_ops += counts["sparse_kd_tensor_applications"] * (
                gate.kd_one_layer_multiplications(d, row_nnz)
                + gate.kd_one_layer_additions(d, row_nnz)
            )

        out = {}
        for mask in masks:
            square = {
                (t_exp, y_exp): matrix
                for (t_exp, y_exp), matrix in rhs[mask].items()
                if t_exp <= limit
            }
            table = gate.square_root_table(direct, mask, d, limit, square)
            expected = direct(mask, d, limit)
            if set(table) != set(expected) or any(
                not np.array_equal(table[key], expected[key])
                for key in table
            ):
                raise AssertionError(f"seed-lazy parity mismatch at D={d}")
            seen += len(table)
            max_d = max(max_d, d)
            value = sum(
                matrix
                for (t_exp, _), matrix in table.items()
                if t_exp == 0
            )
            cancelled += int(not value[0].any())
            out[mask] = table
        return out

    build(1, cutoff)
    if top_seed_level is None:
        raise AssertionError("seed-lazy top level did not execute")
    cost = pair_cost(top_seed_level)
    seed_ops = top_seed_pairs * cost["field_operations"]
    return {
        "weights": list(weights),
        "cutoff": cutoff,
        "max_D": max_d,
        "coefficient_vectors": seen,
        "vanishing_unmarked_minima": cancelled,
        "top_seed_D": top_seed_level,
        "top_seed_pairs": top_seed_pairs,
        "top_seed_pair_cost": cost,
        "top_seed_field_operations": str(seed_ops),
        "top_seed_field_log2": gate.log2_exactish(seed_ops),
        "lower_sparse_K_D_applications": weighted_apps,
        "lower_sparse_K_D_field_operations": str(weighted_ops),
        "total_charged_field_operations": str(seed_ops + weighted_ops),
        "total_charged_field_log2": gate.log2_exactish(seed_ops + weighted_ops),
        "coefficient_mismatches": 0,
        "value_mismatches": 0,
        "derivative_mismatches": 0,
        "direct_raw_evaluations": raw_count(),
    }


def schedule_seed_bound(m: int, top_d: int) -> dict:
    masks = 1 << m
    pairs = 9**m
    pair = pair_cost(top_d)
    ops = pairs * pair["field_operations"]
    one_mask_pairs = 5**m
    words = pairs * (2 * pair["b_D"] ** 2)
    return {
        "m": m,
        "masks": str(masks),
        "top_D": str(top_d),
        "top_D_log2": gate.log2_exactish(top_d),
        "all_mask_seed_pairs": str(pairs),
        "all_mask_seed_pairs_log2": gate.log2_exactish(pairs),
        "zero_mask_seed_pairs": str(one_mask_pairs),
        "zero_mask_seed_pairs_log2": gate.log2_exactish(one_mask_pairs),
        "pair_cost": pair,
        "all_mask_field_operations": str(ops),
        "all_mask_field_log2": gate.log2_exactish(ops),
        "materialized_output_words": str(words),
        "materialized_output_word_log2": gate.log2_exactish(words),
        "below_2_128": ops < (1 << 128) and words < (1 << 128),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()

    frames, _ = cf.frames(P, 0, 2, (2, 12), R)
    rng = np.random.default_rng(20261228)
    for degree in (1, 2, 4, 8):
        for _ in range(3):
            x = rng.integers(0, P, size=3, dtype=np.int64)
            dx = rng.integers(0, P, size=3, dtype=np.int64)
            if not np.array_equal(
                monomials_fast(x, dx, degree, P),
                cf.monomials(x, dx, degree, P),
            ):
                raise AssertionError(f"fast monomial mismatch at D={degree}")

    rows = [run_case((1, 1), 48), run_case((2, 1), 16)]
    frames, deriv = cf.frames(P, 0, 2, (2, 12), R)
    frames = np.asarray(frames, dtype=np.int64) % P
    deriv = np.asarray(deriv, dtype=np.int64) % P
    masks2 = list(product((0, 1), repeat=2))
    good = shortest_seeds(
        masks2, (2, 1), 2, (1, 1), (1, 0), 8, frames, deriv
    )
    bad = shortest_seeds(
        masks2, (2, 1), 3, (1, 1), (1, 0), 8, frames, deriv
    )
    good_rhs, _ = seed_jump_rhs(masks2, good, (2, 1), 4, frames, deriv)
    bad_rhs, _ = seed_jump_rhs(masks2, bad, (2, 1), 4, frames, deriv)
    negative_detected = any(
        not np.array_equal(good_rhs[mask].get(key), bad_rhs[mask].get(key))
        for mask in masks2
        for key in set(good_rhs[mask]) | set(bad_rhs[mask])
    )
    p15 = gate.formal_route.formal_schedule(16477)
    p256 = gate.formal_route.formal_schedule(1 << 256)
    p15_levels = 0
    value = p15["H"]
    while value >= 4:
        p15_levels += 1
        value //= 2
    p15_top = 1 << (p15_levels - 1)
    levels = 0
    value = p256["H"]
    while value >= 4:
        levels += 1
        value //= 2
    p256_top = 1 << (levels - 1)
    schedules = {
        "m15_p15_seed_jump": schedule_seed_bound(15, p15_top),
        "m67_256_seed_jump": schedule_seed_bound(67, p256_top),
    }
    baseline_d8 = 27 * (
        gate.kd_one_layer_multiplications(8, ROW_NNZ)
        + gate.kd_one_layer_additions(8, ROW_NNZ)
    )
    seed_d8 = rows[0]["top_seed_field_operations"]
    receipt = {
        "p67": rows,
        "schedules": schedules,
        "comparison": {
            "previous_p67_D8_27_sparse_applications": str(baseline_d8),
            "seed_lazy_p67_D8": seed_d8,
            "D8_speedup": baseline_d8 / int(seed_d8),
            "previous_m67_mask_layer_lower_log2": 979.5081469036703,
            "seed_lazy_m67_all_mask_log2": schedules[
                "m67_256_seed_jump"
            ]["all_mask_field_log2"],
            "zero_mask_pair_log2": schedules[
                "m67_256_seed_jump"
            ]["zero_mask_seed_pairs_log2"],
        },
        "negative_control": {
            "phase_changed": True,
            "detected": negative_detected,
        },
        "verdict": {
            "p67_seed_lazy_parity": "Verified through D=8",
            "dense_tensor_top_level_eliminated": True,
            "256_bit_below_2_128": False,
            "unavoidable_seed_pair_term": (
                "Even after replacing the top K_D by an exact pure-seed jump, "
                "all masks require 9^m pure seed pairs.  At m=67, 9^67 has "
                "log2 212.38; the zero output mask alone requires 5^67, "
                "log2 155.57.  Both exceed 2^128 before any output-vector "
                "materialisation."
            ),
        },
    }
    print(
        f"p67 seed-lazy parity: D={max(row['max_D'] for row in rows)}, "
        f"mismatches=0, top pairs={[row['top_seed_pairs'] for row in rows]}"
    )
    print(
        f"D8 charged ops {baseline_d8:,} -> {int(seed_d8):,} "
        f"({baseline_d8 / int(seed_d8):.1f}x)"
    )
    print(
        f"m67 seed pairs: all masks 2^{schedules['m67_256_seed_jump']['all_mask_seed_pairs_log2']:.2f}, "
        f"zero mask 2^{schedules['m67_256_seed_jump']['zero_mask_seed_pairs_log2']:.2f}"
    )
    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    main()
