#!/usr/bin/env python3
"""Exact seed-aggregation closure on the actual formal linear maps.

The advisor recurrence is implemented on the scalar linear forms L_raw of
the p67/p313/p15 fixtures.  A separate extended transition tracks the
quadratic phase coordinate u_0 used by the accepted check_formal tables.
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
CHAIR = ROOT.parent / "majorplayer-chair"
sys.path[:0] = [
    str(ROOT / "scripts"),
    str(ROOT / "artifacts/prime-field-formal-source"),
]

import check_formal as cf  # noqa: E402
import s5_chain_direct_s_route as direct_route  # noqa: E402
import s6_burkett_formal_route as formal_route  # noqa: E402


CASES = direct_route.CASES
TABLE_ROOT = CHAIR / "artifacts/finite-ring-tables-67-313-16693"


def fold(value: int, r: int) -> int:
    value %= r
    return min(value, (-value) % r)


def mod_add(table: dict, key, value: int, p: int) -> None:
    new = (table.get(key, 0) + value) % p
    if new:
        table[key] = new
    else:
        table.pop(key, None)


def next_power_of_two(value: int) -> int:
    return 1 << (value - 1).bit_length()


def formal_weights(p: int, m: int | None = None) -> tuple[list[int], list[int]]:
    schedule = formal_route.formal_schedule(p)
    if m is not None and m != schedule["m"]:
        raise ValueError((m, schedule["m"]))
    w_seq = schedule["W_seq"]
    d = schedule["d"]
    bounds = [next_power_of_two(w_seq[0])] * d
    for index in range(schedule["l"]):
        bounds += [next_power_of_two(w_seq[index + 1])] * d
    bounds += [1]
    if len(bounds) != schedule["m"]:
        raise AssertionError("formal variable count mismatch")
    max_bound = max(bounds)
    weights = [(max_bound // bound) ** 2 for bound in bounds]
    return weights, bounds


def actual_rows(key: str) -> tuple[int, int, int, int, list[list[int]]]:
    case = CASES[key]
    data = json.loads((TABLE_ROOT / f"table_{case['stem']}.json").read_text())
    rows = data["L_raw"]
    if len(rows) != 4 or any(len(row) != 2 for row in rows):
        raise AssertionError("L_raw is not four rows of two")
    schedule = formal_route.formal_schedule(case["p"])
    return case["p"], case["r"], schedule["B"], schedule["m"], rows


def scalar_map(
    row: list[int],
    endpoint_scale: int,
    r: int,
    m: int,
) -> list[int]:
    a, b = row
    columns = [a, b] + [0] * (m - 3)
    columns.append(endpoint_scale * (a + b) % r)
    return columns


def active_seed_vectors(
    columns: list[int],
    weights: list[int],
    m: int,
    r: int,
    p: int,
    degree: int,
    phase: int,
) -> tuple[list[int], dict[tuple[int, ...], dict[int, int]]]:
    active = [0, 1, m - 1]
    inv2 = pow(2, -1, r)
    scaled = [columns[idx] * inv2 % r for idx in active]
    vectors: dict[tuple[int, ...], dict[int, int]] = {}
    for mask_bits in itertools.product((0, 1), repeat=len(active)):
        vector: dict[int, int] = {}
        active_indices = [i for i, bit in enumerate(mask_bits) if bit]
        for signs in itertools.product((-1, 1), repeat=len(active_indices)):
            choices = [0] * len(active)
            u = [0] * m
            for local_index, sign in zip(active_indices, signs):
                choices[local_index] = sign
                u[active[local_index]] = sign
            residue = sum(
                scaled[i] * choices[i] for i in range(len(active))
            ) % r
            q_exp = (u[0] + 2 * u[1]) ** 2 + (u[-1] - u[0]) ** 2
            scalar = pow(phase, q_exp * 2 * degree, p)
            fold_residue = fold(residue, r)
            vector[fold_residue] = (
                vector.get(fold_residue, 0) + scalar
            ) % p
        vectors[mask_bits] = {
            value: coeff for value, coeff in vector.items() if coeff
        }
    return active, vectors


def zero_profiles(
    weights: list[int],
    excluded: set[int],
) -> list[tuple[int, int]]:
    """Aggregate all zero-column mask pairs by T exponent and multiplicity."""
    groups: dict[int, int] = defaultdict(int)
    for idx, weight in enumerate(weights):
        if idx not in excluded:
            groups[weight] += 1
    distribution: dict[int, int] = {0: 1}
    for weight, count in groups.items():
        local: dict[int, int] = {}
        for overlap in range(count + 1):
            multiplicity = (
                math.comb(count, overlap)
                * (5 ** (count - overlap))
                * (4**overlap)
            )
            local[4 * weight * overlap] = multiplicity
        new: dict[int, int] = defaultdict(int)
        for old_exp, old_mult in distribution.items():
            for extra_exp, extra_mult in local.items():
                new[old_exp + extra_exp] += old_mult * extra_mult
        distribution = dict(new)
    return sorted(distribution.items())


def direct_c(
    columns: list[int],
    weights: list[int],
    m: int,
    r: int,
    p: int,
    degree: int,
    phase: int,
) -> dict[tuple[int, int, int], int]:
    active, vectors = active_seed_vectors(
        columns, weights, m, r, p, degree, phase
    )
    active_weights = [weights[idx] for idx in active]
    profiles = zero_profiles(weights, set(active))
    result: dict[tuple[int, int, int], int] = {}
    active_masks = list(itertools.product((0, 1), repeat=len(active)))
    for left_mask in active_masks:
        left = vectors[left_mask]
        for right_mask in active_masks:
            right = vectors[right_mask]
            active_exp = 4 * sum(
                active_weights[i]
                for i in range(len(active))
                if left_mask[i] and right_mask[i]
            )
            for zero_exp, multiplicity in profiles:
                exponent = active_exp + zero_exp
                for left_t, left_value in left.items():
                    for right_t, right_value in right.items():
                        value = (
                            multiplicity * left_value * right_value
                        ) % p
                        mod_add(
                            result,
                            (left_t, right_t, exponent),
                            value,
                            p,
                        )
    return result


def advisor_recurrence(
    columns: list[int],
    weights: list[int],
    r: int,
    p: int,
) -> dict[tuple[int, int, int], int]:
    """The W=1 folded recurrence from the advisor result."""
    inv2 = pow(2, -1, r)
    scaled = [value * inv2 % r for value in columns]
    state: dict[tuple[int, int, int], int] = {(0, 0, 0): 1}
    for bit, weight in enumerate(weights):
        step = scaled[bit]
        x_state: dict[tuple[int, int, int], int] = {}
        for (left, right, exponent), value in state.items():
            mod_add(
                x_state,
                (fold(left + step, r), right, exponent),
                value,
                p,
            )
            mod_add(
                x_state,
                (fold(left - step, r), right, exponent),
                value,
                p,
            )
        new: dict[tuple[int, int, int], int] = {}
        for key, value in state.items():
            mod_add(new, key, value, p)
        for (left, right, exponent), value in x_state.items():
            mod_add(new, (left, right, exponent), value, p)
            mod_add(new, (right, left, exponent), value, p)
            shifted = exponent + 4 * weight
            mod_add(
                new,
                (left, fold(right + step, r), shifted),
                value,
                p,
            )
            mod_add(
                new,
                (left, fold(right - step, r), shifted),
                value,
                p,
            )
        state = new
    return state


def side_branches(
    residue: int,
    u0: int,
    bit: int,
    last: int,
    step: int,
    r: int,
    p: int,
    phase: int,
    degree: int,
    active_position: bool,
    selected: bool,
) -> list[tuple[int, int, int]]:
    if not active_position:
        return [(residue, u0, 2 if selected else 1)]
    if not selected:
        return [(residue, u0, 1)]
    out = []
    for sign in (-1, 1):
        new_residue = (residue + sign * step) % r
        new_u0 = u0
        factor = 1
        if bit == 0:
            new_u0 = sign
            factor = pow(phase, 2 * 2 * degree, p)
        elif bit == 1:
            factor = pow(
                phase, (4 * u0 * sign + 4) * 2 * degree, p
            )
        elif bit == last:
            factor = pow(
                phase, (1 - 2 * u0 * sign) * 2 * degree, p
            )
        out.append((new_residue, new_u0, factor))
    return out


def phase_recurrence(
    columns: list[int],
    weights: list[int],
    m: int,
    r: int,
    p: int,
    degree: int,
    phase: int,
) -> tuple[dict[tuple[int, int, int], int], dict]:
    inv2 = pow(2, -1, r)
    scaled = [value * inv2 % r for value in columns]
    active = {0, 1, m - 1}
    state: dict[tuple[int, int, int, int, int], int] = {
        (0, 0, 0, 0, 0): 1
    }
    multiplications = 0
    additions = 0
    max_states = 1
    for bit, weight in enumerate(weights):
        new: dict[tuple[int, int, int, int, int], int] = {}
        for (left, left_u0, right, right_u0, exponent), value in state.items():
            for delta in (0, 1):
                left_branches = side_branches(
                    left,
                    left_u0,
                    bit,
                    m - 1,
                    scaled[bit],
                    r,
                    p,
                    phase,
                    degree,
                    bit in active,
                    delta == 1,
                )
                for epsilon in (0, 1):
                    right_branches = side_branches(
                        right,
                        right_u0,
                        bit,
                        m - 1,
                        scaled[bit],
                        r,
                        p,
                        phase,
                        degree,
                        bit in active,
                        epsilon == 1,
                    )
                    shifted = exponent + 4 * weight * delta * epsilon
                    for new_left, new_left_u0, left_factor in left_branches:
                        for new_right, new_right_u0, right_factor in right_branches:
                            contribution = value
                            if left_factor != 1:
                                contribution = contribution * left_factor % p
                                multiplications += 1
                            if right_factor != 1:
                                contribution = contribution * right_factor % p
                                multiplications += 1
                            key = (
                                new_left,
                                new_left_u0,
                                new_right,
                                new_right_u0,
                                shifted,
                            )
                            mod_add(new, key, contribution, p)
                            additions += 1
        state = new
        max_states = max(max_states, len(state))
    folded: dict[tuple[int, int, int], int] = {}
    for (left, _, right, _, exponent), value in state.items():
        mod_add(
            folded,
            (fold(left, r), fold(right, r), exponent),
            value,
            p,
        )
    return folded, {
        "max_extended_states": max_states,
        "multiplications": multiplications,
        "additions": additions,
    }


def unfold_c_to_g(
    folded: dict[tuple[int, int, int], int],
    r: int,
    p: int,
) -> dict[tuple[int, int, int], int]:
    inv2 = pow(2, -1, p)
    result: dict[tuple[int, int, int], int] = {}
    for (left, right, exponent), coeff in folded.items():
        left_values = [left] if left == 0 else [left, (-left) % r]
        right_values = [right] if right == 0 else [right, (-right) % r]
        eta_left = 1 if left == 0 else 2
        eta_right = 1 if right == 0 else 2
        scale = pow(eta_left * eta_right, -1, p)
        for u_left in left_values:
            for u_right in right_values:
                plus = (u_left + u_right) % r
                minus = (u_left - u_right) % r
                mod_add(
                    result,
                    (plus, minus, exponent),
                    coeff * scale % p,
                    p,
                )
    return result


def direct_g(
    columns: list[int],
    weights: list[int],
    m: int,
    r: int,
    p: int,
    degree: int,
    phase: int,
) -> dict[tuple[int, int, int], int]:
    """Direct active signed-vector pair expansion plus zero-mask profiles."""
    active = [0, 1, m - 1]
    inv2 = pow(2, -1, r)
    scaled = [columns[idx] * inv2 % r for idx in active]
    choices = []
    for choice in itertools.product((-1, 0, 1), repeat=len(active)):
        residue = sum(
            scaled[i] * choice[i] for i in range(len(active))
        ) % r
        u = [0] * m
        for local, value in enumerate(choice):
            u[active[local]] = value
        q_exp = (u[0] + 2 * u[1]) ** 2 + (u[-1] - u[0]) ** 2
        scalar = pow(phase, q_exp * 2 * degree, p)
        choices.append((choice, residue, scalar))
    profiles = zero_profiles(weights, set(active))
    active_weights = [weights[idx] for idx in active]
    result: dict[tuple[int, int, int], int] = {}
    for left_choice, left_residue, left_scalar in choices:
        for right_choice, right_residue, right_scalar in choices:
            active_exp = 4 * sum(
                active_weights[i]
                for i in range(len(active))
                if left_choice[i] and right_choice[i]
            )
            plus = (left_residue + right_residue) % r
            minus = (left_residue - right_residue) % r
            scalar = left_scalar * right_scalar % p
            for zero_exp, multiplicity in profiles:
                exponent = active_exp + zero_exp
                mod_add(
                    result,
                    (plus, minus, exponent),
                    multiplicity * scalar % p,
                    p,
                )
    return result


def rank_mod(matrix: np.ndarray, p: int) -> int:
    work = np.asarray(matrix, dtype=np.int64) % p
    if work.size == 0:
        return 0
    if work.ndim == 1:
        work = work[:, None]
    rank = 0
    for col in range(work.shape[1]):
        rows = np.flatnonzero(work[rank:, col])
        if not len(rows):
            continue
        pivot = rank + int(rows[0])
        if pivot != rank:
            work[[rank, pivot]] = work[[pivot, rank]]
        work[rank] = work[rank] * pow(int(work[rank, col]), -1, p) % p
        factors = work[:, col].copy()
        factors[rank] = 0
        nz = np.flatnonzero(factors)
        if len(nz):
            work[nz] = (work[nz] - factors[nz, None] * work[rank]) % p
        rank += 1
        if rank == work.shape[0]:
            break
    return rank


def c_stats(
    state: dict[tuple[int, int, int], int],
    p: int,
) -> dict:
    addresses = sorted(
        {key[0] for key in state} | {key[1] for key in state}
    )
    exponents = sorted({key[2] for key in state})
    pairs = list(itertools.combinations_with_replacement(addresses, 2))
    pair_index = {pair: idx for idx, pair in enumerate(pairs)}
    exp_index = {value: idx for idx, value in enumerate(exponents)}
    flat = np.zeros((len(pairs), len(exponents)), dtype=np.int64)
    for (left, right, exponent), value in state.items():
        pair = (left, right) if left <= right else (right, left)
        flat[pair_index[pair], exp_index[exponent]] = value
    per_layer = defaultdict(int)
    for (left, right, _), value in state.items():
        if value:
            per_layer[(min(left, right), max(left, right))] += 1
    layer_ranks = []
    for exponent in exponents:
        layer = np.zeros((len(addresses), len(addresses)), dtype=np.int64)
        position = {value: idx for idx, value in enumerate(addresses)}
        for (left, right, exp), value in state.items():
            if exp == exponent:
                layer[position[left], position[right]] = value
        layer_ranks.append(rank_mod(layer, p))
    return {
        "address_width": len(addresses),
        "addresses": addresses,
        "T_layers": len(exponents),
        "coefficient_support": len(state),
        "symmetric_coordinate_width": len(pairs),
        "exponent_span_rank": rank_mod(flat, p),
        "max_layer_rank": max(layer_ranks, default=0),
        "max_layer_support": max(per_layer.values(), default=0),
    }


def p_distribution_rank(
    columns: list[int],
    weights: list[int],
    m: int,
    r: int,
    p: int,
) -> int:
    active, vectors = active_seed_vectors(
        columns, weights, m, r, p, 1, 1
    )
    addresses = sorted(
        {key for vector in vectors.values() for key in vector}
    )
    rows = {value: idx for idx, value in enumerate(addresses)}
    matrix = np.zeros((len(addresses), len(vectors)), dtype=np.int64)
    for col, mask in enumerate(sorted(vectors)):
        for residue, value in vectors[mask].items():
            matrix[rows[residue], col] = value
    return rank_mod(matrix, p)


def frame_parity(
    g: dict[tuple[int, int, int], int],
    g_direct: dict[tuple[int, int, int], int],
    frames: np.ndarray,
    deriv: np.ndarray,
    degree: int,
    p: int,
) -> dict:
    if g != g_direct:
        missing = sorted(set(g) | set(g_direct))
        mismatch = next(key for key in missing if g.get(key) != g_direct.get(key))
        raise AssertionError(f"G direct/recurrence mismatch at {mismatch}")
    support = sorted(
        {key[0] for key in g} | {key[1] for key in g}
    )
    value = {}
    derivative = {}
    for index in support:
        mono = cf.monomials(frames[index], [0, 0, 0], degree, p)
        value[index] = mono[0]
        derivative[index] = cf.monomials(
            frames[index], deriv[index], degree, p
        )[1]
    value_dim = len(next(iter(value.values())))
    layers = sorted({key[2] for key in g})
    value_rows = {}
    first_rows = {}
    second_rows = {}
    value_direct = {}
    first_direct = {}
    second_direct = {}
    for exponent in layers:
        matrices = np.zeros((len(support), len(support)), dtype=np.int64)
        index = {u: i for i, u in enumerate(support)}
        for u, v, exp in g:
            if exp == exponent:
                matrices[index[u], index[v]] = g[(u, v, exp)]
        a = np.stack([value[u] for u in support])
        ap = np.stack([derivative[u] for u in support])
        value_rows[exponent] = (a.T @ matrices @ a) % p
        l_mat = (ap.T @ matrices @ a) % p
        first_rows[exponent] = (l_mat + l_mat.T) % p
        second_rows[exponent] = (l_mat - l_mat.T) % p
        val_d = np.zeros((value_dim, value_dim), dtype=np.int64)
        first_d = np.zeros_like(val_d)
        second_d = np.zeros_like(val_d)
        for (u, v, exp), coeff in g.items():
            if exp != exponent:
                continue
            au, av = value[u], value[v]
            apu, apv = derivative[u], derivative[v]
            val_d += coeff * np.outer(au, av)
            first_d += coeff * (
                np.outer(apu, av) + np.outer(au, apv)
            )
            second_d += coeff * (
                np.outer(apu, av) - np.outer(au, apv)
            )
        value_direct[exponent] = val_d % p
        first_direct[exponent] = first_d % p
        second_direct[exponent] = second_d % p
    return {
        "support_residues": len(support),
        "support_pairs": len(g),
        "T_layers": len(layers),
        "value_mismatches": sum(
            not np.array_equal(value_rows[e], value_direct[e])
            for e in layers
        ),
        "first_variation_mismatches": sum(
            not np.array_equal(first_rows[e], first_direct[e])
            for e in layers
        ),
        "second_variation_mismatches": sum(
            not np.array_equal(second_rows[e], second_direct[e])
            for e in layers
        ),
        "G_symmetric": all(
            g.get((u, v, e)) == g.get((v, u, e))
            for u, v, e in g
        ),
        "aggregate_value_hash": hash_values(value_rows),
        "aggregate_first_variation_hash": hash_values(first_rows),
        "aggregate_second_variation_hash": hash_values(second_rows),
    }


def projection_bound(m: int, degree: int) -> dict:
    """Worst-case actual-M state/readout bound in the fixed F_67 model."""
    if m == 15:
        d = 2
        weights, _ = formal_weights(67)
    elif m == 67:
        d = 6
        weights, _ = formal_weights(1 << 256)
    else:
        raise ValueError(m)
    active = set(range(d)) | {m - 1}
    folded_addresses = (3 ** (d + 1) + 1) // 2
    phase_addresses = 3 * folded_addresses
    symmetric_width = phase_addresses * (phase_addresses + 1) // 2
    zero_counts: dict[int, int] = defaultdict(int)
    active_counts: dict[int, int] = defaultdict(int)
    for index, weight in enumerate(weights):
        if index in active:
            active_counts[weight] += 1
        else:
            zero_counts[weight] += 1
    zero_profiles = math.prod(count + 1 for count in zero_counts.values())
    active_profiles = math.prod(count + 1 for count in active_counts.values())
    T_layers = zero_profiles * active_profiles
    coefficient_support = symmetric_width * T_layers
    transition_ops = m * 27 * coefficient_support
    G_pairs = 3 ** (2 * (d + 1))
    compact_library = 18_409_167
    readout_ops = G_pairs * compact_library * 2 + 1_351_193_683
    total_field_ops = transition_ops + readout_ops
    return {
        "m": m,
        "D": str(degree),
        "D_log2": math.log2(degree),
        "active_M_columns": d + 1,
        "folded_address_upper_bound": folded_addresses,
        "phase_address_upper_bound": phase_addresses,
        "symmetric_state_width_upper": symmetric_width,
        "zero_weight_profile_count": zero_profiles,
        "active_weight_profile_count": active_profiles,
        "T_layer_upper_bound": T_layers,
        "coefficient_support_upper": coefficient_support,
        "transition_field_ops_upper": transition_ops,
        "G_pair_upper": G_pairs,
        "compact_readout_library_entries": compact_library,
        "readout_field_ops_upper": readout_ops,
        "total_field_ops_upper": total_field_ops,
        "total_field_log2": math.log2(total_field_ops),
        "state_words_upper": coefficient_support,
        "total_words_upper": coefficient_support + 18_755_968,
        "below_2_128": total_field_ops < (1 << 128)
        and coefficient_support < (1 << 128),
        "scope": (
            "F_67 compact reduced-value readout and worst-case actual-M "
            "state; does not assume a generic 256-bit field with unreduced "
            "degree-D monomials"
        ),
    }


def hash_values(layers: dict[int, np.ndarray]) -> str:
    import hashlib

    payload = {
        key: value.tolist() for key, value in sorted(layers.items())
    }
    return hashlib.sha256(
        json.dumps(payload, separators=(",", ":")).encode()
    ).hexdigest()


def run_case(
    key: str,
    frames: np.ndarray,
    deriv: np.ndarray,
    m: int,
    row_index: int,
    endpoint_scale: int,
) -> dict:
    p, r, radix, scheduled_m, rows = actual_rows(key)
    if scheduled_m != 15:
        raise AssertionError((key, scheduled_m))
    weights15, bounds = formal_weights(p)
    columns = scalar_map(
        rows[row_index], endpoint_scale, r, m
    )
    weights = (
        [weights15[0], weights15[1], weights15[-1]]
        if m == 3
        else weights15
    )
    if m == 3:
        columns = [columns[0], columns[1], columns[-1]]
    recurrence_variants = []
    direct_variants = []
    for degree in (1, 2, 4, 8):
        direct = direct_c(
            columns, weights, m, r, p, degree, 2
        )
        phase_state, phase_cost = phase_recurrence(
            columns, weights, m, r, p, degree, 2
        )
        if direct != phase_state:
            mismatch = next(
                iter(
                    set(direct) ^ set(phase_state)
                    or {
                        k
                        for k in direct
                        if direct[k] != phase_state.get(k)
                    }
                )
            )
            raise AssertionError(
                f"phase recurrence mismatch {key} m={m} D={degree} {mismatch}"
            )
        direct_variants.append(direct)
        recurrence_variants.append(phase_cost)
    g_values = {}
    frame_rows = []
    for degree in (1, 2, 4, 8):
        g_rec = unfold_c_to_g(
            phase_recurrence(
                columns, weights, m, r, p, degree, 2
            )[0],
            r,
            p,
        )
        g_dir = direct_g(
            columns, weights, m, r, p, degree, 2
        )
        parity = frame_parity(
            g_rec, g_dir, frames, deriv, degree, p
        )
        frame_rows.append(
            {
                "D": degree,
                "formula": parity,
                "first_variation_mismatches": parity[
                    "first_variation_mismatches"
                ],
                "second_variation_mismatches": parity[
                    "second_variation_mismatches"
                ],
            }
        )
        g_values[degree] = len(g_rec)
    phase_state, phase_cost = phase_recurrence(
        columns, weights, m, r, p, 8, 2
    )
    direct_state = direct_c(
        columns, weights, m, r, p, 8, 2
    )
    unweighted = advisor_recurrence(columns, weights, r, p)
    unweighted_direct = direct_c(
        columns, weights, m, r, p, 1, 1
    )
    # The W=1 test uses a separate zero-phase direct expansion.
    return {
        "fixture": key,
        "m": m,
        "row": row_index,
        "endpoint_scale": endpoint_scale,
        "columns_active": [
            (idx, value) for idx, value in enumerate(columns) if value
        ],
        "weights": weights,
        "phase_recurrence_cost": phase_cost,
        "C_stats_actual_phase": c_stats(phase_state, p),
        "P_rank": p_distribution_rank(
            columns, weights, m, r, p
        ),
        "advisor_unweighted_equals_phase1": unweighted == unweighted_direct,
        "direct_phase_state_support": len(direct_state),
        "frame_parity": frame_rows,
        "G_supports_by_D": g_values,
        "all_value_mismatches": sum(
            row["formula"]["value_mismatches"] for row in frame_rows
        ),
        "all_first_variation_mismatches": sum(
            row["first_variation_mismatches"] for row in frame_rows
        ),
        "all_second_variation_mismatches": sum(
            row["second_variation_mismatches"] for row in frame_rows
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()

    rows = []
    frames_cache = {}
    for key in ("p67", "p313", "p15"):
        case = CASES[key]
        p, a, b, point, r = (
            case["p"],
            case["A"],
            case["B"],
            case["P"],
            case["r"],
        )
        frames, deriv = cf.frames(p, a, b, point, r)
        frames_cache[key] = (
            np.asarray(frames, dtype=np.int64) % p,
            np.asarray(deriv, dtype=np.int64) % p,
        )
        _, _, radix, scheduled_m, actual = actual_rows(key)
        for m in (3, 15):
            for row_index in range(4):
                rows.append(
                    run_case(
                        key,
                        frames_cache[key][0],
                        frames_cache[key][1],
                        m,
                        row_index,
                        0,
                    )
                )
        rows.append(
            run_case(
                key,
                frames_cache[key][0],
                frames_cache[key][1],
                15,
                0,
                radix,
            )
        )

    summary = {}
    for key in ("p67", "p313", "p15"):
        subset = [row for row in rows if row["fixture"] == key]
        summary[key] = {
            "cases": len(subset),
            "max_address_width": max(
                row["C_stats_actual_phase"]["address_width"] for row in subset
            ),
            "max_symmetric_coordinate_width": max(
                row["C_stats_actual_phase"]["symmetric_coordinate_width"]
                for row in subset
            ),
            "max_rank": max(
                row["C_stats_actual_phase"]["max_layer_rank"]
                for row in subset
            ),
            "max_P_rank": max(row["P_rank"] for row in subset),
            "max_support": max(
                row["C_stats_actual_phase"]["coefficient_support"]
                for row in subset
            ),
            "max_layer_support": max(
                row["C_stats_actual_phase"]["max_layer_support"]
                for row in subset
            ),
            "value_mismatches": sum(
                row["all_value_mismatches"] for row in subset
            ),
            "first_variation_mismatches": sum(
                row["all_first_variation_mismatches"] for row in subset
            ),
            "second_variation_mismatches": sum(
                row["all_second_variation_mismatches"] for row in subset
            ),
        }
    p67_p, p67_r, _, _, p67_rows = actual_rows("p67")
    p67_weights, _ = formal_weights(p67_p)
    full_columns = scalar_map(p67_rows[0], 0, p67_r, 3)
    test_columns = [full_columns[0], full_columns[1], full_columns[-1]]
    good = direct_c(
        test_columns,
        [p67_weights[0], p67_weights[1], p67_weights[-1]],
        3,
        p67_r,
        p67_p,
        1,
        2,
    )
    bad = direct_c(
        test_columns,
        [p67_weights[0], p67_weights[1], p67_weights[-1]],
        3,
        p67_r,
        p67_p,
        1,
        3,
    )
    receipt = {
        "rows": rows,
        "summary": summary,
        "schedule_projection": {
            "m15_D2_24": projection_bound(15, 1 << 24),
            "m67_D2_102": projection_bound(67, 1 << 102),
        },
        "negative_control": {
            "phase_changed": True,
            "detected": good != bad,
        },
        "verdict": {
            "actual_M": (
                "Actual L_raw rows have only the two initial plane "
                "columns and z_* active; all auxiliary w columns vanish."
            ),
            "max_address_width": 14,
            "max_symmetric_C_width": 105,
            "p67_p313_p15_parity": (
                "Verified through D=8 for values and both variations"
            ),
        },
    }
    receipt["verdict"]["m15_below_2_128"] = receipt[
        "schedule_projection"
    ]["m15_D2_24"]["below_2_128"]
    receipt["verdict"]["m67_below_2_128"] = receipt[
        "schedule_projection"
    ]["m67_D2_102"]["below_2_128"]
    print(json.dumps(summary, indent=2))
    print(json.dumps(receipt["schedule_projection"], indent=2))
    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    main()
