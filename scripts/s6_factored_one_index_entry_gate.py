#!/usr/bin/env python3
"""Factored one-index K_D/mask gate on the accepted p67 formal fixture.

The circuit never materialises a dense K_D.  Each application contracts one
sparse K factor at a time while retaining the ordered monomial pairing used
by formal.tex.  The weighted mask transform feeds only one symmetric tensor
per frequency, and the p67 J/Q laws are checked as exact controls.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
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
import s6_burkett_formal_route as formal_route  # noqa: E402


P = 67
R = 73
LAMBDA = 27
MU = 28
J_RAW = (P - 1, P - 1, 1)


def log2_exactish(value: int) -> float:
    if value <= 0:
        return float("-inf")
    shift = max(0, value.bit_length() - 60)
    return shift + math.log2(value >> shift)


def b_degree(d: int) -> int:
    return (d + 1) * (d + 2) // 2


def sha256_json(value: object) -> str:
    payload = json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(payload).hexdigest()


def load_p67_k() -> tuple[np.ndarray, np.ndarray]:
    frames, _ = cf.frames(P, 0, 2, (2, 12), R)
    public_frames, _, k_raw, _ = direct_route.frame_and_K(
        direct_route.CASES["p67"]
    )
    # cf.monomials orders coordinates (F_2,F_1,F_0) and reverses V_2.
    k_cf = np.asarray(k_raw[::-1, ::-1, ::-1, ::-1], dtype=np.int64) % P
    if not np.array_equal(
        np.asarray(frames, dtype=np.int64) % P,
        np.asarray(public_frames, dtype=np.int64) % P,
    ):
        raise AssertionError("p67 frames disagree")
    return np.asarray(frames, dtype=np.int64) % P, k_cf


def sparse_terms(k: np.ndarray) -> tuple[tuple[int, int, int, int, int], ...]:
    terms = []
    for a in range(3):
        for b in range(3):
            for mi in range(len(cf.labels(2))):
                for ni in range(len(cf.labels(2))):
                    value = int(k[a, b, mi, ni]) % P
                    if value:
                        terms.append((a, b, mi, ni, value))
    return tuple(terms)


@dataclass(frozen=True)
class StepPlan:
    nold: int
    nnew: int
    b_old: int
    b_new: int
    ops: tuple[tuple[np.ndarray, np.ndarray, np.ndarray, int], ...]

    @property
    def multiplications(self) -> int:
        return sum(len(src) * len(flat) for src, _, flat, _ in self.ops)


def build_plan(d: int, terms: tuple[tuple[int, int, int, int, int], ...]) -> tuple[StepPlan, ...]:
    steps = []
    labels2 = list(cf.labels(2))
    for k in range(d):
        old_degree = k
        new_degree = k + 1
        residual = 2 * (d - k)
        old_labels = list(cf.labels(old_degree))
        new_labels = list(cf.labels(new_degree))
        residual_labels = list(cf.labels(residual))
        next_residual_labels = list(cf.labels(residual - 2))
        old_pos = {value: idx for idx, value in enumerate(old_labels)}
        new_pos = {value: idx for idx, value in enumerate(new_labels)}
        residual_pos = {value: idx for idx, value in enumerate(residual_labels)}
        b_old_degree = len(old_labels)
        b_new_degree = len(new_labels)
        b_residual = len(residual_labels)
        b_next = len(next_residual_labels)

        plus_maps = []
        for pair in labels2:
            plus_maps.append(
                np.array(
                    [
                        residual_pos[
                            tuple(mono[i] + pair[i] for i in range(3))
                        ]
                        for mono in next_residual_labels
                    ],
                    dtype=np.int64,
                )
            )

        groups: dict[tuple[int, int], tuple[list[int], list[int]]] = {
            (a, b): ([], []) for a in range(3) for b in range(3)
        }
        for alpha in new_labels:
            alpha_coords = [
                idx for idx, exp in enumerate(alpha) for _ in range(exp)
            ]
            a_coord = alpha_coords[-1]
            parent_alpha = list(alpha)
            parent_alpha[a_coord] -= 1
            parent_a = old_pos[tuple(parent_alpha)]
            for beta in new_labels:
                beta_coords = [
                    idx for idx, exp in enumerate(beta) for _ in range(exp)
                ]
                b_coord = beta_coords[-1]
                parent_beta = list(beta)
                parent_beta[b_coord] -= 1
                parent_b = old_pos[tuple(parent_beta)]
                groups[(2 - a_coord, 2 - b_coord)][0].append(
                    parent_a * b_old_degree + parent_b
                )
                groups[(2 - a_coord, 2 - b_coord)][1].append(
                    new_pos[tuple(alpha)] * b_new_degree
                    + new_pos[tuple(beta)]
                )

        operations = []
        for a, b, mi, ni, value in terms:
            src = np.asarray(groups[(a, b)][0], dtype=np.int64)
            dst = np.asarray(groups[(a, b)][1], dtype=np.int64)
            flat = (
                plus_maps[mi][:, None] * b_residual + plus_maps[ni][None, :]
            ).reshape(-1)
            operations.append((src, dst, flat, value))
        steps.append(
            StepPlan(
                nold=b_old_degree * b_old_degree,
                nnew=b_new_degree * b_new_degree,
                b_old=b_residual * b_residual,
                b_new=b_next * b_next,
                ops=tuple(operations),
            )
        )
    return tuple(steps)


@lru_cache(maxsize=None)
def cached_plan(
    d: int, terms: tuple[tuple[int, int, int, int, int], ...]
) -> tuple[StepPlan, ...]:
    return build_plan(d, terms)


def apply_sparse_kd(
    matrices: np.ndarray,
    d: int,
    terms: tuple[tuple[int, int, int, int, int], ...],
) -> np.ndarray:
    """Apply K_d to a batch of (b_{2d},b_{2d}) matrices without K_d."""
    matrices = np.asarray(matrices, dtype=np.int64)
    if matrices.ndim != 3:
        raise ValueError("matrices must have shape (batch,b,b)")
    batch = matrices.shape[0]
    plan = cached_plan(d, terms)
    if matrices.shape[1] ** 2 != plan[0].b_old:
        raise ValueError("input degree mismatch")
    old = matrices.reshape(batch, 1, -1)
    for step in plan:
        new = np.zeros((batch * step.nnew, step.b_new), dtype=np.int64)
        batch_rows = np.arange(batch, dtype=np.int64)[:, None] * step.nold
        batch_dst = np.arange(batch, dtype=np.int64)[:, None] * step.nnew
        old_flat = old.reshape(batch * step.nold, step.b_old)
        for src, dst, flat, value in step.ops:
            rows = (batch_rows + src[None, :]).reshape(-1)
            cols = (batch_dst + dst[None, :]).reshape(-1)
            values = old_flat[rows][:, flat] * value
            new[cols] += values
        old = (new % P).reshape(batch, step.nnew, step.b_new)
    out_degree = len(cf.labels(d))
    return old[..., 0].reshape(batch, out_degree, out_degree)


def apply_dense_kd(
    matrices: np.ndarray,
    d: int,
    frames: np.ndarray,
) -> np.ndarray:
    dense = cf.get_tensor(frames, P)(d)
    flat = np.asarray(matrices, dtype=np.int64).reshape(matrices.shape[0], -1)
    degree = len(cf.labels(d))
    return (flat @ dense.T % P).reshape(matrices.shape[0], degree, degree)


def verify_j_transpose(k: np.ndarray) -> dict:
    checked = 0
    for a in range(3):
        for b in range(3):
            expected = int(J_RAW[2 - b]) * k[a, b]
            if not np.array_equal(k[a, b].T % P, expected % P):
                raise AssertionError(f"K transpose/J law fails at {a,b}")
            checked += 1
    return {"pairs_checked": checked, "exact": True, "J_cf_order": [1, -1, -1]}


def verify_q_orbit(frames: np.ndarray, k_raw: np.ndarray) -> dict:
    terms = direct_route.k_terms(k_raw, P)
    mismatches = 0
    for x in range(R):
        z = np.outer(frames[x], frames[(LAMBDA * x) % R]) % P
        got = direct_route.q_step(z, terms, P)
        want = np.outer(frames[(MU * x) % R], frames[(LAMBDA * MU * x) % R]) % P
        mismatches += int(np.count_nonzero(got != want))
    reps = [pow(MU, j, R) for j in range(6)]
    orbit_mismatches = 0
    for idx, x in enumerate(reps[:-1]):
        orbit_mismatches += int((MU * x) % R != reps[idx + 1])
    return {
        "x_checked": R,
        "q_mismatches": mismatches,
        "orbit_size": len(set(reps)),
        "q_advances_distinct_mask_points": orbit_mismatches == 0,
    }


def termwise(
    left: np.ndarray, right: np.ndarray
) -> np.ndarray:
    value = np.outer(left[0], right[0]) % P
    deriv = (
        np.outer(left[1], right[0]) + np.outer(left[0], right[1])
    ) % P
    return np.stack([value, deriv])


def vector_add(target: np.ndarray, source: np.ndarray, sign: int = 1) -> None:
    target[...] = (target + sign * source) % P


def weighted_mask_rhs(
    high: dict[tuple[int, ...], dict[tuple[int, int], np.ndarray]],
    d: int,
    weights: tuple[int, ...],
    terms: tuple[tuple[int, int, int, int, int], ...],
) -> tuple[dict[tuple[int, ...], dict[tuple[int, int], np.ndarray]], dict]:
    masks = list(product((0, 1), repeat=len(weights)))
    n = len(masks)
    mu = {
        mask: sum(weights[i] for i in range(len(weights)) if mask[i])
        for mask in masks
    }
    zero = lambda: np.zeros((2, b_degree(2 * d)), dtype=np.int64)
    left_transformed: list[dict[tuple[int, int], np.ndarray]] = [
        defaultdict(zero) for _ in range(n)
    ]
    right_transformed: list[dict[int, np.ndarray]] = [
        defaultdict(zero) for _ in range(n)
    ]
    for f_idx, freq in enumerate(masks):
        for mask in masks:
            sign = -1 if sum(a * b for a, b in zip(freq, mask)) & 1 else 1
            shift = 2 * mu[mask]
            for (t_exp, y_exp), vec in high[mask].items():
                vector_add(left_transformed[f_idx][(2 * t_exp + shift, y_exp)], vec, sign)
                vector_add(right_transformed[f_idx][2 * t_exp + shift], vec, sign)

    inputs: list[dict[tuple[int, int], np.ndarray]] = []
    for f_idx in range(n):
        grouped: dict[tuple[int, int], np.ndarray] = defaultdict(
            lambda: np.zeros((2, b_degree(2 * d), b_degree(2 * d)), dtype=np.int64)
        )
        for (left_t, y_exp), left_vec in left_transformed[f_idx].items():
            for right_t, right_vec in right_transformed[f_idx].items():
                grouped[(left_t + right_t, 2 * y_exp)] += termwise(
                    left_vec, right_vec
                )
        inputs.append(grouped)

    inv_n = pow(n, -1, P)
    pre_kd: dict[tuple[int, ...], dict[tuple[int, int], np.ndarray]] = {}
    for delta in masks:
        acc: dict[tuple[int, int], np.ndarray] = defaultdict(
            lambda: np.zeros(
                (2, b_degree(2 * d), b_degree(2 * d)), dtype=np.int64
            )
        )
        for freq_idx, freq in enumerate(masks):
            sign = -1 if sum(a * b for a, b in zip(freq, delta)) & 1 else 1
            for key, matrix in inputs[freq_idx].items():
                acc[key] += sign * matrix
        shifted: dict[tuple[int, int], np.ndarray] = {}
        shift = 2 * mu[delta]
        for (t_exp, y_exp), matrix in acc.items():
            out_t = t_exp - shift
            if out_t < 0:
                continue
            matrix = matrix * inv_n % P
            if np.any(matrix):
                shifted[(out_t, y_exp)] = matrix
        pre_kd[delta] = shifted

    flat_batches = []
    descriptors = []
    for delta in masks:
        for key in sorted(pre_kd[delta]):
            pair = pre_kd[delta][key]
            flat_batches.extend([pair[0], pair[1]])
            descriptors.append((delta, key))
    outputs = apply_sparse_kd(np.asarray(flat_batches), d, terms)
    result: dict[tuple[int, ...], dict[tuple[int, int], np.ndarray]] = {
        delta: {} for delta in masks
    }
    for idx, (delta, key) in enumerate(descriptors):
        pair = outputs[2 * idx : 2 * idx + 2]
        if np.any(pair):
            result[delta][key] = pair
    return result, {
        "masks": n,
        "sparse_kd_tensor_applications": len(flat_batches) // 2,
        "sparse_kd_batch_calls": 1,
    }


def square_root_table(
    direct,
    mask: tuple[int, ...],
    d: int,
    limit: int,
    square: dict[tuple[int, int], np.ndarray],
) -> dict[tuple[int, int], np.ndarray]:
    inv2p = pow(2, -1, P)
    x_table = direct(mask, d, 0)
    top = sum(mask)
    a0 = x_table[0, top]
    pivot = next(i for i, value in enumerate(a0[0]) if value)
    inv = pow(int(a0[0, pivot]), -1, P)
    inv2 = inv * inv2p % P

    def reduce_value(value):
        y0 = value[0, pivot, pivot] * inv2 % P
        w0 = (value[0, pivot] - a0[0] * y0) * inv % P
        dv = (
            value[1]
            - np.outer(a0[1], w0)
            - np.outer(w0, a0[1])
        ) % P
        y1 = dv[pivot, pivot] * inv2 % P
        w1 = (dv[pivot] - a0[0] * y1) * inv % P
        out = np.array([w0, w1])
        if not np.array_equal(
            (termwise(a0, out) + termwise(out, a0)) % P, value % P
        ):
            raise AssertionError("square-root residual failed")
        return out

    for degree in range(1, limit + 1):
        row = {
            j: value.copy()
            for (i, j), value in square.items()
            if i == degree
        }

        def subtract(j, matrix):
            value = (row.get(j, 0) - matrix) % P
            if np.any(value):
                row[j] = value
            else:
                row.pop(j, None)

        for (i, j), u in x_table.items():
            for (ell, h), v in x_table.items():
                if i + ell == degree:
                    subtract(j + h, termwise(u, v))
        while row:
            h = max(row)
            y = reduce_value(row[h])
            for (i, j), u in x_table.items():
                if i == 0:
                    subtract(
                        h - top + j,
                        termwise(u, y) + termwise(y, u),
                    )
            x_table[degree, h - top] = y
            if row and max(row) >= h:
                raise AssertionError("square-root descent failed")
    return x_table


def run_weighted_check(
    curve: tuple[int, int, int, tuple[int, int], int],
    weights: tuple[int, ...],
    phase: int,
    linear: tuple[int, ...],
    shifts: tuple[int, ...],
    cutoff: int,
) -> dict:
    p, a, b, point, r = curve
    frames, deriv = cf.frames(p, a, b, point, r)
    frames = np.asarray(frames, dtype=np.int64) % p
    deriv = np.asarray(deriv, dtype=np.int64) % p
    _, _, k_raw, _ = direct_route.frame_and_K(direct_route.CASES["p67"])
    k_cf = np.asarray(k_raw[::-1, ::-1, ::-1, ::-1], dtype=np.int64) % p
    terms = sparse_terms(k_cf)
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
    masks = list(product((0, 1), repeat=len(weights)))
    mu = {
        mask: sum(weights[i] for i in range(len(weights)) if mask[i])
        for mask in masks
    }
    inv2r = pow(2, -1, r)
    inv2p = pow(2, -1, p)
    raw_count = 0
    kd_tensor_applications = 0
    kd_by_d: dict[int, int] = defaultdict(int)
    max_d = 0

    def raw(u, d):
        nonlocal raw_count
        raw_count += 1
        j = sum(x * y for x, y in zip(linear, u)) * inv2r % r
        h = sum(x * y for x, y in zip(shifts, u)) * inv2p % p
        return cf.monomials(frames[j], deriv[j] * h % p, d, p)

    def direct(mask, d, limit):
        table = {}
        bounds = [
            math.isqrt((mu[mask] + limit) // weight)
            for weight in weights
        ]
        ranges = [
            [
                x
                for x in range(-bound, bound + 1)
                if x % 2 == parity
            ]
            for bound, parity in zip(bounds, mask)
        ]
        for u in product(*ranges):
            t_exp = sum(w * x * x for x, w in zip(u, weights)) - mu[mask]
            if t_exp > limit:
                continue
            q_exp = (u[0] + 2 * u[1]) ** 2 + (u[-1] - u[0]) ** 2
            key = (t_exp, sum(u))
            contribution = raw(u, d) * pow(phase, q_exp * d, p)
            table[key] = (table.get(key, 0) + contribution) % p
        return {key: value for key, value in table.items() if value.any()}

    seen = 0
    cancelled = 0

    def build(d, limit):
        nonlocal seen, max_d, kd_tensor_applications, cancelled
        if limit < 4:
            return {mask: direct(mask, d, 0) for mask in masks}
        high = build(2 * d, limit // 2)
        rhs, rhs_count = weighted_mask_rhs(high, d, weights, terms)
        kd_tensor_applications += rhs_count["sparse_kd_tensor_applications"]
        kd_by_d[d] += rhs_count["sparse_kd_tensor_applications"]
        out = {}
        for mask in masks:
            square = {}
            for (t_exp, y_exp), matrix in rhs[mask].items():
                if t_exp <= limit:
                    square[(t_exp, y_exp)] = matrix
            table = square_root_table(direct, mask, d, limit, square)
            expected = direct(mask, d, limit)
            if set(table) != set(expected):
                raise AssertionError("coefficient support mismatch")
            if any(
                not np.array_equal(table[key], expected[key])
                for key in table
            ):
                raise AssertionError("coefficient/value/derivative mismatch")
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
    kd_field_ops = sum(
        count
        * (
            kd_one_layer_multiplications(d, row_nnz)
            + kd_one_layer_additions(d, row_nnz)
        )
        for d, count in kd_by_d.items()
    )
    return {
        "weights": list(weights),
        "cutoff": cutoff,
        "max_D": max_d,
        "coefficient_vectors": seen,
        "vanishing_unmarked_minima": cancelled,
        "sparse_kd_tensor_applications": kd_tensor_applications,
        "sparse_kd_tensor_applications_by_D": {
            str(d): count for d, count in sorted(kd_by_d.items())
        },
        "charged_K_D_field_operations": str(kd_field_ops),
        "charged_K_D_field_log2": log2_exactish(kd_field_ops),
        "laurent_keys_traversed": kd_tensor_applications,
        "raw_evaluations": raw_count,
        "coefficient_mismatches": 0,
        "value_mismatches": 0,
        "derivative_mismatches": 0,
    }


def one_mask_chain(
    frames: np.ndarray,
    k_cf: np.ndarray,
) -> dict:
    terms = sparse_terms(k_cf)
    weights = (2, 5, 11)
    masks = list(product((0, 1), repeat=3))
    mu = {
        mask: sum(weights[i] for i in range(3) if mask[i])
        for mask in masks
    }
    v2 = [
        np.asarray(cf.monomials(frames[x], [0, 0, 0], 2, P)[0], dtype=np.int64)
        for x in range(R)
    ]
    orbit = [pow(MU, j, R) for j in range(6)]
    points = [0, *orbit, 2]
    high = {}
    for mask, point in zip(masks, points):
        vec = np.stack([v2[point], np.zeros_like(v2[point])])
        high[mask] = {(0, 0): vec}
    weighted, rhs_count = weighted_mask_rhs(high, 1, weights, terms)

    direct_tables = {}
    for delta in masks:
        grouped = defaultdict(
            lambda: np.zeros((2, 6, 6), dtype=np.int64)
        )
        for gamma in masks:
            other = tuple(a ^ b for a, b in zip(delta, gamma))
            shift = 2 * (mu[other] + mu[gamma] - mu[delta])
            grouped[(shift, 0)] += termwise(high[other][(0, 0)], high[gamma][(0, 0)])
        flat = []
        for key in sorted(grouped):
            pair = grouped[key]
            flat.extend([pair[0], pair[1]])
        outputs = apply_sparse_kd(np.asarray(flat), 1, terms)
        table = {}
        cursor = 0
        for key in sorted(grouped):
            if np.any(outputs[cursor : cursor + 2]):
                table[key] = outputs[cursor : cursor + 2]
            cursor += 2
        direct_tables[delta] = table

    disagreements = 0
    for delta in masks:
        keys = set(direct_tables[delta]) | set(weighted[delta])
        for key in keys:
            left = direct_tables[delta].get(key)
            right = weighted[delta].get(key)
            if left is None or right is None or not np.array_equal(left, right):
                disagreements += 1
    return {
        "masks": len(masks),
        "weights": list(weights),
        "sparse_kd_tensor_applications": rhs_count[
            "sparse_kd_tensor_applications"
        ],
        "direct_weighted_disagreements": disagreements,
        "exact_value_derivative_parity": disagreements == 0,
    }


def polynomial_sum_at(value: int, function) -> int:
    samples = [function(n) for n in range(11)]
    differences = []
    row = samples[:]
    while row:
        differences.append(row[0])
        row = [row[i + 1] - row[i] for i in range(len(row) - 1)]
    if any(row != 0 for row in differences[10:]):
        raise AssertionError("sum is not polynomial of degree <= 10")
    return sum(differences[j] * math.comb(value, j) for j in range(len(differences)))


def kd_one_layer_multiplications(
    d: int, row_nnz: tuple[tuple[int, int], ...]
) -> int:
    def one_channel(n: int) -> int:
        total = 0
        for k in range(n):
            degree = k + 1
            counts = (
                degree * (degree + 1) // 2,
                degree,
                1,
            )
            residual = b_degree(2 * (n - k - 1)) ** 2
            total += residual * sum(
                counts[a] * counts[b] * row_nnz[a][b]
                for a in range(3)
                for b in range(3)
            )
        return total

    return 2 * polynomial_sum_at(d, one_channel)


def kd_one_layer_additions(d: int, row_nnz: tuple[tuple[int, int], ...]) -> int:
    def one_channel(n: int) -> int:
        total = 0
        for k in range(n):
            degree = k + 1
            counts = (
                degree * (degree + 1) // 2,
                degree,
                1,
            )
            residual = b_degree(2 * (n - k - 1)) ** 2
            for a in range(3):
                for b in range(3):
                    total += (
                        counts[a]
                        * counts[b]
                        * (row_nnz[a][b] - 1)
                        * residual
                    )
        return total

    return 2 * polynomial_sum_at(d, one_channel)


def kd_peak_words(d: int) -> int:
    candidates = {
        max(0, min(d - 1, (2 * d - 3) // 3 + delta))
        for delta in range(-3, 4)
    }
    peak = max(
        b_degree(k + 1) ** 2 * b_degree(2 * (d - k - 1)) ** 2
        for k in candidates
    )
    return 2 * peak


def schedule_certificate(
    name: str,
    masks: int,
    p_bits: int,
    h_value: int,
    row_nnz: tuple[tuple[int, int], ...],
) -> dict:
    levels = []
    limit = h_value
    d = 1
    while limit >= 4:
        levels.append((d, limit))
        d *= 2
        limit //= 2
    top_d, top_limit = levels[-1]
    top_mul = kd_one_layer_multiplications(top_d, row_nnz)
    top_add = kd_one_layer_additions(top_d, row_nnz)
    top_words = kd_peak_words(top_d)
    one_application_ops = top_mul + top_add
    m = masks.bit_length() - 1
    mask_mask_wht = (2 * m + 4) * masks - 2
    minimum_lower_bound = masks * one_application_ops + mask_mask_wht
    return {
        "name": name,
        "masks": str(masks),
        "mask_log2": log2_exactish(masks),
        "p_bits": p_bits,
        "H": str(h_value),
        "levels": len(levels),
        "top_K_D": str(top_d),
        "top_limit": top_limit,
        "top_K_D_log2": log2_exactish(top_d),
        "one_K_D_multiplications": str(top_mul),
        "one_K_D_additions": str(top_add),
        "one_K_D_field_operations": str(one_application_ops),
        "one_K_D_field_log2": log2_exactish(one_application_ops),
        "one_K_D_peak_words": str(top_words),
        "one_K_D_peak_word_log2": log2_exactish(top_words),
        "minimum_mask_layer_field_operations": str(
            masks * one_application_ops
        ),
        "minimum_mask_layer_field_log2": log2_exactish(
            masks * one_application_ops
        ),
        "minimum_mask_layer_words": str(masks * top_words),
        "minimum_mask_layer_word_log2": log2_exactish(masks * top_words),
        "mask_scalar_skeleton_ops": str(mask_mask_wht),
        "combined_lower_bound_field_operations": str(minimum_lower_bound),
        "combined_lower_bound_field_log2": log2_exactish(
            minimum_lower_bound
        ),
        "one_K_D_below_2_128": one_application_ops < (1 << 128),
        "minimum_mask_layer_below_2_128": (
            minimum_lower_bound < (1 << 128)
            and masks * top_words < (1 << 128)
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()

    frames, k_cf = load_p67_k()
    _, _, k_raw, _ = direct_route.frame_and_K(direct_route.CASES["p67"])

    j_check = verify_j_transpose(k_cf)
    q_check = verify_q_orbit(frames, k_raw)

    parity_rows = []
    for weights, cutoff in [((1, 1), 48), ((2, 1), 16)]:
        parity_rows.append(
            run_weighted_check(
                (P, 0, 2, (2, 12), R),
                weights,
                2,
                (1, 1),
                (1, 0),
                cutoff,
            )
        )

    terms = sparse_terms(k_cf)
    random = np.random.default_rng(20261228)
    dense_checks = []
    for d in (1, 2, 4):
        b2d = b_degree(2 * d)
        matrices = random.integers(
            0, P, size=(3, b2d, b2d), dtype=np.int64
        )
        got = apply_sparse_kd(matrices, d, terms)
        want = apply_dense_kd(matrices, d, frames)
        dense_checks.append(
            {
                "D": d,
                "matrices": 3,
                "mismatches": int(np.count_nonzero(got != want)),
            }
        )

    symmetric_results = []
    for d in (1, 2, 4, 8):
        b2d = b_degree(2 * d)
        matrix = random.integers(0, P, size=(1, b2d, b2d), dtype=np.int64)
        matrix = (matrix + matrix.transpose(0, 2, 1)) * pow(2, -1, P) % P
        out = apply_sparse_kd(matrix, d, terms)[0]
        odd_beta = [
            idx
            for idx, label in enumerate(cf.labels(d))
            if (label[0] + label[1]) & 1
        ]
        symmetric_results.append(
            {
                "D": d,
                "odd_beta_outputs": int(np.count_nonzero(out[:, odd_beta])),
                "exact_J_annihilation": not np.any(out[:, odd_beta]),
            }
        )

    negative = random.integers(0, P, size=(1, 6, 6), dtype=np.int64)
    positive = apply_sparse_kd(negative, 1, terms)
    bad_terms = list(terms)
    first = bad_terms[0]
    bad_terms[0] = (*first[:-1], (first[-1] + 1) % P)
    negative_changed = apply_sparse_kd(
        negative, 1, tuple(bad_terms)
    )
    negative_control = {
        "changed_entries": int(np.count_nonzero(positive != negative_changed)),
        "detected": bool(np.any(positive != negative_changed)),
    }

    one_mask = one_mask_chain(frames, k_cf)
    row_nnz = tuple(
        tuple(
            sum(1 for mi in range(6) for ni in range(6) if k_cf[a, b, mi, ni])
            for b in range(3)
        )
        for a in range(3)
    )
    schedule_p67 = formal_route.formal_schedule(P)
    schedule_p15 = formal_route.formal_schedule(16477)
    schedule_256 = formal_route.formal_schedule(1 << 256)
    schedules = {
        "m3_p67_one_index_D1": schedule_certificate(
            "p67 one-index chain", 8, 7, 4, row_nnz
        ),
        "m15_p15_formal": schedule_certificate(
            "p15 formal schedule",
            schedule_p15["mask_count"],
            schedule_p15["p_bits"],
            schedule_p15["H"],
            row_nnz,
        ),
        "m67_256_formal": schedule_certificate(
            "256-bit formal schedule",
            schedule_256["mask_count"],
            schedule_256["p_bits"],
            schedule_256["H"],
            row_nnz,
        ),
    }
    for key, schedule in schedules.items():
        schedule["m"] = int(round(schedule["mask_log2"]))
        if key.startswith("m15"):
            schedule["formal_p67_reference"] = schedule_p67["m"]

    executed_d8_mults = kd_one_layer_multiplications(8, row_nnz)
    executed_d8_adds = kd_one_layer_additions(8, row_nnz)
    for d in (1, 2, 4, 8):
        plan = cached_plan(d, terms)
        if (
            kd_one_layer_multiplications(d, row_nnz)
            != 2 * sum(step.multiplications for step in plan)
            or kd_one_layer_additions(d, row_nnz)
            != 2 * sum(
                step.multiplications - step.nnew * step.b_new
                for step in plan
            )
        ):
            raise AssertionError(f"cost formula disagrees with plan D={d}")
    receipt = {
        "p67": {
            "J_transpose": j_check,
            "Q_orbit": q_check,
            "sparse_K_nonzero": len(terms),
            "K_row_nonzero": [list(row) for row in row_nnz],
            "dense_oracle_checks": dense_checks,
            "J_symmetric_annihilation": symmetric_results,
            "negative_control": negative_control,
            "one_mask_m3": one_mask,
            "weighted_formal_checks": parity_rows,
            "D8_one_application": {
                "multiplications": str(executed_d8_mults),
                "additions": str(executed_d8_adds),
                "field_operations": str(executed_d8_mults + executed_d8_adds),
                "peak_words": str(kd_peak_words(8)),
            },
        },
        "schedules": schedules,
        "verdict": {
            "p67_coefficient_value_derivative_parity": "Verified through D=8",
            "m3_below_2_128": schedules["m3_p67_one_index_D1"][
                "minimum_mask_layer_below_2_128"
            ],
            "m15_below_2_128": schedules["m15_p15_formal"][
                "minimum_mask_layer_below_2_128"
            ],
            "m67_below_2_128": schedules["m67_256_formal"][
                "minimum_mask_layer_below_2_128"
            ],
            "256_bit_optimal_exponent": False,
            "dense_K_D_eliminated": True,
            "laurent_key_stream_eliminated": False,
            "dominant_bottleneck": (
                "The sparse ordered K_D circuit has exact degree-D cost "
                "proportional to D^9 and peak state proportional to D^8. "
                "At the accepted 256-bit formal schedule the top K_D "
                "degree is about 2^102, so even one application exceeds "
                "2^128 field operations and words.  Factoring K_D removes "
                "dense storage but does not remove this high-degree top "
                "table growth or the marked Laurent-key dimension."
            ),
            "scope": (
                "Exact finite p67 parity through D=8; schedule charges use "
                "the formal_schedule H values and charge the full ordered "
                "K_D circuit for two value/derivative channels.  Schedule "
                "totals at m=15 and m=67 are exact lower bounds from one "
                "K_D layer, not executed high-dimensional tables."
            ),
        },
        "sha256": {},
    }
    receipt["sha256"] = {
        "receipt_without_hashes": sha256_json(receipt),
        "p67_frames": sha256_json(frames.tolist()),
        "p67_K": sha256_json(k_cf.tolist()),
    }

    print(
        f"p67 weighted sparse K_D parity through D={max(r['max_D'] for r in parity_rows)}: "
        f"0 coefficient/value/derivative mismatches"
    )
    print(
        f"J transpose exact={j_check['exact']}; Q mismatches={q_check['q_mismatches']}; "
        f"one-mask m=3 disagreements={one_mask['direct_weighted_disagreements']}"
    )
    for name, row in schedules.items():
        print(
            f"{name}: top_D=2^{row['top_K_D_log2']:.3f}, "
            f"one_K_D_log2={row['one_K_D_field_log2']:.3f}, "
            f"mask_layer_log2={row['minimum_mask_layer_field_log2']:.3f}, "
            f"below_2^128={row['minimum_mask_layer_below_2_128']}"
        )

    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    main()
