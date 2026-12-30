#!/usr/bin/env python3
"""Below-sqrt transition gate for the actual Q(Z)/Gamma quotient.

The d9ff021 direct route is treated as the frozen O(r) oracle.  This script
does four things on the actual p67/p313/p15 frames:

1. Replays the exact Q(Z) orbit and Gamma-block decomposition.
2. Searches affine block recurrences of orders 4..16 on the actual 33-vector
   Gamma-orbit contributions and emits exact inconsistency witnesses.
3. Tests direct affine, polynomial-lift, and sparse-unrolled fast transitions
   of the quadratic quotient Z(mu*x)=Q(Z(x)).
4. Builds the exact p67 Q/Gamma -> Laurent-coefficient bridge needed by the
   formal one-index route, and measures the remaining literal key stream.
"""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
CHAIR = ROOT.parent / "majorplayer-chair"
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "artifacts/prime-field-formal-source"))

import check_formal as cf  # noqa: E402
import s5_chain_direct_s_route as oracle  # noqa: E402
import s5_formal_one_index_p67 as formal  # noqa: E402
import s5_fourpoint_matrix_circuit as fp  # noqa: E402


CASES = oracle.CASES
ORDERS = tuple(range(4, 17))
Q_A = {"p67": 6, "p313": 30, "p15": 6}


def sha256_json(value: object) -> str:
    payload = json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(payload).hexdigest()


def _as_2d(a: np.ndarray, p: int) -> np.ndarray:
    out = np.asarray(a, dtype=np.int64) % p
    return out[:, None] if out.ndim == 1 else out


def _calc_dtype(p: int) -> np.dtype:
    # One row update has entries < p and one product < p^2; int32 is safe
    # for the supplied small primes and avoids unnecessary 64-bit traffic.
    return np.dtype(np.int32) if p * p < (1 << 31) else np.dtype(np.int64)


def rref_consistency(a: np.ndarray, b: np.ndarray, p: int) -> dict:
    """Exact rank and consistency of A theta = B over F_p."""
    a = _as_2d(a, p)
    b = _as_2d(b, p)
    m, n = a.shape
    width = b.shape[1]
    dtype = _calc_dtype(p)
    work = np.concatenate([a, b], axis=1).astype(dtype, copy=False)
    rank = 0
    pivots: list[int] = []
    for col in range(n):
        nz = np.flatnonzero(work[rank:, col])
        if not len(nz):
            continue
        pivot = rank + int(nz[0])
        if pivot != rank:
            work[[rank, pivot]] = work[[pivot, rank]]
        work[rank] = work[rank] * pow(int(work[rank, col]), p - 2, p) % p
        # Forward elimination is sufficient for rank and bottom consistency.
        if rank + 1 < m:
            factors = work[rank + 1 :, col].copy()
            nz2 = np.flatnonzero(factors)
            if len(nz2):
                rows = rank + 1 + nz2
                work[rows] = (
                    work[rows] - factors[nz2, None] * work[rank]
                ) % p
        pivots.append(col)
        rank += 1
        if rank == m:
            break
    bottom = work[rank:, n:]
    conflict = np.any(bottom != 0, axis=1) if len(bottom) else np.zeros(0, dtype=bool)
    conflict_rows = int(np.count_nonzero(conflict))
    extra_rank = 0
    if conflict_rows:
        rem = bottom.astype(dtype, copy=True)
        er = 0
        for col in range(width):
            nz = np.flatnonzero(rem[er:, col])
            if not len(nz):
                continue
            pivot = er + int(nz[0])
            if pivot != er:
                rem[[er, pivot]] = rem[[pivot, er]]
            rem[er] = rem[er] * pow(int(rem[er, col]), p - 2, p) % p
            if er + 1 < rem.shape[0]:
                factors = rem[er + 1 :, col].copy()
                nz2 = np.flatnonzero(factors)
                if len(nz2):
                    rows = er + 1 + nz2
                    rem[rows] = (
                        rem[rows] - factors[nz2, None] * rem[er]
                    ) % p
            er += 1
            if er == rem.shape[0]:
                break
        extra_rank = er
    return {
        "rows": int(m),
        "columns": int(n),
        "outputs": int(width),
        "rank_a": int(rank),
        "rank_augmented": int(rank + extra_rank),
        "inconsistent_rows": conflict_rows,
        "consistent": conflict_rows == 0,
        "pivots": pivots,
    }


def rank_mod(a: np.ndarray, p: int) -> int:
    a = _as_2d(a, p)
    a = a.astype(_calc_dtype(p), copy=False)
    rank = 0
    for col in range(a.shape[1]):
        nz = np.flatnonzero(a[rank:, col])
        if not len(nz):
            continue
        pivot = rank + int(nz[0])
        if pivot != rank:
            a[[rank, pivot]] = a[[pivot, rank]]
        a[rank] = a[rank] * pow(int(a[rank, col]), p - 2, p) % p
        factors = a[:, col].copy()
        factors[rank] = 0
        nz2 = np.flatnonzero(factors)
        if len(nz2):
            a[nz2] = (a[nz2] - factors[nz2, None] * a[rank]) % p
        rank += 1
        if rank == a.shape[0]:
            break
    return rank


def det_mod_square(a: np.ndarray, p: int) -> int:
    work = _as_2d(a, p).copy()
    work = work.astype(_calc_dtype(p), copy=False)
    if work.shape[0] != work.shape[1]:
        return 0
    det = 1
    n = work.shape[0]
    for col in range(n):
        nz = np.flatnonzero(work[col:, col])
        if not len(nz):
            return 0
        pivot = col + int(nz[0])
        if pivot != col:
            work[[col, pivot]] = work[[pivot, col]]
            det = (-det) % p
        value = int(work[col, col])
        det = det * value % p
        inv = pow(value, p - 2, p)
        factors = work[col + 1 :, col].copy()
        nz2 = np.flatnonzero(factors)
        if len(nz2):
            rows = col + 1 + nz2
            work[rows] = (
                work[rows] - factors[nz2, None] * work[col]
            ) % p
        work[col] = work[col] * inv % p
    return det


def witness_for_prefix(
    a: np.ndarray, b: np.ndarray, p: int
) -> dict:
    """Return a left-null certificate lambda with lambda^T A=0, lambda^T B!=0."""
    a = _as_2d(a, p)
    b = _as_2d(b, p)
    rows, n = a.shape
    dtype = _calc_dtype(p)
    work = np.concatenate([a, b], axis=1).astype(dtype, copy=False)
    transform = np.eye(rows, dtype=dtype)
    row_ids = list(range(rows))
    rank = 0
    pivots: list[int] = []
    for col in range(n):
        nz = np.flatnonzero(work[rank:, col])
        if not len(nz):
            continue
        pivot = rank + int(nz[0])
        if pivot != rank:
            work[[rank, pivot]] = work[[pivot, rank]]
            transform[[rank, pivot]] = transform[[pivot, rank]]
            row_ids[rank], row_ids[pivot] = row_ids[pivot], row_ids[rank]
        inv = pow(int(work[rank, col]), p - 2, p)
        work[rank] = work[rank] * inv % p
        transform[rank] = transform[rank] * inv % p
        # The conflicting row is below the pivot rank.  Forward elimination
        # leaves exactly the same bottom-row nullspace and transform rows as
        # full Gauss-Jordan elimination, while avoiding updates above rank.
        factors = work[rank + 1 :, col].copy()
        nz2 = np.flatnonzero(factors)
        if len(nz2):
            targets = rank + 1 + nz2
            work[targets] = (
                work[targets] - factors[nz2, None] * work[rank]
            ) % p
            transform[targets] = (
                transform[targets] - factors[nz2, None] * transform[rank]
            ) % p
        pivots.append(col)
        rank += 1
    rhs_bottom = work[rank:, n:]
    conflicted = np.flatnonzero(np.any(rhs_bottom != 0, axis=1))
    if not len(conflicted):
        raise AssertionError("prefix is consistent")
    row = rank + int(conflicted[0])
    lam = transform[row] % p
    left = (lam.astype(np.int64) @ a) % p
    rhs = (lam.astype(np.int64) @ b) % p
    if np.any(left) or not np.any(rhs):
        raise AssertionError("left-null witness failed")
    minor_rows = row_ids[:rank]
    minor = a[minor_rows][:, pivots]
    minor_det = det_mod_square(minor, p)
    if rank and minor_det == 0:
        raise AssertionError("nonzero pivot minor failed")
    nonzero_lam = [
        [int(i), int(lam[i])] for i in np.flatnonzero(lam)
    ]
    nonzero_rhs = [
        [int(i), int(rhs[i])] for i in np.flatnonzero(rhs)
    ]
    return {
        "prefix_rows": int(rows),
        "rank": int(rank),
        "pivot_columns": pivots,
        "minor_det": int(minor_det),
        "lambda_nonzero_count": len(nonzero_lam),
        "lambda_nonzero": nonzero_lam,
        "rhs_nonzero_count": len(nonzero_rhs),
        "rhs_nonzero": nonzero_rhs,
        "certificate_sha256": sha256_json(
            {"lambda": nonzero_lam, "rhs": nonzero_rhs}
        ),
    }


def minimal_inconsistency(
    a: np.ndarray, b: np.ndarray, p: int, include_witness: bool = True
) -> dict:
    full = rref_consistency(a, b, p)
    if full["consistent"]:
        return {**full, "witness": None}
    hi = first_prefix(a, b, p)
    if hi is None:
        raise AssertionError("inconsistent system had no prefix")
    witness = witness_for_prefix(a[:hi], b[:hi], p)
    if len(witness["lambda_nonzero"]) > 256:
        witness = {
            k: v
            for k, v in witness.items()
            if k not in ("lambda_nonzero", "rhs_nonzero")
        }
    return {
        **full,
        "minimal_inconsistent_prefix_rows": int(hi),
        "witness": witness if include_witness else None,
    }


def first_prefix(
    a: np.ndarray, b: np.ndarray, p: int
) -> int | None:
    """Return the first inconsistent prefix length by incremental row reduction."""
    a = _as_2d(a, p)
    b = _as_2d(b, p)
    rows, columns = a.shape
    basis: list[tuple[int, np.ndarray]] = []
    for row_index in range(rows):
        row = np.concatenate([a[row_index], b[row_index]]) % p
        for col, basis_row in basis:
            factor = int(row[col])
            if factor:
                row = (row - factor * basis_row) % p
        nz = np.flatnonzero(row[:columns])
        if len(nz):
            col = int(nz[0])
            inv = pow(int(row[col]), p - 2, p)
            basis.append((col, row * inv % p))
        elif np.any(row[columns:]):
            return row_index + 1
    return None


def _strip_wide_witness(witness: dict) -> dict:
    if len(witness["lambda_nonzero"]) > 256:
        return {
            key: value
            for key, value in witness.items()
            if key not in ("lambda_nonzero", "rhs_nonzero")
        }
    return witness


def rref_and_first_inconsistency(
    a: np.ndarray, b: np.ndarray, p: int
) -> tuple[dict, dict]:
    """Compute full rank data and the first witness with one prefix scan."""
    a = _as_2d(a, p)
    b = _as_2d(b, p)
    full = rref_consistency(a, b, p)
    prefix = first_prefix(a, b, p)
    if prefix is None:
        return full, {**full, "witness": None}
    witness = _strip_wide_witness(witness_for_prefix(a[:prefix], b[:prefix], p))
    first = {
        **full,
        "minimal_inconsistent_prefix_rows": int(prefix),
        "witness": witness,
    }
    return full, first


def first_inconsistency(
    a: np.ndarray, b: np.ndarray, p: int
) -> dict:
    """Prefix-only obstruction check for the direct-Q scans."""
    a = _as_2d(a, p)
    b = _as_2d(b, p)
    prefix = first_prefix(a, b, p)
    if prefix is None:
        return {**rref_consistency(a, b, p), "witness": None}
    hi = prefix
    witness = witness_for_prefix(a[:hi], b[:hi], p)
    witness = _strip_wide_witness(witness)
    return {
        "rows": int(a.shape[0]),
        "columns": int(a.shape[1]),
        "outputs": int(b.shape[1]),
        "rank_a": int(witness["rank"]),
        "rank_augmented": int(witness["rank"] + 1),
        "consistent": False,
        "inconsistent_rows": None,
        "minimal_inconsistent_prefix_rows": int(hi),
        "witness": witness,
    }


def affine_system(rows: np.ndarray, order: int, p: int) -> tuple[np.ndarray, np.ndarray]:
    m, width = rows.shape
    a = []
    b = []
    for j in range(m - order):
        feature = np.concatenate([rows[j + offset] for offset in range(order)])
        a.append(np.r_[feature, 1])
        b.append(rows[j + order])
    return (
        np.asarray(a, dtype=np.int64) % p,
        np.asarray(b, dtype=np.int64) % p,
    )


def planted_recurrence_control(p: int = 67) -> dict:
    rng = np.random.default_rng(20261226)
    order = 4
    width = 33
    # Keep rows > features so the embedded sequence identifies the recurrence
    # and a single changed state cannot be absorbed as a free parameter.
    length = 200
    features = order * width + 1
    coeff = rng.integers(0, p, size=(features, width), dtype=np.int64)
    seq = rng.integers(0, p, size=(length, width), dtype=np.int64)
    for j in range(length - order):
        feature = np.r_[seq[j : j + order].reshape(-1), 1]
        seq[j + order] = feature @ coeff % p
    a, b = affine_system(seq, order, p)
    good = rref_consistency(a, b, p)
    if not good["consistent"]:
        raise AssertionError("planted affine recurrence did not fit")
    bad_seq = seq.copy()
    bad_seq[12, 7] = (bad_seq[12, 7] + 1) % p
    bad_a, bad_b = affine_system(bad_seq, order, p)
    bad = minimal_inconsistency(bad_a, bad_b, p)
    if bad["consistent"]:
        raise AssertionError("corrupted recurrence was not detected")
    return {
        "order": order,
        "rows": length - order,
        "features": features,
        "planted_fit_rank": good["rank_a"],
        "planted_fit_consistent": good["consistent"],
        "corruption_detected": not bad["consistent"],
        "corruption_minimal_prefix_rows": bad["minimal_inconsistent_prefix_rows"],
        "corruption_witness_rank": bad["witness"]["rank"],
        "corruption_minor_det": bad["witness"]["minor_det"],
    }


def q_step_sparse(z: np.ndarray, a_param: int, p: int) -> tuple[list[int], int, int]:
    """Advisor's exact 42M+27A sparse Q advance."""
    mul = 0
    add = 0

    def M(x: int, y: int) -> int:
        nonlocal mul
        mul += 1
        return x * y % p

    def A(x: int, y: int) -> int:
        nonlocal add
        add += 1
        return (x + y) % p

    def S(x: int, y: int) -> int:
        nonlocal add
        add += 1
        return (x - y) % p

    # Kpattern's compressed coefficients are b=2, c=3, d=2a, e=3a,
    # t=-a^2.  Preparation is charged separately by the formal quotient
    # contract; every advance below is exactly 42M+27A.
    b = 2 % p
    c = 3 % p
    d = 2 * a_param % p
    e = 3 * a_param % p
    t = (-(a_param * a_param)) % p
    na, nd = (-a_param) % p, (-d) % p
    mul = 0
    add = 0
    cells: dict[int, int] = {}

    def m(j: int) -> int:
        if j not in cells:
            u, v = fp.PAIR[j // 6]
            s, ell = fp.PAIR[j % 6]
            cells[j] = M(int(z[3 * u + s]), int(z[3 * v + ell]))
        return cells[j]

    J = A(A(M(t, m(0)), M(e, A(m(9), m(19)))), m(35))
    X = A(S(m(30), m(5)), M(c, S(m(9), m(19))))
    v = A(S(m(31), m(11)), M(a_param, S(m(6), m(1))))
    w = M(b, S(m(26), m(16)))
    Y, Z = A(v, w), S(v, w)
    v = A(A(M(a_param, m(2)), M(c, m(22))), m(32))
    w = A(A(M(a_param, m(12)), M(c, m(27))), m(17))
    U, V = A(v, w), S(v, w)
    L = A(M(a_param, S(m(3), m(18))), S(m(33), m(23)))
    v = S(S(m(34), M(a_param, m(4))), M(d, m(8)))
    w = S(S(m(29), M(d, m(13))), M(a_param, m(24)))
    out = [X, Y, U, Z, L, A(v, w), V, S(v, w), J]
    return out, mul, add


def orbit_states(
    f: np.ndarray, p: int, r: int, lam_q: int
) -> tuple[np.ndarray, int, int]:
    mu = (1 + lam_q) % r
    m = (r - 1) // 12
    rows = []
    x = 1
    for _ in range(m):
        rows.append(
            np.outer(f[x], f[(lam_q * x) % r]).reshape(-1) % p
        )
        x = x * mu % r
    return np.asarray(rows, dtype=np.int64) % p, m, mu


def monomial_features(
    states: np.ndarray, degree: int, p: int
) -> tuple[np.ndarray, list[tuple[int, ...]]]:
    m = states.shape[0]
    columns = [np.ones(m, dtype=np.int64)]
    monomials: list[tuple[int, ...]] = [()]
    for d in range(1, degree + 1):
        for comb in itertools.combinations_with_replacement(range(9), d):
            value = np.ones(m, dtype=np.int64)
            for index in comb:
                value = value * states[:, index] % p
            columns.append(value)
            monomials.append(comb)
    return np.column_stack(columns) % p, monomials


def q_polynomial(K: np.ndarray, p: int) -> list[dict[tuple[int, ...], int]]:
    terms = oracle.k_terms(K, p)
    output = []
    for j in range(3):
        for k in range(3):
            poly: dict[tuple[int, ...], int] = defaultdict(int)
            sign = 1 if k == 2 else -1
            for jj, kk, mi, ni, coeff in terms:
                if (jj, kk) != (j, k):
                    continue
                a, b = fp.PAIR[mi]
                c, e = fp.PAIR[ni]
                monomial = tuple(sorted((3 * a + c, 3 * b + e)))
                poly[monomial] = (
                    poly[monomial] + sign * coeff
                ) % p
            output.append({key: value for key, value in poly.items() if value})
    return output


def compose_q_polynomial(
    outer: list[dict[tuple[int, ...], int]],
    inner: list[dict[tuple[int, ...], int]],
    p: int,
) -> list[dict[tuple[int, ...], int]]:
    result = []
    for poly in outer:
        accum: dict[tuple[int, ...], int] = defaultdict(int)
        for monomial, coeff in poly.items():
            current: dict[tuple[int, ...], int] = {(): coeff}
            for variable in monomial:
                nxt: dict[tuple[int, ...], int] = defaultdict(int)
                for left_mon, left_coeff in current.items():
                    for right_mon, right_coeff in inner[variable].items():
                        combined = tuple(sorted(left_mon + right_mon))
                        nxt[combined] = (
                            nxt[combined] + left_coeff * right_coeff
                        ) % p
                current = nxt
            for monomial_out, value in current.items():
                accum[monomial_out] = (
                    accum[monomial_out] + value
                ) % p
        result.append({key: value for key, value in accum.items() if value})
    return result


def eval_poly(
    poly: list[dict[tuple[int, ...], int]],
    z: np.ndarray,
    p: int,
) -> list[int]:
    z = np.asarray(z, dtype=np.int64) % p
    out = []
    for component in poly:
        value = 0
        for monomial, coeff in component.items():
            term = coeff
            for index in monomial:
                term = term * int(z[index]) % p
            value = (value + term) % p
        out.append(value)
    return out


def scan_block_recurrences() -> dict:
    result: dict[str, object] = {
        "task": "orders 4..16 on actual 33-vector Gamma-orbit contributions",
        "thresholds": {},
        "fixtures": {},
        "controls": planted_recurrence_control(),
    }
    for key in ("p67", "p313", "p15"):
        case = CASES[key]
        p, r = case["p"], case["r"]
        f, df, K, raw = oracle.frame_and_K(case)
        lam_q = next(v for v in range(1, r) if v * v % r == r - 1)
        blocks, m, _ = oracle.gamma_blocks(
            f, df, p, r, int(raw["lambda"]), lam_q, int(raw["omega_roots"][0])
        )
        result["thresholds"][key] = {
            "sqrt_r": math.sqrt(r),
            "gamma_size": 12,
            "quotient_m": m,
        }
        rows_result = []
        for order in ORDERS:
            if m <= order:
                rows_result.append(
                    {
                        "order": order,
                        "defined": False,
                        "reason": "no target row after the initial k-state block",
                    }
                )
                continue
            a, b = affine_system(blocks, order, p)
            info = minimal_inconsistency(a, b, p)
            features = int(a.shape[1])
            dense_coefficient_words = features * blocks.shape[1]
            if info["consistent"]:
                identifiability = (
                    "underdetermined"
                    if features > a.shape[0]
                    else "exact_fit"
                )
            else:
                identifiability = "inconsistent"
            entry = {
                "order": order,
                "defined": True,
                "rows": int(a.shape[0]),
                "features": features,
                "rank_a": info["rank_a"],
                "rank_augmented": info["rank_augmented"],
                "consistent": info["consistent"],
                "inconsistent_rows": info["inconsistent_rows"],
                "identifiability": identifiability,
                "dense_coefficient_words": dense_coefficient_words,
                "transition_state_words": features + blocks.shape[1],
                "transition_output_words": int(blocks.shape[1]),
                "fit_workspace_words": int(
                    a.shape[0] * (features + blocks.shape[1])
                    + dense_coefficient_words
                ),
                "dense_words_below_sqrt": dense_coefficient_words
                < math.sqrt(r),
            }
            if info.get("minimal_inconsistent_prefix_rows"):
                entry["minimal_inconsistent_prefix_rows"] = info[
                    "minimal_inconsistent_prefix_rows"
                ]
            if info.get("witness"):
                w = info["witness"]
                entry["witness"] = {
                    "prefix_rows": w["prefix_rows"],
                    "rank": w["rank"],
                    "minor_det": w["minor_det"],
                    "lambda_nonzero_count": w["lambda_nonzero_count"],
                    "rhs_nonzero_count": w["rhs_nonzero_count"],
                    "certificate_sha256": w["certificate_sha256"],
                }
                # Keep the first identifiable p15 witness compact but exact.
                if key == "p15" and order == 16:
                    entry["witness"]["lambda_nonzero"] = w.get(
                        "lambda_nonzero", []
                    )
                    entry["witness"]["rhs_nonzero"] = w.get(
                        "rhs_nonzero", []
                    )
            rows_result.append(entry)
        result["fixtures"][key] = {
            "orders": rows_result,
            "all_identifiable_orders_inconsistent": all(
                row.get("identifiability") != "exact_fit" for row in rows_result
            ),
        }
    return result


def scan_direct_q() -> dict:
    result: dict[str, object] = {
        "task": "direct Q(Z) sparse/fast transition and polynomial lifts",
        "fixtures": {},
    }
    for key in ("p67", "p313", "p15"):
        case = CASES[key]
        p, r = case["p"], case["r"]
        f, _, K, _ = oracle.frame_and_K(case)
        lam_q = next(v for v in range(1, r) if v * v % r == r - 1)
        states, m, mu = orbit_states(f, p, r, lam_q)
        oracle_terms = oracle.k_terms(K, p)
        sparse_mismatches = 0
        sparse_mul = 42
        sparse_add = 27
        x_after_cycle = pow(mu, m, r)
        final_expected = np.outer(
            f[x_after_cycle], f[(lam_q * x_after_cycle) % r]
        ).reshape(-1) % p
        for index in range(m):
            z = states[index]
            expected = (
                states[index + 1]
                if index + 1 < m
                else final_expected
            )
            got, gm, ga = q_step_sparse(z, Q_A[key], p)
            ref = oracle.q_step(z.reshape(3, 3), oracle_terms, p).reshape(-1)
            sparse_mismatches += int(np.count_nonzero(np.asarray(got) != ref))
            sparse_mismatches += int(np.count_nonzero(np.asarray(got) != expected))
            sparse_mul = gm
            sparse_add = ga
        fixture = {
            "orbit_m": m,
            "mu": mu,
            "q_replay_mismatches": sparse_mismatches,
            "one_step_sparse_mul": sparse_mul,
            "one_step_sparse_add": sparse_add,
            "one_step_sparse_field_ops": sparse_mul + sparse_add,
            "state_words": 9,
            "sparse_step_workspace_words": 28 + 9 + 9,
            "full_orbit_sparse_mul": sparse_mul * m,
            "full_orbit_sparse_add": sparse_add * m,
            "full_orbit_sparse_field_ops": (sparse_mul + sparse_add) * m,
            "sqrt_r": math.sqrt(r),
            "full_orbit_is_below_sqrt": (sparse_mul + sparse_add) * m
            < math.sqrt(r),
        }
        if key == "p15":
            affine_rows = []
            for order in range(1, 17):
                a, b = affine_system(states, order, p)
                info = first_inconsistency(a, b, p)
                affine_rows.append(
                    {
                        "order": order,
                        "rows": int(a.shape[0]),
                        "features": int(a.shape[1]),
                        "transition_state_words": int(a.shape[1]),
                        "transition_output_words": 9,
                        "rank_a": info["rank_a"],
                        "rank_augmented": info["rank_augmented"],
                        "consistent": info["consistent"],
                        "inconsistent_rows": info["inconsistent_rows"],
                        "minimal_inconsistent_prefix_rows": info.get(
                            "minimal_inconsistent_prefix_rows"
                        ),
                    }
                )
            fixture["affine_z_recurrences"] = affine_rows
            q_poly = q_polynomial(K, p)
            q2 = compose_q_polynomial(q_poly, q_poly, p)
            q3 = compose_q_polynomial(q2, q_poly, p)
            q2_eval_mismatches = 0
            q3_eval_mismatches = 0
            for index in range(min(m, 16)):
                z = states[index]
                z1, _, _ = q_step_sparse(z, Q_A[key], p)
                z2, _, _ = q_step_sparse(z1, Q_A[key], p)
                z3, _, _ = q_step_sparse(z2, Q_A[key], p)
                q2_eval_mismatches += int(
                    np.count_nonzero(
                        np.asarray(eval_poly(q2, z, p)) != np.asarray(z2)
                    )
                )
                q3_eval_mismatches += int(
                    np.count_nonzero(
                        np.asarray(eval_poly(q3, z, p)) != np.asarray(z3)
                    )
                )
            fixture["sparse_power_unroll"] = {
                "q_terms": sum(len(row) for row in q_poly),
                "q_unique_monomials": len(
                    set().union(*(set(row) for row in q_poly))
                ),
                "q2_terms": sum(len(row) for row in q2),
                "q2_unique_monomials": len(
                    set().union(*(set(row) for row in q2))
                ),
                "q3_terms": sum(len(row) for row in q3),
                "q3_unique_monomials": len(
                    set().union(*(set(row) for row in q3))
                ),
                "q2_eval_mismatches": q2_eval_mismatches,
                "q3_eval_mismatches": q3_eval_mismatches,
                "sample_states": min(m, 16),
            }
            lifts = []
            raw_dims = {}
            for degree in (1, 2, 3):
                features, monomials = monomial_features(states, degree, p)
                raw_dims[str(degree)] = {
                    "raw_dimension": int(features.shape[1]),
                    "orbit_rank": rank_mod(features, p),
                    "monomial_count": len(monomials),
                }
                for step in (1, 2, 4, 8, 16, 32):
                    a = features[:-step]
                    b = features[step:]
                    info = first_inconsistency(a, b, p)
                    entry = {
                        "degree": degree,
                        "step": step,
                        "rows": int(a.shape[0]),
                        "raw_dimension": int(a.shape[1]),
                        "orbit_rank": raw_dims[str(degree)]["orbit_rank"],
                        "state_words_ambient": int(a.shape[1]),
                        "state_words_rank_basis": raw_dims[str(degree)][
                            "orbit_rank"
                        ],
                        "dense_transition_coefficient_words": int(
                            a.shape[1] * b.shape[1]
                        ),
                        "rank_a": info["rank_a"],
                        "rank_augmented": info["rank_augmented"],
                        "consistent": info["consistent"],
                        "inconsistent_rows": info["inconsistent_rows"],
                        "minimal_inconsistent_prefix_rows": info.get(
                            "minimal_inconsistent_prefix_rows"
                        ),
                    }
                    if info.get("witness"):
                        w = info["witness"]
                        entry["witness"] = {
                            "rank": w["rank"],
                            "minor_det": w["minor_det"],
                            "lambda_nonzero_count": w["lambda_nonzero_count"],
                            "rhs_nonzero_count": w["rhs_nonzero_count"],
                            "certificate_sha256": w["certificate_sha256"],
                        }
                    lifts.append(entry)
            fixture["linear_polynomial_lifts"] = {
                "feature_spaces": raw_dims,
                "steps": lifts,
                "all_steps_1_to_32_inconsistent": all(
                    not row["consistent"] for row in lifts
                ),
            }
        result["fixtures"][key] = fixture
    return result


def p67_qgamma_laurent_bridge() -> dict:
    case = CASES["p67"]
    p, r = case["p"], case["r"]
    f, df, K, raw = oracle.frame_and_K(case)
    lam_q = 27
    lam_state = int(raw["lambda"])
    omega = int(raw["omega_roots"][0])
    blocks, m, _ = oracle.gamma_blocks(
        f, df, p, r, lam_state, lam_q, omega
    )
    psi, _ = oracle.direct_psi33(f, df, p, r, lam_state, omega)
    group = sorted(
        {pow(lam_q, a, r) * pow(omega, b, r) % r for a in range(4) for b in range(3)}
    )
    mu = (1 + lam_q) % r

    def q_exp(x: int) -> int:
        return (x * x + (lam_q * x % r) ** 2) // r

    # Literal Q/Gamma -> Laurent polynomial interface.  coefficients[coord][q]
    # is the exact formal coefficient multiplying T^q in that coordinate.
    W = [[int(f[x, c]) for x in range(r)] for c in range(3)] + [
        [int(df[x, c]) for x in range(r)] for c in range(3)
    ]

    def single_block(xx: int) -> np.ndarray:
        vec = []
        for entry in oracle.COORDS["inner_specs"]:
            value = 0
            for scale, (i, j, k) in entry:
                value += (
                    scale
                    * W[i][xx]
                    * W[j][(omega * xx) % r]
                    * W[k][(omega * omega * xx) % r]
                )
            vec.append(value % p)
        for entry in oracle.COORDS["outer_specs"]:
            i, (j, k, ell) = entry
            vec.append(
                W[i][(lam_state * xx) % r]
                * W[j][xx]
                * W[k][xx]
                * W[ell][xx]
                % p
            )
        return np.asarray(vec, dtype=np.int64) % p

    coefficients: list[dict[int, int]] = [defaultdict(int) for _ in range(33)]
    per_class_keys = []
    x0 = 1
    total_terms = 0
    block_reconstruction_mismatches = 0
    for block_index in range(m):
        keys = [q_exp(g * x0 % r) for g in group]
        unique = sorted(set(keys))
        reconstructed = np.zeros(33, dtype=np.int64)
        individual_blocks = []
        for g in group:
            xx = g * x0 % r
            vec = single_block(xx)
            individual_blocks.append(vec)
            reconstructed = (reconstructed + vec) % p
        block_reconstruction_mismatches += int(
            np.count_nonzero(reconstructed != np.asarray(blocks[block_index]))
        )
        per_class_keys.append(
            {
                "x0": x0,
                "unique_keys": len(unique),
                "keys": unique,
                "multiplicity_sum": len(keys),
                "nonzero_block_coordinates": int(np.count_nonzero(blocks[block_index])),
            }
        )
        for g, vec in zip(group, individual_blocks):
            xx = g * x0 % r
            q_key = q_exp(xx)
            for coord in np.flatnonzero(vec):
                coefficients[int(coord)][q_key] = (
                    coefficients[int(coord)][q_key] + int(vec[int(coord)])
                ) % p
            total_terms += int(np.count_nonzero(vec))
        x0 = x0 * mu % r
    origin = single_block(0)
    for coord in np.flatnonzero(origin):
        coefficients[int(coord)][0] = (
            coefficients[int(coord)][0] + int(origin[int(coord)])
        ) % p
        total_terms += 1

    coefficients = [
        {q: value for q, value in poly.items() if value}
        for poly in coefficients
    ]
    keys = sorted(set().union(*(set(poly) for poly in coefficients)))
    sums = np.array(
        [sum(poly.values()) % p for poly in coefficients], dtype=np.int64
    )
    mismatch = int(np.count_nonzero(sums != np.asarray(psi, dtype=np.int64) % p))
    key_counts = [row["unique_keys"] for row in per_class_keys]
    nonorigin_keys = [key for key in keys if key != 0]

    # Execute the accepted p67 formal one-mask weighted/direct chain as the
    # downstream consumer of this bridge.
    frames, _ = cf.frames(p, 0, 2, (2, 12), r)
    frames = [[int(x) % p for x in row] for row in frames]
    v2 = [
        [int(x) % p for x in cf.monomials(frames[x], [0, 0, 0], 2, p)[0]]
        for x in range(r)
    ]
    k1 = [
        [int(x) % p for x in row]
        for row in cf.get_tensor(np.array(frames, dtype=np.int64), p)(1)
    ]
    sym_pairs = [(i, j) for i in range(6) for j in range(i, 6)]
    k1_sym = formal.symmetric_k_map(k1, sym_pairs)
    formal_chain = formal.one_mask_chain(v2, k1, k1_sym)

    return {
        "fixture": "p67",
        "quotient_m": m,
        "gamma_size": len(group),
        "unique_laurent_keys_including_origin": len(keys),
        "nonzero_origin_excluded_keys": len([key for key in keys if key != 0]),
        "keys": keys,
        "keys_sha256": sha256_json(keys),
        "per_class_unique_key_counts": key_counts,
        "per_class_total_key_count": sum(key_counts),
        "cross_class_key_aggregations_needed": sum(key_counts)
        - len(nonorigin_keys),
        "nonzero_coefficient_words": sum(len(poly) for poly in coefficients),
        "retained_coefficient_words": sum(len(poly) for poly in coefficients),
        "literal_nonzero_writes": total_terms,
        "block_reconstruction_mismatches": block_reconstruction_mismatches,
        "psi_reconstruction_mismatches": mismatch,
        "formal_one_mask_chain": {
            "direct_weighted_mismatches": formal_chain[
                "direct_weighted_mismatches"
            ],
            "all_output_disagreements": formal_chain["all_output_disagreements"],
            "symmetric_K1_disagreements": formal_chain[
                "symmetric_K1_disagreements"
            ],
            "nontrivial_mask": formal_chain["nontrivial_mask"],
        },
        "exact_missing_interface": {
            "signature": (
                "QGammaLaurentBridge(F,dF,K,p,r,lambda_q,lambda_state,omega,"
                "delta,weights) -> (B_n, L_coeff[9 or 33][q], charge)"
            ),
            "required_terms": (
                "L_coord[q] = sum_{n,g in Gamma: q(g*mu^n*x0)=q} "
                "B_coord(Z_n) * mask_weight(delta,g), plus origin q=0"
            ),
            "consumer": (
                "s5_formal_one_index_p67.one_mask_chain direct_for/weighted "
                "Laurent polynomials, followed by K1_sym and square-root extraction"
            ),
            "missing_property": (
                "produce/apply L_coeff without enumerating all unique q keys; "
                "the Q transition changes B_n cheaply, but T grading lies in "
                "q(g*x_n) and is invariant under Q(Z) alone"
            ),
        },
    }


def key_scaling_interface() -> dict:
    rows = []
    for key, lam in (("p67", 27), ("p313", 136), ("p15", 5349)):
        case = CASES[key]
        r = case["r"]
        keys = sorted(
            {(x * x + (lam * x % r) ** 2) // r for x in range(r)}
        )
        m = (r - 1) // 12
        rows.append(
            {
                "fixture": key,
                "r": r,
                "sqrt_r": math.sqrt(r),
                "quotient_m": m,
                "unique_laurent_keys": len(keys),
                "max_key": max(keys),
                "keys_over_quotient_m": len(keys) / m,
                "keys_below_sqrt": len(keys) < math.sqrt(r),
            }
        )
    return {
        "rows": rows,
        "conclusion": (
            "literal Laurent-key count is already above every fixture's sqrt "
            "threshold and remains Theta(r/sqrt(log r))"
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--assert-zero", action="store_true")
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()

    q_oracle = {}
    for key in ("p67", "p313", "p15"):
        case = CASES[key]
        p, r = case["p"], case["r"]
        f, _, K, _ = oracle.frame_and_K(case)
        lam_q = next(v for v in range(1, r) if v * v % r == r - 1)
        q_oracle[key] = oracle.verify_q_recurrence(
            f, K, p, r, lam_q, sample_all=True
        )

    block_scan = scan_block_recurrences()
    direct_q = scan_direct_q()
    bridge = p67_qgamma_laurent_bridge()
    scaling = key_scaling_interface()

    checks = {
        "q_oracle_all_zero": all(
            row["q_mismatches"] == 0 for row in q_oracle.values()
        ),
        "sparse_q_sparse_replay_all_zero": all(
            row["q_replay_mismatches"] == 0
            for row in direct_q["fixtures"].values()
        ),
        "p15_block_orders_4_16_all_inconsistent": all(
            row.get("identifiability") == "inconsistent"
            for row in block_scan["fixtures"]["p15"]["orders"]
        ),
        "p15_cubic_lifts_all_steps_inconsistent": direct_q["fixtures"]["p15"][
            "linear_polynomial_lifts"
        ]["all_steps_1_to_32_inconsistent"],
        "p15_q2_q3_tables_exact": (
            direct_q["fixtures"]["p15"]["sparse_power_unroll"][
                "q2_eval_mismatches"
            ]
            == 0
            and direct_q["fixtures"]["p15"]["sparse_power_unroll"][
                "q3_eval_mismatches"
            ]
            == 0
        ),
        "p67_bridge_sum_exact": bridge["psi_reconstruction_mismatches"] == 0,
        "p67_formal_one_mask_exact": (
            bridge["formal_one_mask_chain"]["direct_weighted_mismatches"] == 0
            and bridge["formal_one_mask_chain"]["all_output_disagreements"] == 0
            and bridge["formal_one_mask_chain"]["symmetric_K1_disagreements"] == 0
        ),
        "planted_control_passes_and_corruption_detected": (
            block_scan["controls"]["planted_fit_consistent"]
            and block_scan["controls"]["corruption_detected"]
            and block_scan["controls"]["planted_fit_rank"]
            == block_scan["controls"]["features"]
        ),
    }
    all_checks = all(checks.values())
    result = {
        "task": "s5-qorbit-fast-transition",
        "status": (
            "Blocked at below-sqrt gate: replayable exact obstructions for "
            "orders 4..16 and direct-Q lifts; p67 Q/Gamma Laurent interface "
            "executed literally but 47-key enumeration not eliminated."
            if all_checks
            else "Blocked: verification check failed"
        ),
        "oracle_commit": "d9ff021",
        "q_oracle_replay": q_oracle,
        "block_recurrence_scan": block_scan,
        "direct_q_transition_scan": direct_q,
        "p67_formal_laurent_bridge": bridge,
        "laurent_key_scaling": scaling,
        "checks": checks,
        "all_checks_zero": all_checks,
        "limits": [
            "p67/p313 affine block fits are underdetermined at orders 4..16; "
            "their dense coefficient words already exceed sqrt(r).",
            "p15 is the only fixture with enough quotient rows to make orders "
            "4..16 identifiable; every one is exactly inconsistent.",
            "The cubic polynomial-lift state has orbit rank 127, just below "
            "sqrt(16693), and no tested linear jump 1,2,4,8,16,32 is exact.",
            "The exact 42M+27A Q transition remains O(r) when walked m times.",
            "The literal p67 Laurent bridge reproduces Psi and feeds the "
            "formal one-mask chain, but still enumerates 47 keys; no charged "
            "o(sqrt(r)) transition was found.",
        ],
    }
    if args.assert_zero and not all_checks:
        raise SystemExit(json.dumps(result, sort_keys=True))
    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(
            json.dumps(result, indent=2, sort_keys=True) + "\n"
        )
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
