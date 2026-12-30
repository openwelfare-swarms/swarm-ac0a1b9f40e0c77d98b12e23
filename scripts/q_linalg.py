#!/usr/bin/env python3
"""Small exact linear-algebra helpers shared by the Q(Z) evaluators.

Keeping these helpers separate from the full route driver avoids importing
the elliptic-curve/formal stack when only sparse Q steps and field matrices
are required.
"""

from __future__ import annotations

import hashlib
import json
from itertools import combinations_with_replacement

import numpy as np


PAIR = list(combinations_with_replacement(range(3), 2))


def sha256_json(value: object) -> str:
    payload = json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(payload).hexdigest()


def _as_2d(a: np.ndarray, p: int) -> np.ndarray:
    out = np.asarray(a, dtype=np.int64) % p
    return out[:, None] if out.ndim == 1 else out


def _calc_dtype(p: int) -> np.dtype:
    return np.dtype(np.int32) if p * p < (1 << 31) else np.dtype(np.int64)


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


def witness_for_prefix(a: np.ndarray, b: np.ndarray, p: int) -> dict:
    """Return lambda with lambda^T A=0 and lambda^T B != 0."""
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


def first_prefix(
    a: np.ndarray, b: np.ndarray, p: int
) -> int | None:
    """Return the first inconsistent prefix length by incremental reduction."""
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


def q_step_sparse(z: np.ndarray, a_param: int, p: int) -> tuple[list[int], int, int]:
    """Exact 42-multiplication, 27-addition sparse Q advance."""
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

    b = 2 % p
    c = 3 % p
    d = 2 * a_param % p
    e = 3 * a_param % p
    t = (-(a_param * a_param)) % p
    cells: dict[int, int] = {}

    def m(j: int) -> int:
        if j not in cells:
            u, v = PAIR[j // 6]
            s, ell = PAIR[j % 6]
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


def direct_psi33(
    F: np.ndarray,
    dF: np.ndarray,
    p: int,
    r: int,
    lam: int,
    omega: int,
    spec: dict,
) -> tuple[list[int], dict[str, int]]:
    """Direct 33-coordinate Psi state from the actual frames."""
    W = [[int(F[x, c]) for x in range(r)] for c in range(3)] + [
        [int(dF[x, c]) for x in range(r)] for c in range(3)
    ]
    half = (r - 1) // 2
    state: list[int] = []
    muls = adds = 0
    for entry in spec["inner_specs"]:
        total = 0
        for scale, (i, j, k) in entry:
            value = 0
            for x in range(1, half + 1):
                value = (
                    value
                    + W[i][x]
                    * W[j][(omega * x) % r]
                    * W[k][(omega * omega * x) % r]
                ) % p
                muls += 2
                adds += 1
            if scale != 1:
                value = scale * value % p
                muls += 1
            total = (total + value) % p
            adds += 1
        total = 2 * total % p
        muls += 1
        if len(state) == 3:
            total = (total + 1) % p
            adds += 1
        state.append(total)
    for entry in spec["outer_specs"]:
        i, (j, k, l) = entry
        value = 0
        for x in range(1, half + 1):
            value = (
                value
                + W[i][(lam * x) % r] * W[j][x] * W[k][x] * W[l][x]
            ) % p
            muls += 3
            adds += 1
        total = 2 * value % p
        muls += 1
        if entry in ([2, [2, 2, 2]], [4, [2, 2, 2]]):
            total = (total + 1) % p
            adds += 1
        state.append(total)
    return state, {
        "half_index_terms": half,
        "state_words": 33,
        "field_mul": muls,
        "field_add_sub": adds,
        "field_ops": muls + adds,
        "peak_words": 6 * r + 33,
    }
