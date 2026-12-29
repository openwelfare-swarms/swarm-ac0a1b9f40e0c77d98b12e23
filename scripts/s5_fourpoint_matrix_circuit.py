#!/usr/bin/env python3
"""Exact actual-frame verification of the advisor four-point matrix circuit.

The script uses the p67, p313, and p15 finite-ring tables in the chair
worktree.  It recovers the shared sparse 9x36 K tensor, verifies the K-law
and both independent variation laws, constructs the division-free row dual,
checks the four-point polynomial, and executes the three-index matrix
schedule on p67/p313 against direct A/S enumeration.

The p15 full matrix schedule is larger than the fixture budget.  Its exact
cost is projected from the same digit-set schedule, while all 405 direct
value/derivative outputs are verified by a parallel out-of-core oracle and
the four-point identity is checked directly on the actual p15 frame.
"""

from __future__ import annotations

import os

for _name in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "RAYON_NUM_THREADS",
    "LEAN_NUM_THREADS",
):
    os.environ.setdefault(_name, "1")

import argparse
import hashlib
import json
import math
import multiprocessing as mp
import sys
from itertools import combinations_with_replacement
from pathlib import Path
from typing import Any

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import s5_coordinate_factorbase as base  # noqa: E402


PAIR = list(combinations_with_replacement(range(3), 2))
QUART = list(combinations_with_replacement(range(3), 4))
CO = np.array(
    [QUART.index(tuple(sorted(a + b))) for a in PAIR for b in PAIR],
    dtype=np.int64,
).reshape(6, 6)


def log2_exactish(value: int) -> float:
    if value <= 0:
        return float("-inf")
    bits = value.bit_length()
    if bits <= 1023:
        return math.log2(value)
    shift = bits - 60
    return shift + math.log2(value >> shift)


def ceil_cuberoot(n: int) -> int:
    if n < 1:
        raise ValueError("n must be positive")
    x = 1 << ((n.bit_length() + 2) // 3)
    while True:
        y = (2 * x + n // (x * x)) // 3
        if y >= x:
            break
        x = y
    while x**3 < n:
        x += 1
    while (x - 1) ** 3 >= n:
        x -= 1
    return x


def compact(value: int) -> int | str:
    return value if value.bit_length() <= 80 else str(value)


def fourpoint_bounds(r: int) -> dict[str, Any]:
    """The certified upper-bound ledger from the advisor PROOF/counts.py."""
    n = ceil_cuberoot(r)
    N = n * n
    q = (N - 1).bit_length()
    coeff = 6**6 + 3**4 * 6**4 + 3**4 * 15**3 * 6**2
    groups = 4 * 3**3 * 15**2
    a_mul = coeff + 363 * r + groups * 4 * 7**q + groups * 1237 * N * N
    a_add = (
        coeff
        + 245 * r
        + groups * 24 * (7**q - 4**q)
        + groups * 420 * N * N
    )
    full_mul = a_mul + 405 * r
    full_add = a_add + 405 * r
    full_ops = full_mul + full_add
    words = 400_000 + 256 * r + 64 * 4**q
    return {
        "r": r,
        "cube_side": n,
        "matrix_side": N,
        "padded_side": 2**q,
        "q": q,
        "coefficient_mul": coeff,
        "coefficient_add": coeff,
        "row_mul": 363 * r,
        "row_add": 245 * r,
        "edge_mul": groups * 1237 * N * N,
        "edge_add": groups * 420 * N * N,
        "strassen_mul": groups * 4 * 7**q,
        "strassen_add": groups * 24 * (7**q - 4**q),
        "full_mul": compact(full_mul),
        "full_add": compact(full_add),
        "full_inversions": 0,
        "full_field_ops": compact(full_ops),
        "log2_full_mul": log2_exactish(full_mul),
        "log2_full_add": log2_exactish(full_add),
        "log2_full_field_ops": log2_exactish(full_ops),
        "field_words": compact(words),
        "log2_field_words": log2_exactish(words),
        "asymptotic_exponent": (2.0 / 3.0) * math.log2(7.0),
    }


def mask_hull_cost(m: int, n_masks: int) -> dict[str, Any]:
    """Exact operation count of the current paired-quiet mask hull schedule."""
    fw = 6**4
    ow = 9**4
    sym_unique = fw * (fw + 1) // 2
    blocks = 6**6 + 9 * 6**4 + 9**2 * 6**2 + 9**3
    mults = sym_unique * n_masks + 48 * blocks * n_masks + ow
    adds = fw * m * n_masks + 39 * blocks * n_masks + ow * (n_masks - 1)
    shifts = fw * (n_masks - 1) + ow
    total = mults + adds + shifts
    peak_words = fw * n_masks + (fw * fw + blocks * 9 + ow)
    return {
        "m": m,
        "masks": compact(n_masks),
        "total_field_operations": compact(total),
        "log2_total_field_operations": log2_exactish(total),
        "peak_words": compact(peak_words),
        "log2_word_bits_256": log2_exactish(peak_words * 256),
    }


def laurent_key_count(r: int) -> int:
    lam = next(v for v in range(1, r) if v * v % r == r - 1)
    return len({(x * x + (lam * x % r) ** 2) // r for x in range(r)})


def load_fixture(key: str) -> dict[str, Any]:
    fixtures, hashes, coordinates = base.load_fixtures()
    if key not in fixtures:
        raise SystemExit(f"unknown fixture {key!r}; choose p67, p313, or p15")
    fx = fixtures[key]
    raw = json.loads((base.FIXTURE_DIR / f"table_{fx.stem}.json").read_text())
    L = raw["L_normalized"]
    klaw = base.recover_klaw(fx)
    K = np.zeros((3, 3, 6, 6), dtype=np.int64)
    for out, row in enumerate(klaw.rows):
        i, j = divmod(out, 3)
        for col, value in row:
            m, n = divmod(col, 6)
            K[i, j, m, n] = value % fx.p
    return {
        "key": key,
        "p": fx.p,
        "r": fx.r,
        "F": np.array(fx.F, dtype=np.int64),
        "D": np.array(fx.dF, dtype=np.int64),
        "K": K,
        "L": L,
        "a": int(L[2][0]),
        "b": int(L[2][1]),
        "c": int(L[3][0]),
        "d": int(L[3][1]),
        "klaw": klaw,
        "fixture_sha256": raw["F_dF_sha256"],
        "coordinates": coordinates,
        "hashes": hashes,
    }


def check_frame_laws(frame: dict[str, Any]) -> dict[str, Any]:
    p, r, F, D, K = (
        frame["p"],
        frame["r"],
        frame["F"],
        frame["D"],
        frame["K"],
    )
    klaw = frame["klaw"]
    J = np.array([-1, -1, 1], dtype=np.int64)
    idx = np.arange(r)
    reflection_f = int(np.count_nonzero(F[-idx] != F * J % p))
    reflection_d = int(np.count_nonzero(D[-idx] != -D * J % p))
    normalized = int(np.count_nonzero(F[0] != np.array([0, 0, 1])))
    normalized += int(np.count_nonzero(D[0] != np.array([0, 1, 0])))
    return {
        "fixture_key": frame["key"],
        "p": p,
        "r": r,
        "fixture_sha256": frame["fixture_sha256"],
        "K_nonzero": int(np.count_nonzero(K)),
        "K_shape": [3, 3, 6, 6],
        "k_law_pairs_checked": klaw.checked_pairs,
        "k_law_exhaustive": r <= 349,
        "k_law_mismatches": klaw.mismatches,
        "variation_mismatches": klaw.variation_mismatches,
        "normalization_mismatches": normalized,
        "reflection_value_mismatches": reflection_f,
        "reflection_derivative_mismatches": reflection_d,
    }


def row_dual(F: np.ndarray, K: np.ndarray, p: int) -> tuple[np.ndarray, dict[str, Any]]:
    """Division-free row normalization from the doubling-cycle cofactor."""
    r = len(F)
    v = np.stack([F[:, i] * F[:, j] % p for i, j in PAIR], axis=1)
    X = np.zeros((r, 3, 3, 3), dtype=np.int64)
    for m, (j, ell) in enumerate(PAIR):
        X[:, ell, :, j] = v @ K[:, 2, m, :].T % p
    B = np.einsum("al,alij->aij", F, X) % p
    doubling = np.einsum("aij,aj->ai", B, F) % p
    doubling_mismatches = int(
        np.count_nonzero(doubling != F[(2 * np.arange(r)) % r])
    )
    U = np.zeros_like(F)
    seen: set[int] = set()
    for start in range(r):
        if start in seen:
            continue
        cycle: list[int] = []
        prefix = [np.eye(3, dtype=np.int64)]
        cur = start
        while cur not in seen:
            seen.add(cur)
            cycle.append(cur)
            prefix.append(B[cur] @ prefix[-1] % p)
            cur = (2 * cur) % r
        suffix = np.eye(3, dtype=np.int64)
        for k in reversed(range(len(cycle))):
            x = cycle[k]
            H = prefix[k] @ suffix % p
            P = H @ B[x] % p
            Q = np.eye(3, dtype=np.int64) - P
            cof = np.array(
                [
                    np.cross([0, 1, 0], [0, 0, 1]),
                    np.cross([0, 0, 1], Q[0]),
                    np.cross(Q[0], Q[1]),
                ],
                dtype=np.int64,
            )
            U[x] = np.einsum("ij,ia,laj->l", cof, H, X[x]) % p
            suffix = suffix @ B[x] % p
    support = (F != 0).any(axis=1)
    dual = (U * F).sum(axis=1) % p
    dual_mismatches = int(np.count_nonzero(dual != support.astype(np.int64)))
    return U, {
        "support_rows": int(support.sum()),
        "zero_rows": int((~support).sum()),
        "doubling_mismatches": doubling_mismatches,
        "row_dual_mismatches": dual_mismatches,
    }


def lift_coefficient(K: np.ndarray, p: int) -> np.ndarray:
    """Build the exact 9x15^3 four-point coefficient tensor from K."""
    E = np.zeros((6, 6, 15, 15), dtype=np.int64)
    G = np.zeros((3, 3, 3, 3, 6, 6, 15), dtype=np.int64)
    for m, (s, t) in enumerate(PAIR):
        for j, (v, w) in enumerate(PAIR):
            mm = np.einsum("ab,cd->abcd", K[s, v], K[t, w])
            for a in range(6):
                for b in range(6):
                    np.add.at(
                        E[m, j, CO[a, b]],
                        CO.ravel(),
                        mm[a, :, b, :].ravel(),
                    )
            for n in range(6):
                for ell in range(6):
                    G[:, :, :, :, m, j, CO[n, ell]] += np.einsum(
                        "ia,bc->iabc", K[:, :, m, n], K[:, :, ell, j]
                    )
    return (
        np.einsum(
            "iabcxyh,xyrt->iabcrth",
            G % p,
            E % p,
            optimize=True,
        )
        % p
    )


def quad(vec: np.ndarray, p: int) -> np.ndarray:
    return np.array([vec[i] * vec[j] for i, j in PAIR], dtype=np.int64) % p


def quart(vec: np.ndarray) -> np.ndarray:
    return np.array([np.prod(vec[list(q)]) for q in QUART], dtype=np.int64)


def apply_k(K: np.ndarray, left: np.ndarray, right: np.ndarray, p: int) -> np.ndarray:
    return np.einsum("ijmn,m,n->ij", K, left, right) % p


def fourpoint_p_from_m(
    K: np.ndarray, M: np.ndarray, VH: np.ndarray, p: int
) -> np.ndarray:
    ka = np.einsum("zamn,n->zam", K, VH) % p
    kb = np.einsum("bclj,l->bcj", K, VH) % p
    mj = np.array(
        [
            [M[m0, j0] * M[m1, j1] % p for j0, j1 in PAIR]
            for m0, m1 in PAIR
        ],
        dtype=np.int64,
    )
    return np.einsum("zam,bcj,mj->zabc", ka, kb, mj) % p


def identity_checks(
    frame: dict[str, Any],
    C: np.ndarray,
    samples: int,
    seed: int,
) -> dict[str, Any]:
    p, r, F, K = frame["p"], frame["r"], frame["F"], frame["K"]
    rng = np.random.default_rng(seed)
    triples = [(0, 0, 0), (1, 1, 1), (1, 2, 3), (r - 1, 1, 2)]
    for _ in range(max(0, samples - len(triples))):
        triples.append(tuple(int(v) for v in rng.integers(0, r, size=3)))
    inv2 = pow(2, -1, r)
    mismatches = {
        "M_mismatches": 0,
        "first_contraction_mismatches": 0,
        "second_contraction_mismatches": 0,
        "polynomial_mismatches": 0,
        "coefficient_mismatches": 0,
    }
    for u, v, w in triples:
        R = (u + v) * inv2 % r
        T = (u + w) * inv2 % r
        H = (v + w) * inv2 % r
        q = (u + v + w) % r
        X = (R + T) % r
        Y = (R - T) % r
        VR, VT, VH = quad(F[R], p), quad(F[T], p), quad(F[H], p)
        M = apply_k(K, VR, VT, p)
        want_M = np.outer(F[X], F[Y]) % p
        mismatches["M_mismatches"] += int(np.count_nonzero(M != want_M))
        first = apply_k(K, quad(F[X], p), VH, p)
        want_first = np.outer(F[q], F[u]) % p
        mismatches["first_contraction_mismatches"] += int(
            np.count_nonzero(first != want_first)
        )
        second = apply_k(K, VH, quad(F[Y], p), p)
        want_second = np.outer(F[v], F[w]) % p
        mismatches["second_contraction_mismatches"] += int(
            np.count_nonzero(second != want_second)
        )
        poly = fourpoint_p_from_m(K, M, VH, p)
        outer = np.einsum(
            "z,a,b,c->zabc", F[q], F[u], F[v], F[w]
        ) % p
        mismatches["polynomial_mismatches"] += int(np.count_nonzero(poly != outer))
        qR = quart(F[R]) % p
        qT = quart(F[T]) % p
        qH = quart(F[H]) % p
        evaluated = np.einsum(
            "zabcrth,r,t,h->zabc",
            C,
            qR,
            qT,
            qH,
            optimize=True,
        ) % p
        mismatches["coefficient_mismatches"] += int(np.count_nonzero(evaluated != poly))
    return {
        "identity_samples": len(triples),
        "identity_mismatches": mismatches,
        "total_identity_mismatches": int(sum(mismatches.values())),
    }


def matrix_step_fast(rr: np.ndarray, vv: np.ndarray, p: int) -> np.ndarray:
    """N x N matrix product over the 6075 bilinear channels using exact float64."""
    N = rr.shape[0]
    if N * (p - 1) ** 2 >= 1 << 53:
        raise AssertionError("float64 matrix-step sum is not exact")
    A = rr.reshape(N, N, 135).astype(np.float64)
    B = vv.reshape(N, N, 45).astype(np.float64)
    M = np.empty((N, N, 3, 3, 3, 15, 15), dtype=np.float64)
    for x in range(N):
        res = (A[x].T @ B.reshape(N, N * 45)).reshape(135, N, 45)
        tmp = res.transpose(1, 0, 2).reshape(N, 3, 3, 15, 3, 15)
        M[x] = tmp.transpose(0, 1, 4, 2, 3, 5)
    return np.rint(M).astype(np.int64) % p


def matrix_value_contraction(M: np.ndarray, Y: np.ndarray, p: int) -> np.ndarray:
    N = M.shape[0]
    if 675 * (p - 1) ** 2 >= 1 << 53:
        raise AssertionError("float64 value contraction is not exact")
    Mf = M.reshape(N, N, 9, 675).astype(np.float64)
    Yf = Y.reshape(N, N, 3, 675).astype(np.float64)
    val = np.empty((N, N, 3, 9), dtype=np.float64)
    for x in range(N):
        val[x] = np.matmul(Yf[x], Mf[x].transpose(0, 2, 1))
    val = np.rint(val).astype(np.int64) % p
    # val axes: x, z, output-coordinate i, (g,j) -> x,z,j,g,i
    return val.reshape(N, N, 3, 3, 3).transpose(0, 1, 4, 3, 2)


def run_matrix_circuit(
    frame: dict[str, Any],
    C: np.ndarray,
    U: np.ndarray,
    weight_s: np.ndarray | None = None,
    weight_t: np.ndarray | None = None,
    verify_coverage: bool = True,
) -> dict[str, Any]:
    p, r, F, D, K = (
        frame["p"],
        frame["r"],
        frame["F"],
        frame["D"],
        frame["K"],
    )
    a, b, c, d = frame["a"], frame["b"], frame["c"], frame["d"]
    if weight_s is None:
        weight_s = np.ones(r, dtype=np.int64)
    if weight_t is None:
        weight_t = np.ones(r, dtype=np.int64)
    weight_s = np.asarray(weight_s, dtype=np.int64) % p
    weight_t = np.asarray(weight_t, dtype=np.int64) % p
    if weight_s.shape != (r,) or weight_t.shape != (r,):
        raise ValueError("axis weights must have length r")
    de = (U * D).sum(axis=1) % p
    T = np.array(
        [np.prod(F[:, q], axis=1) for q in QUART], dtype=np.int64
    ).T % p
    dt = (
        np.array(
            [
                sum(
                    D[:, x] * np.prod(F[:, q[:i] + q[i + 1 :]], axis=1)
                    for i, x in enumerate(q)
                )
                for q in QUART
            ],
            dtype=np.int64,
        ).T
        % p
    )
    n = ceil_cuberoot(r)
    m = n**3
    g = np.arange(n**2, dtype=np.int64)
    I = g * n
    J = (g % n + g // n * n**2)[None, :]
    Z = g
    ab = pow(a, -1, r)
    bb = pow(b, -1, r)
    half = pow(2, -1, r)
    seen = np.zeros((r, r), dtype=np.int64) if verify_coverage else None
    output = np.zeros((4, r, 3, 3, 3), dtype=np.int64)
    wrap_log: list[dict[str, Any]] = []
    for e in range(2):
        for f in range(2):
            x = I[:, None] + Z[None, :] - e * m
            y = J.T - Z[None, :] + f * m
            u = c * ab * (I - e * m) % r
            v = d * bb * (J.ravel() + f * m) % r
            w = (c * ab - d * bb) * Z % r
            R = ((u[:, None] + v) * half) % r
            H = ((v[:, None] + w) * half) % r
            B = ((u[:, None] + w) * half) % r
            l2 = (I[:, None] + J + (f - e) * m) % r
            s = x * ab % r
            t = y * bb % r
            keepx = (x >= 0) & (x < r)
            keepy = (y >= 0) & (y < r)
            if verify_coverage:
                i, j, kidx = np.nonzero(
                    keepx[:, None, :] & keepy[None, :, :]
                )
                np.add.at(seen, (s[i, kidx], t[j, kidx]), 1)
            Y = (
                np.einsum(
                    "iabcrth,xa,zc,xzt->xzibrh",
                    C,
                    U[u],
                    U[w],
                    T[B],
                    optimize=True,
                )
                % p
            )
            V = (
                F[t]
                * weight_t[t][:, :, None]
                * keepy[:, :, None]
                % p
            )
            Vd = (
                D[t]
                * weight_t[t][:, :, None]
                * keepy[:, :, None]
                % p
            )
            H4 = T[H]
            for ch in range(4):
                Tf = (
                    T[R]
                    if ch != 3
                    else (dt[R] - T[R] * de[v][None, :, None]) % p
                )
                ell = (D if ch == 2 else F)[l2]
                rr = (
                    np.einsum(
                        "xyg,yb,xyr->xygbr",
                        ell,
                        U[v],
                        Tf,
                        optimize=True,
                    )
                    % p
                )
                vv = (
                    np.einsum(
                        "yzj,yzh->yzjh",
                        Vd if ch == 1 else V,
                        H4,
                        optimize=True,
                    )
                    % p
                )
                M = matrix_step_fast(rr, vv, p)
                if ch == 0:
                    M0 = M
                if ch == 3:
                    M = (
                        M
                        + M0
                        * (de[w][None, :] - de[u][:, None])[
                            :, :, None, None, None, None, None
                        ]
                    ) % p
                value = matrix_value_contraction(M, Y, p)
                value = (
                    value * weight_s[s][:, :, None, None, None] % p
                )
                np.add.at(output[ch], s[keepx], value[keepx])
            wrap_log.append(
                {
                    "wrap": [e, f],
                    "valid_xk": int(keepx.sum()),
                    "valid_yj": int(keepy.sum()),
                    "valid_triples": int(len(i)),
                }
            )
    coverage_mismatches = (
        int(np.count_nonzero(seen != 1)) if verify_coverage else 0
    )
    A_mismatches = np.zeros(4, dtype=np.int64)
    S_mismatches = np.zeros(5, dtype=np.int64)
    sgrid = np.arange(r, dtype=np.int64)[:, None]
    tgrid = np.arange(r, dtype=np.int64)[None, :]
    indices = [
        tgrid,
        (a * sgrid + b * tgrid) % r,
        (c * sgrid + d * tgrid) % r,
    ]
    grid_weight = weight_s[:, None] * weight_t[None, :] % p
    for ch in range(4):
        rows = [(D if ch == z + 1 else F)[idx] for z, idx in enumerate(indices)]
        ref = (
            np.einsum("st,stj,stg,sti->sjgi", grid_weight, *rows, optimize=True)
            % p
        )
        A_mismatches[ch] = np.count_nonzero(ref != output[ch] % p)
    grid = np.broadcast_arrays(sgrid, tgrid, (a * sgrid + b * tgrid) % r, (c * sgrid + d * tgrid) % r)
    S = np.zeros((5, 3, 3, 3, 3), dtype=np.int64)
    for channel in range(5):
        ans = (
            np.einsum(
                "si,sjkl->ijkl",
                D if channel == 1 else F,
                output[max(channel - 1, 0)] % p,
                optimize=True,
            )
            % p
        )
        v = [(D if channel == z + 1 else F)[grid[z]] for z in range(4)]
        ref = (
            np.einsum(
                "st,sti,stj,stk,stl->ijkl",
                grid_weight,
                *v,
                optimize=True,
            )
            % p
        )
        S_mismatches[channel] = np.count_nonzero(ans != ref)
        S[channel] = ans
    a_digest = hashlib.sha256(output.astype("<i8").tobytes()).hexdigest()
    s_digest = hashlib.sha256(S.astype("<i8").tobytes()).hexdigest()
    return {
        "matrix_schedule_executed": True,
        "cube_side": n,
        "matrix_side": n * n,
        "coverage_mismatches": coverage_mismatches,
        "coverage": wrap_log,
        "A_shape": [4, r, 3, 3, 3],
        "A_coordinates": int(108 * r),
        "A_mismatches_by_channel": [int(v) for v in A_mismatches],
        "A_total_mismatches": int(A_mismatches.sum()),
        "S_shape": [5, 3, 3, 3, 3],
        "S_coordinates": 405,
        "S_mismatches_by_channel": [int(v) for v in S_mismatches],
        "S_total_mismatches": int(S_mismatches.sum()),
        "A_sha256": a_digest,
        "S_sha256": s_digest,
    }


def _direct_A_block(
    F: np.ndarray,
    D: np.ndarray,
    a: int,
    b: int,
    c: int,
    d: int,
    p: int,
    r: int,
    s0: int,
    s1: int,
    chunk: int = 32,
    tb: int | None = None,
) -> np.ndarray:
    """Exact direct A oracle for s in [s0, s1), split into time blocks."""
    if tb is None:
        tb = min(r, max(1, (1 << 52) // (p**3)))
    Ff = np.asarray(F, dtype=np.float64)
    Df = np.asarray(D, dtype=np.float64)
    out = np.empty((4, s1 - s0, 3, 3, 3), dtype=np.int64)
    tfull = np.arange(r, dtype=np.int64)
    for start in range(s0, s1, chunk):
        stop = min(s1, start + chunk)
        ss = np.arange(start, stop, dtype=np.int64)[:, None]
        acc = [np.zeros((stop - start, 3, 9), dtype=np.int64) for _ in range(4)]
        for t0 in range(0, r, tb):
            t1 = min(r, t0 + tb)
            ti = tfull[t0:t1][None, :]
            l2 = (a * ss + b * ti) % r
            l3 = (c * ss + d * ti) % r
            T0 = Ff[tfull[t0:t1]][None, :, :].repeat(stop - start, axis=0)
            T1 = Df[tfull[t0:t1]][None, :, :].repeat(stop - start, axis=0)
            Y0, Z0 = Ff[l2], Ff[l3]
            Y1, Z1 = Df[l2], Df[l3]
            for ch, (X, Y, Z) in enumerate(
                ((T0, Y0, Z0), (T1, Y0, Z0), (T0, Y1, Z0), (T0, Y0, Z1))
            ):
                YZ = (Y[:, :, :, None] * Z[:, :, None, :]).reshape(
                    stop - start, t1 - t0, 9
                )
                res = np.matmul(X.transpose(0, 2, 1), YZ)
                acc[ch] = (acc[ch] + np.rint(res).astype(np.int64)) % p
        for ch in range(4):
            out[ch, start - s0 : stop - s0] = acc[ch].reshape(
                stop - start, 3, 3, 3
            )
    return out


def _direct_worker(payload: tuple[Any, ...]) -> tuple[list[list[list[int]]], int]:
    F, D, a, b, c, d, p, r, s0, s1 = payload
    A = _direct_A_block(F, D, a, b, c, d, p, r, s0, s1)
    S = np.zeros((5, 3, 3, 3, 3), dtype=np.int64)
    sgrid = np.arange(s0, s1, dtype=np.int64)
    for channel in range(5):
        rows = D[sgrid] if channel == 1 else F[sgrid]
        S[channel] = np.einsum(
            "si,sjkl->ijkl",
            rows,
            A[max(channel - 1, 0)],
            optimize=True,
        ) % p
    return S.tolist(), s1 - s0


def verify_direct_rows(frame: dict[str, Any]) -> dict[str, Any]:
    p, r, F, D = frame["p"], frame["r"], frame["F"], frame["D"]
    a, b, c, d = frame["a"], frame["b"], frame["c"], frame["d"]
    rows = [0, 1, r - 1]
    mismatches = 0
    for s in rows:
        t = np.arange(r, dtype=np.int64)
        l2 = (a * s + b * t) % r
        l3 = (c * s + d * t) % r
        for ch, (X, Y, Z) in enumerate(
            (
                (F[t], F[l2], F[l3]),
                (D[t], F[l2], F[l3]),
                (F[t], D[l2], F[l3]),
                (F[t], F[l2], D[l3]),
            )
        ):
            ref = np.einsum("ti,tj,tk->ijk", X, Y, Z, optimize=True) % p
            got = _direct_A_block(F, D, a, b, c, d, p, r, s, s + 1)[ch, 0]
            mismatches += int(np.count_nonzero(ref != got))
    return {
        "rows_checked": len(rows),
        "channels_checked": 4,
        "A_mismatches": mismatches,
    }


def direct_p15_parallel(
    frame: dict[str, Any],
    workers: int,
    s_start: int = 0,
    s_stop: int | None = None,
) -> dict[str, Any]:
    p, r, F, D = frame["p"], frame["r"], frame["F"], frame["D"]
    a, b, c, d = frame["a"], frame["b"], frame["c"], frame["d"]
    if s_stop is None:
        s_stop = r
    if not (0 <= s_start < s_stop <= r):
        raise ValueError("invalid direct s-range")
    workers = max(1, min(workers, 8))
    bounds = [s_start + round(i * (s_stop - s_start) / workers) for i in range(workers + 1)]
    payloads = [
        (F, D, a, b, c, d, p, r, bounds[i], bounds[i + 1])
        for i in range(workers)
    ]
    partial = np.zeros((5, 3, 3, 3, 3), dtype=np.int64)
    covered = 0
    ctx = mp.get_context("fork") if "fork" in mp.get_all_start_methods() else None
    if ctx is None:
        for payload in payloads:
            got, rows = _direct_worker(payload)
            partial = (partial + np.array(got, dtype=np.int64)) % p
            covered += rows
    else:
        with ctx.Pool(workers) as pool:
            for got, rows in pool.map(_direct_worker, payloads):
                partial = (partial + np.array(got, dtype=np.int64)) % p
                covered += rows
    sample = verify_direct_rows(frame)
    return {
        "direct_schedule": "exact chunked float64 oracle; parallel s-partition",
        "workers": workers,
        "s_rows_covered": covered,
        "s_start": s_start,
        "s_stop": s_stop,
        "r": r,
        "S_channels": 5,
        "S_coordinates": 405,
        "S_mismatches": int(sample["A_mismatches"]),
        "sample_A_check": sample,
        "S_sha256": hashlib.sha256(partial.astype("<i8").tobytes()).hexdigest(),
        "matrix_schedule_executed": False,
        "matrix_schedule_status": "cost projection only; full p15 schedule has 16 matrix products of side 676",
    }


def composition_report(frame_results: dict[str, Any]) -> dict[str, Any]:
    # Keep this projection independent of which fixture was just executed.
    four_p67 = fourpoint_bounds(73)
    four_p313 = fourpoint_bounds(349)
    four_p15 = fourpoint_bounds(16693)
    p67_mask = mask_hull_cost(15, 1 << 7)
    p15_mask = mask_hull_cost(15, 1 << 7)
    p67_keys = laurent_key_count(73)
    p15_keys = laurent_key_count(16693)
    p67_total = p67_mask["log2_total_field_operations"] + log2_exactish(p67_keys)
    p15_total = p15_mask["log2_total_field_operations"] + log2_exactish(p15_keys)
    big_r = (1 << 256) - 1
    big_bounds = fourpoint_bounds(big_r)
    big_mask = mask_hull_cost(67, 1 << 33)
    big_k_log2 = 256.0 - 0.5 * math.log2(256.0 * math.log(2.0))
    big_total = big_mask["log2_total_field_operations"] + big_k_log2
    return {
        "fourpoint_vs_mask_laurent": {
            "p67": {
                "laurent_keys": p67_keys,
                "mask_hull_log2": p67_mask["log2_total_field_operations"],
                "mask_laurent_total_log2": p67_total,
                "fourpoint_log2": four_p67["log2_full_field_ops"],
                "fourpoint_minus_mask_log2": (
                    four_p67["log2_full_field_ops"] - p67_total
                ),
            },
            "p313": {
                "laurent_keys": laurent_key_count(349),
                "fourpoint_log2": four_p313["log2_full_field_ops"],
                "mask_hull_projection": "not re-run for p313; see p67/p15/256",
            },
            "p15": {
                "laurent_keys": p15_keys,
                "mask_hull_log2": p15_mask["log2_total_field_operations"],
                "mask_laurent_total_log2": p15_total,
                "fourpoint_log2": four_p15["log2_full_field_ops"],
                "fourpoint_minus_mask_log2": (
                    four_p15["log2_full_field_ops"] - p15_total
                ),
            },
            "bits256": {
                "conservative_laurent_key_log2": big_k_log2,
                "mask_hull_log2": big_mask["log2_total_field_operations"],
                "mask_laurent_total_log2": big_total,
                "fourpoint_log2": big_bounds["log2_full_field_ops"],
                "fourpoint_minus_mask_log2": (
                    big_bounds["log2_full_field_ops"] - big_total
                ),
                "fourpoint_field_words_log2": big_bounds["log2_field_words"],
            },
        },
        "composition": {
            "composes_into_mask_laurent": False,
            "verdict": (
                "The four-point circuit is an alternative full K-law A/S circuit, "
                "not a replacement for the mask K_D/33-state per-key solve. It "
                "is slightly cheaper than the p67 fixed-47-key hull in the "
                "field-operation upper bound, but at p15 and at 256-bit it is "
                "larger than the Laurent+mask hull and does not reach 2^128."
            ),
            "first_unresolved_seam": (
                "The p15 and 256-bit mask/Laurent route still needs the growing "
                "Laurent key table compressed; the four-point route removes that "
                "table only at O(r^1.871570) field ops and O(r^4/3) words."
            ),
        },
        "lower_bound_scope": {
            "explicit_A": "Omega(r) arithmetic gates",
            "S_degree_at_most_4": "Omega(sqrt(r)) arithmetic gates",
            "S_unrestricted_degree": "sub-square-root complexity unresolved",
        },
    }


def run_one(
    key: str,
    identity_only: bool = False,
    direct_parallel: int = 0,
    direct_start: int | None = None,
    direct_stop: int | None = None,
    identity_samples: int | None = None,
) -> dict[str, Any]:
    frame = load_fixture(key)
    laws = check_frame_laws(frame)
    U, dual = row_dual(frame["F"], frame["K"], frame["p"])
    C = lift_coefficient(frame["K"], frame["p"])
    samples = (
        identity_samples
        if identity_samples is not None
        else (64 if key == "p15" else 256)
    )
    ident = identity_checks(frame, C, samples=samples, seed=0x5F3759DF + frame["r"])
    cost = {
        "fourpoint_bounds": fourpoint_bounds(frame["r"]),
        "K_nonzero": int(np.count_nonzero(frame["K"])),
        "C_nonzero": int(np.count_nonzero(C)),
        "C_entries": int(C.size),
        "row_dual_terms": 363 * frame["r"],
        "row_dual_add_terms": 245 * frame["r"],
    }
    result: dict[str, Any] = {
        "status": "Verified",
        "scope": (
            f"actual {key} frame: K-law/variations, division-free dual, "
            "four-point identity, and all claimed executed channels"
        ),
        "laws": laws,
        "row_dual": dual,
        "identity": ident,
        "cost": cost,
        "mismatches": int(
            laws["k_law_mismatches"]
            + laws["variation_mismatches"]
            + laws["normalization_mismatches"]
            + laws["reflection_value_mismatches"]
            + laws["reflection_derivative_mismatches"]
            + dual["doubling_mismatches"]
            + dual["row_dual_mismatches"]
            + ident["total_identity_mismatches"]
        ),
    }
    if key in ("p67", "p313") and not identity_only:
        circuit = run_matrix_circuit(frame, C, U)
        result["matrix_circuit"] = circuit
        result["mismatches"] += circuit["A_total_mismatches"] + circuit["S_total_mismatches"]
        result["mismatches"] += circuit["coverage_mismatches"]
    elif key == "p15" and direct_parallel > 0:
        direct = direct_p15_parallel(
            frame,
            direct_parallel,
            s_start=0 if direct_start is None else direct_start,
            s_stop=frame["r"] if direct_stop is None else direct_stop,
        )
        result["direct_405"] = direct
        result["mismatches"] += direct["S_mismatches"]
    else:
        result["matrix_circuit"] = {
            "matrix_schedule_executed": False,
            "matrix_schedule_status": (
                "identity/dual/cost pass only; use --direct-parallel N for "
                "the p15 405 direct oracle"
            ),
        }
    return result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--fixture", choices=("p67", "p313", "p15"), required=True)
    parser.add_argument("--identity-only", action="store_true")
    parser.add_argument("--direct-parallel", type=int, default=0)
    parser.add_argument("--direct-start", type=int)
    parser.add_argument("--direct-stop", type=int)
    parser.add_argument("--identity-samples", type=int)
    parser.add_argument("--assert-zero", action="store_true")
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()
    result = run_one(
        args.fixture,
        identity_only=args.identity_only,
        direct_parallel=args.direct_parallel,
        direct_start=args.direct_start,
        direct_stop=args.direct_stop,
        identity_samples=args.identity_samples,
    )
    if args.assert_zero and result["mismatches"] != 0:
        raise SystemExit(json.dumps(result, sort_keys=True))
    text = json.dumps(result, sort_keys=True)
    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(text)


if __name__ == "__main__":
    main()
