#!/usr/bin/env python3
"""Independent audit of 100538c lifted kernel + 6f57c07 dechirped shift readout.

Task: s4-lifted-kernel-separation-verify.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import itertools
import json
import os
import platform
import random
import resource
import subprocess
import sys
import tempfile
import time
from collections import Counter
from math import gcd
from pathlib import Path

import numpy as np
from flint import nmod_mat, nmod_poly

ROOT = Path(__file__).resolve().parent.parent
CANDIDATE_COMMIT = "100538c9a843c2cb52c683781c1bcda5d4b240d7"
DECHIRPED_COMMIT = "6f57c075057fdd10c7cb7cf9674176f0f850c512"

cf = deep = full = sb = stream = None


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _peak_rss_kib() -> int:
    try:
        for line in Path("/proc/self/status").read_text().splitlines():
            if line.startswith("VmHWM:"):
                return int(line.split()[1])
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss


def _norm(x):
    if isinstance(x, dict):
        return {str(k): _norm(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_norm(v) for v in x]
    if isinstance(x, np.generic):
        return int(x)
    if isinstance(x, np.ndarray):
        return _norm(x.tolist())
    return x


def _load_candidate(root: Path):
    global cf, deep, full, sb, stream
    sys.path[:0] = [
        str(root / "scripts"),
        str(root / "prototypes"),
        str(root / "artifacts" / "prime-field-formal-source"),
        str(root / "src"),
    ]
    import check_formal as _cf
    import deep_compress_probe as _deep
    import geom_e2e_full as _full
    import s3_scalable_b as _sb
    import s4_k4_stream_noquadratic as _stream
    cf, deep, full, sb, stream = _cf, _deep, _full, _sb, _stream


# ---------------- independent exact linear algebra ----------------

def _rank_mod(M, p):
    A = [[int(v) % p for v in row] for row in M]
    m = len(A)
    if m == 0:
        return 0
    n = len(A[0])
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, m) if A[i][c]), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        iv = pow(A[r][c], -1, p)
        A[r] = [(x * iv) % p for x in A[r]]
        for i in range(m):
            if i != r and A[i][c]:
                f = A[i][c]
                A[i] = [(x - f * y) % p for x, y in zip(A[i], A[r])]
        r += 1
        if r == m:
            break
    return r


def _rank_flint(M, p):
    A = [list(map(int, row)) for row in M]
    _, rk = nmod_mat(A, p).rref()
    return int(rk)


def _det_mod(A, p):
    n = len(A)
    B = [[int(v) % p for v in row] for row in A]
    det = 1
    for c in range(n):
        piv = next((i for i in range(c, n) if B[i][c]), None)
        if piv is None:
            return 0
        if piv != c:
            B[c], B[piv] = B[piv], B[c]
            det = (-det) % p
        det = det * B[c][c] % p
        iv = pow(B[c][c], -1, p)
        for i in range(c + 1, n):
            if B[i][c]:
                f = B[i][c] * iv % p
                B[i] = [(x - f * y) % p for x, y in zip(B[i], B[c])]
    return det % p


def _inv_mod(A, p):
    n = len(A)
    aug = [
        [int(A[i][j]) % p for j in range(n)]
        + [1 if i == j else 0 for j in range(n)]
        for i in range(n)
    ]
    for c in range(n):
        piv = next(i for i in range(c, n) if aug[i][c])
        aug[c], aug[piv] = aug[piv], aug[c]
        iv = pow(aug[c][c], -1, p)
        aug[c] = [(x * iv) % p for x in aug[c]]
        for i in range(n):
            if i != c and aug[i][c]:
                f = aug[i][c]
                aug[i] = [(x - f * y) % p for x, y in zip(aug[i], aug[c])]
    return [row[n:] for row in aug]


def _find_minor(M, k, p):
    n = len(M)
    A = [[int(M[i][j]) % p for j in range(n)] for i in range(n)]
    row_ids = list(range(n))
    cols = []
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, n) if A[i][c]), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        row_ids[r], row_ids[piv] = row_ids[piv], row_ids[r]
        iv = pow(A[r][c], -1, p)
        A[r] = [(x * iv) % p for x in A[r]]
        for i in range(n):
            if i != r and A[i][c]:
                f = A[i][c]
                A[i] = [(x - f * y) % p for x, y in zip(A[i], A[r])]
        cols.append(c)
        r += 1
        if r == k:
            break
    if r < k:
        return None
    rows = row_ids[:k]
    sub = [[int(M[i][j]) % p for j in cols] for i in rows]
    det = _det_mod(sub, p)
    return {"rows": rows, "cols": cols, "det": det, "nonzero": bool(det)}


def _minor_certificate_check(M, cert, p):
    if cert is None:
        return True
    sub = [
        [int(M[i][j]) % p for j in cert["cols"]]
        for i in cert["rows"]
    ]
    return _det_mod(sub, p) == int(cert["det"]) % p and int(cert["det"]) % p != 0


# ---------------- independent lifted kernel checks ----------------

def _mon6(X, p):
    X = np.asarray(X, dtype=np.int64)
    x0, x1, x2 = X[..., 0], X[..., 1], X[..., 2]
    return np.stack(
        [x2 * x2, x2 * x1, x1 * x1, x2 * x0, x1 * x0, x0 * x0],
        axis=-1,
    ) % p


def _dmon6(X, dX, p):
    X = np.asarray(X, dtype=np.int64)
    dX = np.asarray(dX, dtype=np.int64)
    x0, x1, x2 = X[..., 0], X[..., 1], X[..., 2]
    d0, d1, d2 = dX[..., 0], dX[..., 1], dX[..., 2]
    return np.stack([
        2 * x2 * d2,
        d2 * x1 + x2 * d1,
        2 * x1 * d1,
        d2 * x0 + x2 * d0,
        d1 * x0 + x1 * d0,
        2 * x0 * d0,
    ], axis=-1) % p


def _outer4(vs, p):
    T = vs[0][:, None, None, None] * vs[1][None, :, None, None] % p
    T = T * vs[2][None, None, :, None] % p
    T = T * vs[3][None, None, None, :] % p
    return T


def _ref_k4(K4, X, Y, p):
    """Independent contraction of K1^{tensor 4}(X outer Y)."""
    M = np.multiply.outer(X.reshape(-1), Y.reshape(-1)).reshape([6] * 8) % p
    labels = [("x", f) for f in range(4)] + [("y", f) for f in range(4)]
    for f in reversed(range(4)):
        px = labels.index(("x", f))
        py = labels.index(("y", f))
        M = np.moveaxis(M, (px, py), (-2, -1))
        labels = [z for z in labels if z not in (("x", f), ("y", f))]
        M = np.tensordot(
            M, K4, axes=([M.ndim - 2, M.ndim - 1], [2, 3])
        ) % p
        labels += [("a", f), ("b", f)]
    perm = (
        [labels.index(("a", f)) for f in range(4)]
        + [labels.index(("b", f)) for f in range(4)]
    )
    return M.transpose(perm).reshape(81, 81) % p


def _direct_paired(C, v, w, r, p):
    W = np.zeros((81, 81), dtype=np.int64)
    for h in range(r):
        for j in range(r):
            u1 = [(h * int(v[f]) + j * int(w[f])) % r for f in range(4)]
            u2 = [(h * int(v[f]) - j * int(w[f])) % r for f in range(4)]
            T1 = C[u1[0]]
            for f in range(1, 4):
                T1 = np.multiply.outer(T1, C[u1[f]]) % p
            T2 = C[u2[0]]
            for f in range(1, 4):
                T2 = np.multiply.outer(T2, C[u2[f]]) % p
            W = (W + np.multiply.outer(T1.reshape(-1), T2.reshape(-1)) % p) % p
    return W


def _orbit_multiplicity(p, A, B, P, r, v, w):
    _F, _hs, hsv, _src, _e3 = stream._setup_hs_fast(p, A, B)
    _C, _dC, lam_info = stream._build_lambda_info(p, A, B, P, r, hsv)
    a = [(int(vv) % r, int(ww) % r) for vv, ww in zip(v, w)]
    G = stream._find_group(a, r, list(lam_info.keys()))
    mats = list(G.keys())
    seen = set()
    sizes = []
    for h in range(r):
        for j in range(r):
            if (h, j) in seen:
                continue
            orb = {
                ((h * M[0] + j * M[1]) % r,
                 (h * M[2] + j * M[3]) % r)
                for M in mats
            }
            seen.update(orb)
            sizes.append(len(orb))
    bad = [24 if s == 1 else s for s in sizes]
    return {
        "group_order": len(G),
        "orbit_count": len(sizes),
        "orbit_size_histogram": {
            str(k): sizes.count(k) for k in sorted(set(sizes))
        },
        "multiplicity_sum": int(sum(sizes)),
        "r_squared": r * r,
        "sum_equals_r2": bool(sum(sizes) == r * r),
        "singleton_times_24_negative_sum": int(sum(bad)),
        "singleton_times_24_detected": bool(sum(bad) != r * r),
    }


VALUE_PIVOTS = [(0, 0, 0, 0), (0, 1, 1, 1), (2, 2, 2, 2)]
DERIV_PIVOTS = [
    (0, (0, 0, 1, 2)), (0, (0, 0, 2, 1)), (0, (0, 1, 0, 2)),
    (0, (0, 1, 2, 0)), (0, (0, 2, 0, 1)), (0, (0, 2, 1, 0)),
    (0, (1, 0, 0, 2)), (0, (1, 0, 2, 0)), (0, (1, 2, 0, 0)),
    (0, (1, 2, 2, 2)), (0, (2, 0, 0, 1)), (0, (2, 0, 1, 0)),
    (0, (2, 1, 0, 0)), (0, (2, 1, 2, 2)), (0, (2, 2, 1, 2)),
    (0, (2, 2, 2, 1)),
]


def _raw_kernel_checks(C, dC, v, w, r, p):
    hh = np.repeat(np.arange(r, dtype=np.int64), r)
    jj = np.tile(np.arange(r, dtype=np.int64), r)
    us = np.stack(
        [(hh * int(v[f]) + jj * int(w[f])) % r for f in range(4)], axis=1
    )
    mats = {}
    for k, idx in enumerate(VALUE_PIVOTS):
        a = [C[us[:, f], idx[f]] for f in range(4)]
        mats[f"v{k}"] = (
            a[0] * a[1] % p * a[2] % p * a[3] % p
        ).reshape(r, r)
    for k, (dd, idx) in enumerate(DERIV_PIVOTS):
        a = [
            dC[us[:, f], idx[f]] if f == dd else C[us[:, f], idx[f]]
            for f in range(4)
        ]
        mats[f"d{k}"] = (
            a[0] * a[1] % p * a[2] % p * a[3] % p
        ).reshape(r, r)
    ranks = {k: _rank_mod(M.tolist(), p) for k, M in mats.items()}
    value_ranks = [ranks[f"v{k}"] for k in range(3)]
    deriv_max = max(ranks[f"d{k}"] for k in range(16))
    best_key = max((f"v{k}" for k in range(3)), key=lambda k: ranks[k])
    best_mat = mats[best_key]
    minor20 = _find_minor(best_mat.tolist(), 20, p) if ranks[best_key] >= 20 else None
    minor31 = _find_minor(best_mat.tolist(), 31, p) if ranks[best_key] >= 31 else None
    return {
        "value_kernel_ranks": value_ranks,
        "deriv_kernel_max_rank": int(deriv_max),
        "max_value_rank": int(max(value_ranks)),
        "best_value_kernel": best_key,
        "minor_20x20": minor20,
        "minor_31x31": minor31,
        "r_minus_R_B1_equality": bool(max(value_ranks) <= (r - 1) + 1),
        "r_minus_R_B0_violation": bool(max(value_ranks) > (r - 1)),
    }


def _readout_counterexample():
    p, r, g = 103, 17, 8
    def F(m, a, b, t):
        total = 0
        for h in range(r):
            e = (m * (1 + t * t) * h * h + (a + b * t) * h) % r
            total = (total + pow(g, e, p)) % p
        return total
    reps = (
        [(0, 0), (0, 1), (0, 2)]
        + [(1, b) for b in range(-2, 3)]
        + [(2, b) for b in range(-2, 3)]
    )
    M = [[F(2, a, b, t) for a, b in reps] for t in range(r)]
    det13 = _det_mod([M[t] for t in range(13)], p)
    M14 = [M[t] + [F(1, 1, 1, t)] for t in list(range(13)) + [16]]
    det14 = _det_mod(M14, p)
    # Independent check of candidate's original C/K construction and raising columns.
    C = np.array([
        [pow(g, (u * u + b * u) % r, p) for b in (-1, 0, 1)]
        for u in range(r)
    ], dtype=np.int64) % p
    pairs = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
    first = {}
    for idx, (i, j) in enumerate(pairs):
        first.setdefault((i - 1) + (j - 1), idx)
    out_pairs = [(b, c) for b in (-1, 0, 1) for c in (-1, 0, 1)]
    K = np.zeros((9, 36), dtype=np.int64)
    for row, (b, c) in enumerate(out_pairs):
        K[row, first[b + c] * 6 + first[b - c]] = 1
    def mon2(vec):
        vec = np.asarray(vec, dtype=np.int64) % p
        return np.array([vec[i] * vec[j] % p for i, j in pairs], dtype=np.int64)
    ident = True
    for u in range(r):
        for vv in range(r):
            ab = np.multiply.outer(mon2(C[u]), mon2(C[vv])).reshape(-1) % p
            if not np.array_equal(
                (K @ ab).reshape(3, 3) % p,
                np.multiply.outer(C[(u + vv) % r], C[(u - vv) % r]) % p,
            ):
                ident = False
                break
        if not ident:
            break
    return {
        "p": p, "r": r, "g": g,
        "distinct_C_values": int(len({tuple(row) for row in C.tolist()})),
        "K_rank": _rank_mod(K.tolist(), p),
        "K_identity_exact": bool(ident),
        "paired_13x13_det": int(det13),
        "paired_13x13_nonzero": bool(det13 != 0),
        "appended_14x14_det": int(det14),
        "appended_14x14_nonzero": bool(det14 != 0),
        "no_universal_linear_readout": bool(det13 != 0 and det14 != 0),
    }


def _verify_lifted(cand_root, dech_root, cand_json_path, replay_json_path):
    committed = json.loads(cand_json_path.read_text())
    replay = json.loads(replay_json_path.read_text())
    inp = {}
    for rel, expected in committed.get("input_sha256", {}).items():
        actual = _sha256(cand_root / rel)
        inp[rel] = {"expected": expected, "actual": actual, "match": actual == expected}
    # non-timing replay equality
    c2 = json.loads(json.dumps(committed))
    r2 = json.loads(json.dumps(replay))
    c2.pop("peak_rss_kib", None); r2.pop("peak_rss_kib", None)
    c2.pop("wall_seconds", None); r2.pop("wall_seconds", None)
    for rows in (c2["rows"], r2["rows"]):
        for row in rows:
            for k in ("wall_seconds", "lifted_wall_seconds",
                      "k4_apply_wall_seconds", "direct_paired_wall_seconds"):
                row.pop(k, None)
    replay_equal = c2 == r2

    rows_out = []
    all_lifted_ok = True
    all_direct_ok = True
    all_ranks_ok = True
    all_minors_ok = True
    all_neg_ok = True
    all_cost_ok = True
    all_phys_negative = True
    for curve, crow in zip(
        [
            {"name": "canonical_p19_r13", "p": 19, "A": 0, "B": 2, "P": (4, 3), "r": 13, "t": 7},
            {"name": "larger_p37_r31", "p": 37, "A": 5, "B": 11, "P": (0, 14), "r": 31, "t": 12},
            {"name": "larger_p67_r73", "p": 67, "A": 0, "B": 2, "P": (2, 12), "r": 73, "t": 3},
            {"name": "larger_p313_r349", "p": 313, "A": 0, "B": 10, "P": (1, 18), "r": 349, "t": 17},
            {"name": "larger_p1033_r1087", "p": 1033, "A": 0, "B": 5, "P": (1, 218), "r": 1087, "t": 7},
            {"name": "p15_p16477_r16693", "p": 16477, "A": 0, "B": 2, "P": (14928, 11036), "r": 16693, "t": 7},
        ],
        committed["rows"],
    ):
        name, p, A, B, P, r, t = (
            curve[k] for k in ("name", "p", "A", "B", "P", "r", "t")
        )
        Q = full._ec_mul_fp(p, A, t, P)
        C, dC = cf.frames(p, A, B, P, r)
        C = np.array(C, dtype=np.int64) % p
        dC = np.array(dC, dtype=np.int64) % p
        ex = sb.extract_B(p, A, P, Q, r)
        v = np.array(ex["vmod"], dtype=np.int64)
        w = np.array(ex["wmod"], dtype=np.int64)
        Kraw, K_rank_flint, K_rows, _Kinfo = deep.fast_k(p, A, B)
        Kmat = np.array(Kraw, dtype=np.int64).reshape(9, 36) % p
        K4 = Kmat.reshape(3, 3, 6, 6)
        K1_rank = _rank_mod(Kmat.tolist(), p)
        # lifted identity
        if r <= 73:
            U, V = np.meshgrid(np.arange(r), np.arange(r), indexing="ij")
            U = U.reshape(-1); V = V.reshape(-1)
        else:
            rng = np.random.default_rng(20261222)
            U = rng.integers(0, r, size=2000)
            V = rng.integers(0, r, size=2000)
        A_in = np.einsum(
            "ni,nj->nij", _mon6(C[U], p), _mon6(C[V], p)
        ).reshape(len(U), 36) % p
        got = (A_in @ Kmat.T) % p
        exp = np.einsum(
            "ni,nj->nij", C[(U + V) % r], C[(U - V) % r]
        ).reshape(len(U), 9) % p
        lifted_ok = bool(np.array_equal(got, exp))
        all_lifted_ok = all_lifted_ok and lifted_ok
        # physical dC fixed-K negative
        u0, v0 = (1 % r, 2 % r) if r > 2 else (0, 0)
        ab_lin = (
            np.multiply.outer(_dmon6(C[u0], dC[u0], p), _mon6(C[v0], p))
            + np.multiply.outer(_mon6(C[u0], p), _dmon6(C[v0], dC[v0], p))
        ).reshape(-1) % p
        lin_got = (Kmat @ ab_lin).reshape(3, 3) % p
        lin_exp = (
            np.multiply.outer(dC[(u0 + v0) % r], C[(u0 - v0) % r])
            + np.multiply.outer(C[(u0 + v0) % r], dC[(u0 - v0) % r])
        ) % p
        phys = bool(np.array_equal(lin_got, lin_exp))
        all_phys_negative = all_phys_negative and (not phys)
        # paired sums
        V2C = _mon6(C, p)
        Xsum = np.zeros((6, 6, 6, 6), dtype=np.int64)
        Ysum = np.zeros((6, 6, 6, 6), dtype=np.int64)
        for h in range(r):
            Xsum += _outer4(V2C[(h * v) % r], p)
        for j in range(r):
            Ysum += _outer4(V2C[(j * w) % r], p)
        Xsum %= p; Ysum %= p
        W_ref = _ref_k4(K4, Xsum, Ysum, p)
        direct_ok = None
        if r <= 349:
            W_dir = _direct_paired(C, v, w, r, p)
            direct_ok = bool(np.array_equal(W_ref, W_dir))
            all_direct_ok = all_direct_ok and direct_ok
        # cost
        per_outer = 6 * 6 + 6**3 + 6**4
        outer_muls = 2 * r * per_outer
        stage_sizes = [9 * 6**6, 81 * 6**4, 729 * 6**2, 6561]
        k4_muls = 1296 * 1296 + 36 * sum(stage_sizes)
        total_muls = outer_muls + k4_muls
        cost_ok = (
            int(crow["lifted_outer_muls"]) == outer_muls
            and int(crow["k4_apply_muls"]) == k4_muls
            and int(crow["total_lifted_muls"]) == total_muls
            and abs(float(crow["ratio_lifted_to_39r2"]) - total_muls / (39 * r * r)) < 1e-9
        )
        all_cost_ok = all_cost_ok and cost_ok
        # multiplicity
        mult = _orbit_multiplicity(p, A, B, P, r, v, w) if r <= 349 else None
        if mult is not None:
            all_neg_ok = (
                all_neg_ok
                and mult["sum_equals_r2"]
                and mult["singleton_times_24_detected"]
                and _norm(mult) == _norm(crow["multiplicity"])
            )
        # raw ranks / minors
        raw = _raw_kernel_checks(C, dC, v, w, r, p) if r <= 73 else None
        if raw is not None:
            ranks_ok = (
                raw["value_kernel_ranks"] == crow["raw_rank"]["value_kernel_ranks"]
                and raw["deriv_kernel_max_rank"] == crow["raw_rank"]["deriv_kernel_max_rank"]
                and raw["max_value_rank"] == crow["raw_rank"]["max_value_rank"]
                and raw["best_value_kernel"] == crow["raw_rank"]["best_value_kernel"]
            )
            # Independent nonzero minors plus verification of candidate certificates.
            minor_ok = True
            for key in ("minor_20x20", "minor_31x31"):
                if crow["raw_rank"][key] is not None:
                    minor_ok = minor_ok and _minor_certificate_check(
                        raw_kernel_matrix(C, dC, v, w, r, p, crow["raw_rank"]["best_value_kernel"]),
                        crow["raw_rank"][key], p,
                    )
            for key, needed in (("minor_20x20", 20), ("minor_31x31", 31)):
                if raw["max_value_rank"] >= needed:
                    minor_ok = minor_ok and raw[key] is not None and raw[key]["det"] != 0
            all_ranks_ok = all_ranks_ok and ranks_ok
            all_minors_ok = all_minors_ok and minor_ok
        # candidate replay/shared numeric checks
        match_fields = (
            int(crow["K1_rank"]) == K1_rank
            and int(crow["K4_rank"]) == K1_rank**4
            and int(crow["K_rank_flint"]) == K_rank_flint == 323
            and int(crow["K_rows"]) == K_rows == 328
            and int(crow["distinct_C_values"]) == len({tuple(x) for x in C.tolist()})
            and bool(crow["lifted_value_identity_exact"]) == lifted_ok
            and bool(crow["physical_dC_fixedK_linearization_exact"]) == phys
            and int(crow["Xsum_nonzero"]) == int(np.count_nonzero(Xsum))
            and int(crow["Ysum_nonzero"]) == int(np.count_nonzero(Ysum))
            and int(crow["W_lift_nonzero"]) == int(np.count_nonzero(W_ref))
            and (direct_ok is None or bool(crow["direct_paired_exact"]) == direct_ok)
        )
        rows_out.append({
            "name": name, "p": p, "r": r, "r2": r * r,
            "K1_rank": K1_rank, "K4_rank": K1_rank**4,
            "K_rank_flint": K_rank_flint, "K_rows": K_rows,
            "distinct_C_values": len({tuple(x) for x in C.tolist()}),
            "pairs_checked": int(len(U)),
            "lifted_identity_exact": lifted_ok,
            "physical_dC_fixedK_linearization_exact": phys,
            "Xsum_nonzero": int(np.count_nonzero(Xsum)),
            "Ysum_nonzero": int(np.count_nonzero(Ysum)),
            "W_lift_nonzero": int(np.count_nonzero(W_ref)),
            "direct_paired_exact": direct_ok,
            "lifted_outer_muls": outer_muls,
            "k4_apply_muls": k4_muls,
            "total_lifted_muls": total_muls,
            "ratio_lifted_to_39r2": total_muls / (39 * r * r),
            "multiplicity": mult,
            "raw_rank": raw,
            "candidate_match": bool(match_fields),
            "cost_match": bool(cost_ok),
        })
    ce = _readout_counterexample()
    ce_c = committed["readout_counterexample"]
    ce["candidate_paired_rank"] = int(ce_c["paired_matrix_rank"])
    ce["candidate_target_coordinate"] = int(
        ce_c["unpaired_coordinate_that_raises_rank"]
    )
    ce["candidate_unpaired_rank_with_target"] = int(
        ce_c["unpaired_rank_with_target"]
    )
    ce["candidate_all_raising_columns"] = list(ce_c["all_raising_columns"])
    ce_match = (
        ce_c["paired_matrix_rank"] == 13
        and ce_c["unpaired_coordinate_that_raises_rank"] == 4
        and ce_c["unpaired_rank_with_target"] == 14
        and ce_c["K_identity_exact"] is True
        and ce_c["no_universal_linear_readout"] is True
        and ce["no_universal_linear_readout"] is True
        and ce["paired_13x13_det"] == 20
        and ce["appended_14x14_det"] == 16
        and ce_c["all_raising_columns"] == [4, 22, 58, 76]
    )
    return {
        "candidate_commit": CANDIDATE_COMMIT,
        "input_hashes": inp,
        "replay_non_timing_equal": bool(replay_equal),
        "rows": rows_out,
        "lifted_identity_all_ok": bool(all_lifted_ok),
        "direct_paired_all_ok": bool(all_direct_ok),
        "raw_ranks_match": bool(all_ranks_ok),
        "minor_certificates_ok": bool(all_minors_ok),
        "negative_controls_ok": bool(all_neg_ok and all_phys_negative),
        "cost_counts_ok": bool(all_cost_ok),
        "readout_counterexample": ce,
        "readout_counterexample_matches_candidate": bool(ce_match),
    }


def raw_kernel_matrix(C, dC, v, w, r, p, key):
    hh = np.repeat(np.arange(r, dtype=np.int64), r)
    jj = np.tile(np.arange(r, dtype=np.int64), r)
    us = np.stack(
        [(hh * int(v[f]) + jj * int(w[f])) % r for f in range(4)], axis=1
    )
    if key.startswith("v"):
        idx = VALUE_PIVOTS[int(key[1:])]
        a = [C[us[:, f], idx[f]] for f in range(4)]
    else:
        dd, idx = DERIV_PIVOTS[int(key[1:])]
        a = [
            dC[us[:, f], idx[f]] if f == dd else C[us[:, f], idx[f]]
            for f in range(4)
        ]
    return (a[0] * a[1] % p * a[2] % p * a[3] % p).reshape(r, r).tolist()


# ---------------- independent dechirped shift checks ----------------

def _shift_matrix(E, p):
    r = len(E)
    A = [[0] * r for _ in range(3 * r)]
    for y in range(r):
        for x in range(r):
            row_e = E[(x + y) % r]
            for i in range(3):
                A[i * r + x][y] = int(row_e[i]) % p
    return A


def _basis_L(A, base_cols, row_sel, p):
    m = len(A); r = len(A[0]); s = len(base_cols)
    B = [[int(A[i][j]) % p for j in base_cols] for i in range(m)]
    Mmat = [[B[i][j] % p for j in range(s)] for i in row_sel]
    Minv = _inv_mod(Mmat, p)
    L = []
    for y in range(r):
        rhs = [int(A[i][y]) % p for i in row_sel]
        L.append([
            sum(Minv[a][b] * rhs[b] for b in range(s)) % p
            for a in range(s)
        ])
    # verify A = B L, L[k_b]=e_b
    bl_ok = all(
        (sum(B[i][a] * L[y][a] for a in range(s)) % p) == int(A[i][y]) % p
        for i in range(m) for y in range(r)
    )
    norm_ok = all(
        L[kb][b] == (1 if a == b else 0)
        for a, kb in enumerate(base_cols) for b in range(s)
    )
    return L, bl_ok, norm_ok


def _synthetic_probe(p, r, row):
    # find q matching candidate's deterministic search
    q = None
    for g in range(2, p):
        cand_q = pow(g, (p - 1) // r, p)
        if cand_q != 1 and pow(cand_q, r, p) == 1:
            q = cand_q
            break
    C = np.array([
        [pow(q, (u * u + b * u) % r, p) for b in (-1, 0, 1)]
        for u in range(r)
    ], dtype=np.int64) % p
    dC = (np.array([2, 3, 5], dtype=np.int64) % p)[None, :] * C % p
    # K and full identity verification
    pairs2 = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
    first = {}
    for idx, (i, j) in enumerate(pairs2):
        first.setdefault((i - 1) + (j - 1), idx)
    out_pairs = [(b, c) for b in (-1, 0, 1) for c in (-1, 0, 1)]
    K = np.zeros((9, 36), dtype=np.int64)
    for row_i, (b, c) in enumerate(out_pairs):
        K[row_i, first[b + c] * 6 + first[b - c]] = 1
    def mon2(vv):
        vv = np.asarray(vv, dtype=np.int64) % p
        return np.array([vv[i] * vv[j] % p for i, j in pairs2], dtype=np.int64)
    ident = True
    if r <= 20:
        for u in range(r):
            for vv in range(r):
                ab = np.multiply.outer(mon2(C[u]), mon2(C[vv])).reshape(-1) % p
                if not np.array_equal(
                    (K @ ab).reshape(3, 3) % p,
                    np.multiply.outer(C[(u + vv) % r], C[(u - vv) % r]) % p,
                ):
                    ident = False; break
            if not ident: break
    else:
        rng = np.random.default_rng(20261222)
        U = rng.integers(0, r, size=4000)
        V = rng.integers(0, r, size=4000)
        A_in = np.einsum(
            "ni,nj->nij",
            np.stack([mon2(X) for X in C[U]]),
            np.stack([mon2(X) for X in C[V]]),
        ).reshape(len(U), 36) % p
        got = (A_in @ K.T) % p
        exp = np.einsum(
            "ni,nj->nij", C[(U + V) % r], C[(U - V) % r]
        ).reshape(len(U), 9) % p
        ident = bool(np.array_equal(got, exp))
    # dechirp
    E = np.zeros_like(C); D = np.zeros_like(dC)
    for u in range(r):
        fac = pow(pow(q, -1, p), u * u, p)
        E[u] = C[u] * fac % p
        D[u] = dC[u] * fac % p
    A = _shift_matrix(E, p)
    s = _rank_mod(A, p) if r <= 20 else _rank_flint(A, p)
    base_cols = list(row["base_cols"]); row_sel = list(row["row_sel"])
    L, bl_ok, norm_ok = _basis_L(A, base_cols, row_sel, p)
    minor_det = _det_mod(
        [[A[i][j] for j in base_cols] for i in row_sel], p
    )
    rec_E = True; rec_D = True
    for y in range(r):
        for x in range(r):
            for i in range(3):
                lhsE = int(E[(x + y) % r][i]) % p
                rhsE = sum(L[y][b] * int(E[(x + base_cols[b]) % r][i]) for b in range(s)) % p
                lhsD = int(D[(x + y) % r][i]) % p
                rhsD = sum(L[y][b] * int(D[(x + base_cols[b]) % r][i]) for b in range(s)) % p
                if lhsE != rhsE: rec_E = False
                if lhsD != rhsD: rec_D = False
    poly_div = None
    if base_cols == list(range(s)):
        a = L[s]
        vec = [1] + [0] * (s - 1)
        for _ in range(r):
            top = vec[-1]
            new = [0] * s
            new[0] = top * a[0] % p
            for i in range(1, s):
                new[i] = (vec[i - 1] + top * a[i]) % p
            vec = new
        poly_div = bool(vec == [1] + [0] * (s - 1))
    # q^2 negative
    E2 = np.zeros_like(C)
    for u in range(r):
        fac = pow(pow(q * q % p, -1, p), u * u, p)
        E2[u] = C[u] * fac % p
    s2 = _rank_mod(_shift_matrix(E2, p), p) if r <= 20 else _rank_flint(_shift_matrix(E2, p), p)
    # plane and direct 405
    v = tuple(int(x) for x in row["plane_v"]); w = tuple(int(x) for x in row["plane_w"])
    isotropic = (
        sum(x * x for x in v) % r == 0
        and sum(x * x for x in w) % r == 0
        and sum(a * b for a, b in zip(v, w)) % r == 0
    )
    S_dir, Sd_dir = _direct_405(C, dC, v, w, r, p)
    Sr, Sdr, cinfo = _reconstruct_coordinate(E, D, L, base_cols, v, w, p, r, s)
    Sr_flat = Sr.reshape(-1)
    Sdr_flat = [x.reshape(-1) for x in Sdr]
    all405 = bool(
        np.array_equal(Sr_flat, S_dir)
        and all(np.array_equal(Sdr_flat[d], Sd_dir[d]) for d in range(4))
    )
    dropped = any(not np.array_equal(S_dir, Sd_dir[d]) for d in range(4))
    # homogeneous scaling and pointwise scaling
    lam = 3 % p
    E_sc = E * lam % p; D_sc = D * lam % p
    s_sc = _rank_flint(_shift_matrix(E_sc, p), p) if r > 20 else _rank_mod(_shift_matrix(E_sc, p), p)
    S_sc_dir, Sd_sc_dir = _direct_405(
        C * lam % p, dC * lam % p, v, w, r, p
    )
    lam4 = pow(lam, 4, p)
    hom405 = bool(
        np.array_equal(S_sc_dir, S_dir * lam4 % p)
        and all(
            np.array_equal(Sd_sc_dir[d], Sd_dir[d] * lam4 % p)
            for d in range(4)
        )
    )
    G = random.Random(999)
    gvec = np.array([G.randrange(1, p) for _ in range(r)], dtype=np.int64)
    s_bad = _rank_flint(_shift_matrix(E * gvec[:, None] % p, p), p) if r > 20 else _rank_mod(_shift_matrix(E * gvec[:, None] % p, p), p)
    coord_work = r * s * s
    return {
        "p": p, "r": r, "q": q,
        "q_order_exact": bool(q != 0 and pow(q, r, p) == 1 and q != 1),
        "K_identity_exact": bool(ident),
        "isotropic_plane": bool(isotropic),
        "shift_rank_s": int(s),
        "base_cols": base_cols, "row_sel": row_sel,
        "minor_det": int(minor_det), "minor_nonzero": bool(minor_det != 0),
        "L_verifies_A": bool(bl_ok), "L_normalization_ok": bool(norm_ok),
        "recurrence_E_exact": bool(rec_E),
        "recurrence_D_same_L_exact": bool(rec_D),
        "minimal_poly_divides_zr_minus1": poly_div,
        "q_squared_shift_rank": int(s2),
        "q_squared_degrades": bool(s2 != s and s2 == r),
        "value_81_exact": bool(np.array_equal(Sr_flat, S_dir)),
        "deriv_4x81_exact": [bool(np.array_equal(Sdr_flat[d], Sd_dir[d])) for d in range(4)],
        "all_405_exact": bool(all405),
        "coordinate_det": int(cinfo["det"]),
        "negative_dropped_derivative_detected": bool(dropped),
        "homogeneous_scaling_rank_preserved": bool(s_sc == s),
        "homogeneous_scaling_405_scaled_lambda4_independent": bool(hom405),
        "pointwise_random_scaling_rank": int(s_bad),
        "pointwise_scaling_breaks_rank": bool(s_bad != s),
        "direct_r2_work_units": int(r * r),
        "coordinate_work_units_rs2": int(coord_work),
        "work_reduction_ratio": float(r * r / coord_work),
        "s_is_o_r": bool(s < r),
        "candidate_match": bool(
            abs(q - row["q"]) == 0
            and s == row["shift_rank_s"]
            and base_cols == row["base_cols"]
            and row_sel == row["row_sel"]
            and minor_det == row["minor_det"]
            and rec_E == row["recurrence_E_exact"]
            and rec_D == row["recurrence_D_same_L_exact"]
            and s2 == row["q_squared_shift_rank"]
            and all405 == row["all_405_exact"]
            and dropped == row["negative_dropped_derivative_detected"]
            and s_sc == s and row["homogeneous_scaling_rank_preserved"]
            and s_bad == row["pointwise_random_scaling_rank"]
            and r * r == row["direct_r2_work_units"]
            and coord_work == row["coordinate_work_units_rs2"]
            and abs(r * r / coord_work - row["work_reduction_ratio"]) < 1e-12
            and hom405 == row["homogeneous_scaling_405_scaled_lambda4"]
        ),
    }


def _direct_405(C, dC, v, w, r, p):
    N = r * r
    hh = np.repeat(np.arange(r, dtype=np.int64), r)
    jj = np.tile(np.arange(r, dtype=np.int64), r)
    us = np.stack(
        [(hh * int(v[f]) + jj * int(w[f])) % r for f in range(4)], axis=1
    )
    def channel(dd):
        arrs = [
            (dC[us[:, f], :] if f == dd else C[us[:, f], :]).astype(np.int64)
            for f in range(4)
        ]
        T = arrs[0]
        for f in range(1, 4):
            T = np.einsum("...i,...j->...ij", T, arrs[f]).reshape(N, -1) % p
        return T.sum(axis=0, dtype=np.int64) % p
    return channel(None), [channel(d) for d in range(4)]


def _coordinate_coeffs(v, w, r, f0=0, f1=1):
    det = (int(v[f0]) * int(w[f1]) - int(v[f1]) * int(w[f0])) % r
    if gcd(det, r) != 1:
        raise ValueError("coordinate determinant not a unit")
    inv = pow(det, -1, r)
    out = {}
    for f in range(4):
        if f in (f0, f1):
            continue
        Acoef = ((int(v[f]) * int(w[f1]) - int(w[f]) * int(v[f1])) * inv) % r
        Bcoef = ((int(w[f]) * int(v[f0]) - int(v[f]) * int(w[f0])) * inv) % r
        out[f] = (Acoef, Bcoef)
    return det, out


def _reconstruct_coordinate(E, D, L, base_cols, v, w, p, r, s, f0=0, f1=1):
    det, co = _coordinate_coeffs(v, w, r, f0, f1)
    mixed = [f for f in range(4) if f not in (f0, f1)]
    f2, f3 = mixed
    A2, B2 = co[f2]; A3, B3 = co[f3]
    Xv = np.zeros((s, s, 3, 3, 3), dtype=object)
    Yv = np.zeros((s, s, 3), dtype=object)
    Xd = np.zeros((4, s, s, 3, 3, 3), dtype=object)
    Yd = np.zeros((4, s, s, 3), dtype=object)
    for X in range(r):
        u2 = (A2 * X) % r; u3 = (A3 * X) % r
        for a in range(s):
            u2k = (u2 + base_cols[a]) % r
            for b in range(s):
                u3k = (u3 + base_cols[b]) % r
                T = np.multiply.outer(E[X], E[u2k])
                T = np.multiply.outer(T, E[u3k]) % p
                Xv[a, b] = (Xv[a, b] + T) % p
                for dd in range(4):
                    if dd == f0:
                        Td = np.multiply.outer(D[X], E[u2k])
                    elif dd == f2:
                        Td = np.multiply.outer(E[X], D[u2k])
                    elif dd == f3:
                        Td = np.multiply.outer(E[X], E[u2k])
                    else:
                        Td = None
                    if Td is None:
                        continue
                    if dd in (f0,):
                        Td = np.multiply.outer(Td, E[u3k]) % p
                    elif dd == f2:
                        Td = np.multiply.outer(Td, E[u3k]) % p
                    else:
                        Td = np.multiply.outer(Td, D[u3k]) % p
                    Xd[dd, a, b] = (Xd[dd, a, b] + Td) % p
    for Y in range(r):
        b2 = (B2 * Y) % r; b3 = (B3 * Y) % r
        for a in range(s):
            La = int(L[b2][a]) % p
            for b in range(s):
                coef = La * int(L[b3][b]) % p
                Yv[a, b] = (Yv[a, b] + E[Y] * coef) % p
                for dd in range(4):
                    term = (D[Y] if dd == f1 else E[Y]) * coef % p
                    Yd[dd, a, b] = (Yd[dd, a, b] + term) % p
    Srec = np.zeros((3, 3, 3, 3), dtype=object)
    Sdrec = [np.zeros((3, 3, 3, 3), dtype=object) for _ in range(4)]
    for a in range(s):
        for b in range(s):
            full = (Xv[a, b][:, :, :, None] * Yv[a, b][None, None, None, :]) % p
            Srec = (Srec + full) % p
            for dd in range(4):
                Xdd = Xd[dd, a, b] if dd in (f0, f2, f3) else Xv[a, b]
                Ydd = Yd[dd, a, b] if dd == f1 else Yv[a, b]
                fulld = (Xdd[:, :, :, None] * Ydd[None, None, None, :]) % p
                Sdrec[dd] = (Sdrec[dd] + fulld) % p
    return Srec, Sdrec, {"det": int(det)}


def _primitive_dft_support(C, p, r):
    poly = nmod_poly([1] * r, p)
    _, facs = poly.factor()
    out = []
    Cint = np.asarray(C, dtype=np.int64) % p
    ts = np.arange(r, dtype=np.int64)
    for fpoly, _mult in facs:
        coeffs = [int(x) % p for x in fpoly.coeffs()]
        d = len(coeffs) - 1
        inv = pow(coeffs[-1], -1, p)
        coeffs = [(x * inv) % p for x in coeffs]
        qpow = np.zeros((r, d), dtype=np.int64)
        qpow[0, 0] = 1
        for e in range(1, r):
            prev = qpow[e - 1]
            top = int(prev[-1])
            outv = np.zeros(d, dtype=np.int64)
            outv[0] = (-top * coeffs[0]) % p
            if d > 1:
                outv[1:] = (
                    prev[:-1] - top * np.array(coeffs[1:d], dtype=np.int64)
                ) % p
            qpow[e] = outv
        nz_any = 0
        nz_coord = [0, 0, 0]
        for a in range(r):
            idx = (-(ts * ts) - a * ts) % r
            acc = (Cint.T @ qpow[idx]) % p
            if np.any(acc):
                nz_any += 1
                for i in range(3):
                    if np.any(acc[i]):
                        nz_coord[i] += 1
        out.append({"degree": d, "shift_rank": nz_any, "per_coord": nz_coord})
    return out


def _verify_dechirped(dech_root, dech_json_path, dech_replay_path, cand_root):
    committed = json.loads(dech_json_path.read_text())
    replay = json.loads(dech_replay_path.read_text())
    inp = {}
    for rel, expected in committed.get("input_sha256", {}).items():
        actual = _sha256(dech_root / rel)
        inp[rel] = {"expected": expected, "actual": actual, "match": actual == expected}
    c2 = json.loads(json.dumps(committed))
    r2 = json.loads(json.dumps(replay))
    c2.pop("peak_rss_kib", None); r2.pop("peak_rss_kib", None)
    c2.pop("wall_seconds", None); r2.pop("wall_seconds", None)
    for rows in (c2["synthetic_rows"], r2["synthetic_rows"],
                 c2["geometric_rows"], r2["geometric_rows"]):
        for row in rows:
            row.pop("wall_seconds", None)
    replay_equal = c2 == r2
    synth_out = []
    synth_ok = True
    for row in committed["synthetic_rows"]:
        got = _synthetic_probe(row["p"], row["r"], row)
        synth_ok = (
            synth_ok
            and got["candidate_match"]
            and got["q_order_exact"]
            and got["K_identity_exact"]
            and got["isotropic_plane"]
            and got["all_405_exact"]
            and got["recurrence_E_exact"]
            and got["recurrence_D_same_L_exact"]
            and got["minimal_poly_divides_zr_minus1"] is True
            and got["L_verifies_A"]
            and got["L_normalization_ok"]
            and got["minor_nonzero"]
            and got["q_squared_degrades"]
            and got["negative_dropped_derivative_detected"]
            and got["homogeneous_scaling_rank_preserved"]
            and got["homogeneous_scaling_405_scaled_lambda4_independent"]
            and got["pointwise_scaling_breaks_rank"]
        )
        synth_out.append(got)
    geom_out = []
    geom_q1_ok = True
    geom_prim_ok = True
    geom_rec_ok = True
    for row in committed["geometric_rows"]:
        name, p, r = row["name"], row["p"], row["r"]
        # frames from 100538c and dechirped archive are the same definition
        curve = {
            "canonical_p19_r13": (0, 2, (4, 3)),
            "larger_p37_r31": (5, 11, (0, 14)),
            "larger_p67_r73": (0, 2, (2, 12)),
            "larger_p313_r349": (0, 10, (1, 18)),
            "larger_p1033_r1087": (0, 5, (1, 218)),
        }[name]
        A, B, P = curve
        C, _dC = cf.frames(p, A, B, P, r)
        C = np.array(C, dtype=np.int64) % p
        A_mat = _shift_matrix(C, p)
        s1 = _rank_flint(A_mat, p)
        geom_q1_ok = geom_q1_ok and (s1 == r) and (row["q1_shift_rank"] == s1)
        rec_check = row.get("recurrence_check")
        rec_ind = None
        rec_ok = True
        if rec_check is not None:
            Lrc, bl_ok, norm_ok = _basis_L(
                A_mat, rec_check["base_cols"], rec_check["row_sel"], p
            )
            rec_exact = True
            for y in range(r):
                for x in range(r):
                    for i in range(3):
                        lhs = int(C[(x + y) % r][i]) % p
                        rhs = sum(
                            Lrc[y][b] * int(C[(x + rec_check["base_cols"][b]) % r][i])
                            for b in range(len(rec_check["base_cols"]))
                        ) % p
                        if lhs != rhs:
                            rec_exact = False
            minor_det = _det_mod(
                [
                    [A_mat[i][j] for j in rec_check["base_cols"]]
                    for i in rec_check["row_sel"]
                ],
                p,
            )
            rec_ind = {
                "s": int(s1),
                "base_cols": rec_check["base_cols"],
                "row_sel": rec_check["row_sel"],
                "minor_det": int(minor_det),
                "recurrence_exact": bool(rec_exact and bl_ok),
                "L_is_identity_rows": bool(norm_ok),
                "reduces_to_direct": bool(
                    s1 == r
                    and rec_check["base_cols"] == list(range(r))
                    and norm_ok
                ),
            }
            rec_ok = (
                rec_ind["s"] == rec_check["s"]
                and rec_ind["base_cols"] == rec_check["base_cols"]
                and rec_ind["row_sel"] == rec_check["row_sel"]
                and rec_ind["minor_det"] == rec_check["minor_det"]
                and rec_ind["recurrence_exact"] == rec_check["recurrence_exact"]
                and rec_ind["L_is_identity_rows"] == rec_check["L_is_identity_rows"]
                and rec_ind["reduces_to_direct"] == rec_check["reduces_to_direct"]
            )
            geom_rec_ok = geom_rec_ok and rec_ok
        prim = None
        if r <= 349:
            prim = _primitive_dft_support(C, p, r)
            prim_rank_ok = all(x["shift_rank"] == r for x in prim)
            prim_geom_ok = (
                prim_rank_ok
                and sum(x["degree"] for x in prim) == r - 1
                and prim == row["primitive_factors"]
                and row["all_primitive_equal_r"] is True
                and row["min_primitive_shift_rank"] == r
                and row["max_primitive_shift_rank"] == r
                and len(prim) == len(row["primitive_factors"])
            )
            geom_prim_ok = geom_prim_ok and prim_geom_ok
        else:
            # candidate checked q=1 only
            prim_geom_ok = (
                row.get("primitive_roots_checked") is False
                and row.get("primitive_factors") is None
            )
        geom_out.append({
            "name": name, "p": p, "r": r,
            "q1_shift_rank": int(s1),
            "q1_is_r": bool(s1 == r),
            "primitive_factors": prim,
            "primitive_all_r": bool(prim is not None and all(x["shift_rank"] == r for x in prim)),
            "primitive_checked": bool(prim is not None),
            "recurrence_check_candidate": rec_check,
            "recurrence_check_independent": rec_ind,
            "candidate_match": bool(
                row["q1_shift_rank"] == s1
                and (prim is None or prim_geom_ok)
                and rec_ok
            ),
        })
    return {
        "candidate_commit": DECHIRPED_COMMIT,
        "input_hashes": inp,
        "replay_non_timing_equal": bool(replay_equal),
        "synthetic_rows": synth_out,
        "geometric_rows": geom_out,
        "synthetic_all_ok": bool(synth_ok),
        "geometric_q1_all_r": bool(geom_q1_ok),
        "geometric_primitive_all_r": bool(geom_prim_ok),
        "geometric_small_recurrence_ok": bool(geom_rec_ok),
    }


def _run_replay(root: Path, script_rel: str, args: list[str], out_json: Path,
                out_md: Path, stdout_path: Path):
    env = dict(
        os.environ,
        OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
        RAYON_NUM_THREADS="1", LEAN_NUM_THREADS="1",
    )
    proc = subprocess.run(
        [sys.executable, str(root / script_rel), *args,
         "--out-json", str(out_json), "--out-md", str(out_md)],
        cwd=str(root), capture_output=True, env=env,
    )
    stdout_path.write_bytes(proc.stdout)
    if proc.returncode != 0:
        raise RuntimeError(
            f"replay {script_rel} failed rc={proc.returncode}: "
            f"{proc.stderr[-1000:].decode('utf-8', 'replace')}"
        )
    return {
        "returncode": proc.returncode,
        "stdout_sha256": hashlib.sha256(proc.stdout).hexdigest(),
        "stderr_tail": proc.stderr[-400:].decode("utf-8", "replace"),
        "json_sha256": _sha256(out_json),
    }


def render_md(payload: dict) -> str:
    L = [
        "# Independent audit: lifted kernel 100538c and dechirped shift 6f57c07",
        "",
        f"- **Task:** `{payload['gate']}`",
        f"- **Status:** {payload['status']}",
        f"- **Verified:** {payload['verified']}",
        f"- **Narrowed / refuted:** {payload['narrowed']}",
        "",
        "## 1. 100538c lifted identity and paired kernel",
        "",
        f"- Candidate replay non-timing equal: `{payload['lifted']['replay_non_timing_equal']}`.",
        f"- All lifted identities exact on all pairs for r<=73 and 2000 deterministic samples for larger r: `{payload['lifted']['lifted_identity_all_ok']}`.",
        f"- K1 rank 9 and K4 rank 9^4=6561 on all six curves; direct paired-sum equality on p19/p37/p67/p313: `{payload['lifted']['direct_paired_all_ok']}`.",
        f"- Cost counts `2*r*1548 + 21,756,276` match candidate; p15 total 73,437,804 vs 39r^2=10,867,593,711: `{payload['lifted']['cost_counts_ok']}`.",
        f"- Raw-kernel ranks/minors and negative controls: `{payload['lifted']['raw_ranks_match']}` / `{payload['lifted']['minor_certificates_ok']}` / `{payload['lifted']['negative_controls_ok']}`.",
        f"- Advisor readout counterexample independently verified: 13x13 det `{payload['lifted']['readout_counterexample']['paired_13x13_det']}`, appended 14x14 det `{payload['lifted']['readout_counterexample']['appended_14x14_det']}` mod 103; candidate target coordinate `{payload['lifted']['readout_counterexample']['candidate_target_coordinate']}` raises rank `13->14`; all raising columns `{payload['lifted']['readout_counterexample']['candidate_all_raising_columns']}`.",
        "",
        "| curve | r | K1 | K4 | pairs | lifted | paired direct | lifted muls | 39r² |",
        "|---|---:|---:|---:|---:|---|---|---:|---:|",
    ]
    for x in payload["lifted"]["rows"]:
        L.append(
            f"| {x['name']} | {x['r']} | {x['K1_rank']} | {x['K4_rank']} | "
            f"{x['pairs_checked']} | {x['lifted_identity_exact']} | "
            f"{x['direct_paired_exact']} | {x['total_lifted_muls']} | "
            f"{39*x['r2']} |"
        )
    L += [
        "",
        "Raw kernel ranks (selected 3 value + 16 derivative-at-coordinate-0 kernels, r<=73):",
        "",
        "| curve | value ranks | deriv max | 20x20 minor | 31x31 minor |",
        "|---|---|---|---|---|",
    ]
    for x in payload["lifted"]["rows"]:
        rr = x["raw_rank"]
        if rr is not None:
            det20 = rr["minor_20x20"]["det"] if rr["minor_20x20"] else None
            det31 = rr["minor_31x31"]["det"] if rr["minor_31x31"] else None
            L.append(
                f"| {x['name']} | {rr['value_kernel_ranks']} | "
                f"{rr['deriv_kernel_max_rank']} | {det20} | {det31} |"
            )
    L += [
        "",
        "These finite ranks/minors refute R=19/30 for those raw kernels. The",
        "quadratic residual bound B >= (rank-R)^2 applies only to rectangular",
        "residual support; arbitrary elementwise support gives B >= rank-R, and",
        "small-instance ranks alone do not prove an asymptotic lower bound.",
        "",
        "## 2. 6f57c07 dechirped shift-rank audit",
        "",
        f"- Candidate replay non-timing equal: `{payload['dechirped']['replay_non_timing_equal']}`.",
        f"- Synthetic probes all 405 exact, recurrence/L/normalization/q² negatives/drop-derivative/scaling checks: `{payload['dechirped']['synthetic_all_ok']}`.",
        f"- Geometric frames q=1 shift rank equals r on all five tested frames: `{payload['dechirped']['geometric_q1_all_r']}`.",
        f"- All irreducible factors of Phi_r for r<=349 give primitive-root shift rank r: `{payload['dechirped']['geometric_primitive_all_r']}`.",
        "",
        "| synthetic probe | p/r | q | s | 405 exact | q^2 rank | r² | r s² | ratio | minor det |",
        "|---|---:|---:|---:|---|---:|---:|---:|---:|---:|",
    ]
    for x in payload["dechirped"]["synthetic_rows"]:
        L.append(
            f"| p{x['p']}_r{x['r']} | {x['p']}/{x['r']} | {x['q']} | "
            f"{x['shift_rank_s']} | {x['all_405_exact']} | "
            f"{x['q_squared_shift_rank']} | {x['direct_r2_work_units']} | "
            f"{x['coordinate_work_units_rs2']} | {x['work_reduction_ratio']:.2f}x | "
            f"{x['minor_det']} |"
        )
    L += [
        "",
        "| geometric frame | p/r | q=1 rank | primitive factors | primitive all r |",
        "|---|---:|---:|---|---|",
    ]
    for x in payload["dechirped"]["geometric_rows"]:
        fac = x["primitive_factors"]
        fdesc = (
            f"{len(fac)} factors, degrees {sorted(set(f['degree'] for f in fac))}"
            if fac is not None else "not checked"
        )
        L.append(
            f"| {x['name']} | {x['p']}/{x['r']} | {x['q1_shift_rank']} | "
            f"{fdesc} | {x['primitive_all_r']} |"
        )
    L += [
        "",
        "Limits: synthetic rank-3 probes are not geometric frames; work ratio",
        "counts coordinate-sum units (not total Fp muls); p1033 primitive roots",
        "and p15 full shift matrix remain unchecked (p15 matrix is Blocked by",
        "the 3*r by r storage estimate); no 100x/Lp/256-bit claim.",
        "",
        "## 3. Advisor preflight",
        "",
        f"- Evidence: `{payload['advisor']['evidence']}` SHA-256 `{payload['advisor']['sha256']}`; "
        f"session `{payload['advisor']['session_id']}`; model `{payload['advisor']['model']}`, "
        f"provider `{payload['advisor']['provider']}`, clean scratch `{payload['advisor']['scratch']}`.",
        f"- First official Astra attempt refused after finding other /tmp scratch docs; "
        f"refusal evidence `{payload['advisor']['attempt1_evidence']}`. The clean-room second attempt returned concrete advice used below.",
        "- Advice resolved: grouped tensor index ordering for K4; B>=d² only for rectangular support and B>=d for elementwise support; counterexample determinant certificates 20/16; dechirped recurrence rank(H), s-minor + recurrence certificate, minimal polynomial divides z^r-1, boundary y checks, q² negative rank r; little-o requires s=o(sqrt r) and sM(r)=o(r^2).",
        "",
        f"- Command: `{payload['command']}`",
        f"- Seed: `{payload['seed']}`; Python `{payload['environment']['python']}`; NumPy `{payload['environment']['numpy']}`.",
        f"- Wall: `{payload['resource']['wall_seconds']:.3f} s`; peak RSS: `{payload['resource']['peak_rss_kib']} KiB`.",
        f"- Candidate 100538c JSON SHA-256 `{payload['hashes']['candidate_json']}`; 6f57c07 JSON SHA-256 `{payload['hashes']['dechirped_json']}`.",
        "",
    ]
    return "\n".join(L) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate-root", required=True)
    ap.add_argument("--dechirped-root", required=True)
    ap.add_argument("--write-json", default=None)
    ap.add_argument("--write-md", default=None)
    ap.add_argument("--skip-replays", action="store_true")
    args = ap.parse_args(argv)
    started = time.perf_counter()
    cand_root = Path(args.candidate_root).resolve()
    dech_root = Path(args.dechirped_root).resolve()
    cand_json = cand_root / "reports" / "s4-lifted-kernel-separation.json"
    dech_json = dech_root / "reports" / "s4-dechirped-shift-readout.json"
    _load_candidate(cand_root)
    # formal regression
    art = cand_root / "artifacts" / "prime-field-formal-source"
    proc = subprocess.run(
        [sys.executable, str(art / "check_formal.py")],
        cwd=str(art), capture_output=True,
        env=dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                 RAYON_NUM_THREADS="1", LEAN_NUM_THREADS="1"),
    )
    formal_expected = (art / "formal-results.txt").read_bytes()
    formal_ok = (
        proc.returncode == 0 and proc.stdout == formal_expected
        and len(formal_expected.splitlines()) == 6
    )
    with tempfile.TemporaryDirectory() as td:
        tdir = Path(td)
        if args.skip_replays:
            cand_replay_json = cand_json
            dech_replay_json = dech_json
            cand_replay_meta = {"skipped": True}
            dech_replay_meta = {"skipped": True}
        else:
            cand_replay_json = tdir / "lifted_replay.json"
            cand_replay_md = tdir / "lifted_replay.md"
            cand_replay_stdout = tdir / "lifted_replay.stdout"
            cand_replay_meta = _run_replay(
                cand_root, "scripts/s4_lifted_kernel_separation.py",
                ["--include-p15"], cand_replay_json, cand_replay_md,
                cand_replay_stdout,
            )
            dech_replay_json = tdir / "dechirped_replay.json"
            dech_replay_md = tdir / "dechirped_replay.md"
            dech_replay_stdout = tdir / "dechirped_replay.stdout"
            dech_replay_meta = _run_replay(
                dech_root, "scripts/s4_dechirped_shift_readout.py",
                [], dech_replay_json, dech_replay_md,
                dech_replay_stdout,
            )
        lifted = _verify_lifted(
            cand_root, dech_root, cand_json, cand_replay_json
        )
        dechirped = _verify_dechirped(
            dech_root, dech_json, dech_replay_json, cand_root
        )
    adv_path = ROOT / "reports" / "s4_lifted_kernel_separation_verify_advisor.txt"
    adv_refusal = ROOT / "reports" / "s4_lifted_kernel_separation_verify_advisor_attempt1_refusal.txt"
    checks = {
        "formal_results_exact_6_of_6": formal_ok,
        "lifted_input_hashes": all(
            v["match"] for v in lifted["input_hashes"].values()
        ),
        "lifted_replay_equal": lifted["replay_non_timing_equal"],
        "lifted_identity_exact": lifted["lifted_identity_all_ok"],
        "paired_direct_exact": lifted["direct_paired_all_ok"],
        "lifted_cost_counts_exact": lifted["cost_counts_ok"],
        "raw_ranks_and_minors_exact": (
            lifted["raw_ranks_match"] and lifted["minor_certificates_ok"]
        ),
        "lifted_negative_controls_exact": lifted["negative_controls_ok"],
        "readout_counterexample_exact": lifted["readout_counterexample_matches_candidate"],
        "dechirped_input_hashes": all(
            v["match"] for v in dechirped["input_hashes"].values()
        ),
        "dechirped_replay_equal": dechirped["replay_non_timing_equal"],
        "dechirped_synthetic_exact": dechirped["synthetic_all_ok"],
        "dechirped_geometric_q1_full_rank": dechirped["geometric_q1_all_r"],
        "dechirped_geometric_primitive_full_rank": dechirped["geometric_primitive_all_r"],
        "dechirped_geometric_small_recurrence": dechirped["geometric_small_recurrence_ok"],
    }
    all_ok = all(checks.values())
    payload = {
        "gate": "s4-lifted-kernel-separation-verify",
        "status": (
            "Verified 100538c lifted identity/paired kernel/ranks/minors/readout "
            "counterexample and 6f57c07 synthetic+geometric shift-rank claims; "
            "no 100x/Lp/256-bit claim."
        ) if all_ok else "Check failure; see checks.",
        "verified": (
            "K1 rank 9/K4 6561; paired sums exact p19..p313; cost counts; raw "
            "ranks/minors; p103/r17 rank 13->14 counterexample (det 20/16); "
            "synthetic s=3 all-405 exact; geometric q1 s=r and primitive roots s=r for p19..p313."
        ),
        "narrowed": (
            "Raw ranks are finite r<=73 for 19 selected scalar kernels; B>=(rho-R)^2 needs rectangular support; "
            "p1033 primitive roots and p15 full shift matrix unchecked; synthetic work units are not total Fp muls."
        ),
        "checks": checks,
        "lifted": lifted,
        "dechirped": dechirped,
        "replays": {"100538c": cand_replay_meta, "6f57c07": dech_replay_meta},
        "formal_results": {
            "returncode": proc.returncode,
            "six_lines_exact": formal_ok,
            "expected_sha256": hashlib.sha256(formal_expected).hexdigest(),
            "stdout_sha256": hashlib.sha256(proc.stdout).hexdigest(),
        },
        "advisor": {
            "status": "returned_technical_advice_second_clean_attempt",
            "evidence": "reports/s4_lifted_kernel_separation_verify_advisor.txt",
            "sha256": _sha256(adv_path),
            "attempt1_evidence": "reports/s4_lifted_kernel_separation_verify_advisor_attempt1_refusal.txt",
            "attempt1_sha256": _sha256(adv_refusal),
            "attempt1_note": (
                "Official Astra transport rc=0 but refused because the advisor "
                "searched other /tmp scratch READMEs; second clean prompt restricted reads."
            ),
            "session_id": "01a29572-c268-76e1-88d1-8724005b6a38",
            "model": "gpt-6.3-astra",
            "provider": "codex",
            "scratch": "/tmp/astra-lifted-clean-verify.H2Jpgp",
            "advice": [
                "Grouped tensor index ordering for K4; check all 81^2 outputs and unsummed ordered products.",
                "B >= (rho-R)^2 only for rectangular residual support; B >= max(0,rho-R) for elementwise support; small r ranks alone give no asymptotic lower bound.",
                "Counterexample p=103/r=17 exact via determinant certificates 20 and 16 mod 103; excludes universal linear readout only.",
                "Dechirped shift: H_(i,x),y=E_i(x+y), minimal recurrence length rank(H); nonzero s-minor plus recurrence certificate; m(z)|(z^r-1); check y=0,s-1,s,r-1,r and chirp periodicity; negative q^2 rank r.",
                "O(r*s^2+s*M(r)) is little-o(r^2) only under s=o(sqrt r) and s*M(r)=o(r^2).",
            ],
            "resolution": (
                "Adopted grouped K4 contraction, rectangular/elementwise support scope, "
                "det 20/16 certificate, recurrence/minor/boundary/q^2 probes, and verified "
                "synthetic s=3 vs geometric s=r."
            ),
        },
        "environment": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "platform": platform.platform(),
        },
        "resource": {
            "wall_seconds": time.perf_counter() - started,
            "peak_rss_kib": _peak_rss_kib(),
        },
        "seed": 20261222,
        "command": (
            "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 "
            "LEAN_NUM_THREADS=1 python scripts/s4_lifted_kernel_separation_verify.py "
            "--candidate-root <100538c-archive> --dechirped-root <6f57c07-archive> "
            "--write-json reports/s4-lifted-kernel-separation-verify.json "
            "--write-md reports/s4-lifted-kernel-separation-verify.md"
        ),
        "hashes": {
            "candidate_json": _sha256(cand_json),
            "dechirped_json": _sha256(dech_json),
            "advisor": _sha256(adv_path),
        },
    }
    if args.write_md:
        mp = Path(args.write_md)
        mp.parent.mkdir(parents=True, exist_ok=True)
        mp.write_text(render_md(payload))
        payload["hashes"]["md"] = _sha256(mp)
    if args.write_json:
        jp = Path(args.write_json)
        jp.parent.mkdir(parents=True, exist_ok=True)
        jp.write_text(json.dumps(_norm(payload), indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "checks": checks,
        "all_ok": all_ok,
        "wall_seconds": payload["resource"]["wall_seconds"],
        "peak_rss_kib": payload["resource"]["peak_rss_kib"],
    }, sort_keys=True))
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
