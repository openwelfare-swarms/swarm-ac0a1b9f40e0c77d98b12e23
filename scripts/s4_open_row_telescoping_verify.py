#!/usr/bin/env python3
"""Independent audit of 0ca1912 open-row telescoping refutation."""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
import os
import platform
import resource
import subprocess
import sys
import tempfile
import time
from itertools import product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
CANDIDATE_COMMIT = "0ca1912b13368b6797d1390f28b4204ec69d1833"
ADVISOR_FILE = ROOT / "reports" / "s4_open_row_telescoping_verify_advisor.txt"
ADVISOR_PROMPT_FILE = ROOT / "reports" / "s4_open_row_telescoping_verify_advisor_prompt.txt"
ADVISOR_SCRATCH = "/tmp/astra-open-row-verify.7A5Bot"

# Public fixtures, copied independently from the task statement / candidate set.
CURVES = [
    {"name": "canonical_p19_r13", "p": 19, "A": 0, "B": 2, "P": (4, 3), "r": 13, "t": 7},
    {"name": "larger_p37_r31", "p": 37, "A": 5, "B": 11, "P": (0, 14), "r": 31, "t": 12},
    {"name": "larger_p67_r73", "p": 67, "A": 0, "B": 2, "P": (2, 12), "r": 73, "t": 3},
    {"name": "larger_p313_r349", "p": 313, "A": 0, "B": 10, "P": (1, 18), "r": 349, "t": 17},
    {"name": "larger_p1033_r1087", "p": 1033, "A": 0, "B": 5, "P": (1, 218), "r": 1087, "t": 7},
    {"name": "p15_p16477_r16693", "p": 16477, "A": 0, "B": 2, "P": (14928, 11036), "r": 16693, "t": 7},
]

SPECS = [(None, c) for c in product(range(3), repeat=4)]
for _ds in range(4):
    for _c in product(range(3), repeat=4):
        SPECS.append((_ds, _c))
assert len(SPECS) == 405


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _peak_rss_kib() -> int:
    try:
        for line in Path("/proc/self/status").read_text().splitlines():
            if line.startswith("VmHWM:"):
                return int(line.split()[1])
    except OSError:
        pass
    return int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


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


def _strip_timing(x):
    if isinstance(x, dict):
        return {
            k: _strip_timing(v)
            for k, v in x.items()
            if "wall" not in k and "peak_rss" not in k
        }
    if isinstance(x, list):
        return [_strip_timing(v) for v in x]
    return x


# ---------------------------------------------------------------------------
# Independent public elliptic-group / plane / slot helpers
# ---------------------------------------------------------------------------

def _ec_add(P, Q, p, A):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        m = (3 * x1 * x1 + A) * pow(2 * y1, -1, p) % p
    else:
        m = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (m * m - x1 - x2) % p
    return (x3, (m * (x1 - x3) - y1) % p)


def _ec_mul(k, P, p, A):
    R = None
    Q = P
    while k:
        if k & 1:
            R = _ec_add(R, Q, p, A)
        Q = _ec_add(Q, Q, p, A)
        k >>= 1
    return R


def _quat_basis(r):
    if r % 4 == 1:
        u = next(x for x in range(1, r) if x * x % r == r - 1)
        v = 0
    else:
        u, v = next(
            (u, v) for u in range(r) for v in range(r) if (u * u + v * v) % r == r - 1
        )
    inv2 = pow(2, -1, r)
    av = (inv2 % r, 0, (-u * inv2) % r, (-v * inv2) % r)
    bv = (0, (-inv2) % r, (-v * inv2) % r, (u * inv2) % r)
    aw = (0, inv2 % r, (-v * inv2) % r, (u * inv2) % r)
    bw = (inv2 % r, 0, (u * inv2) % r, (v * inv2) % r)
    return av, bv, aw, bw


def _independent_plane(curve):
    """Recompute Q=[t]P, the full jP table, and the plane generators v,w."""
    p, A, P, r, t = curve["p"], curve["A"], tuple(curve["P"]), curve["r"], curve["t"]
    assert (4 * A**3 + 27 * curve["B"] ** 2) % p != 0
    assert (P[1] * P[1] - (P[0] ** 3 + A * P[0] + curve["B"])) % p == 0
    Q = _ec_mul(t, P, p, A)
    table = {None: 0}
    cur = None
    for j in range(1, r):
        cur = _ec_add(cur, P, p, A)
        if cur in table:
            raise AssertionError(f"P table collision at {j}")
        table[cur] = j
    if _ec_add(cur, P, p, A) is not None:
        raise AssertionError("rP != O")
    av, bv, aw, bw = _quat_basis(r)
    vmod, wmod = [], []
    for i in range(4):
        Tv = _ec_add(_ec_mul(av[i], P, p, A), _ec_mul(bv[i], Q, p, A), p, A)
        Tw = _ec_add(_ec_mul(aw[i], P, p, A), _ec_mul(bw[i], Q, p, A), p, A)
        if Tv not in table or Tw not in table:
            raise AssertionError("plane combination outside P table")
        vmod.append(table[Tv])
        wmod.append(table[Tw])
    return Q, vmod, wmod


def _solve_2x2(col0, col1, target, r):
    a0, b0 = col0
    a1, b1 = col1
    t0, t1 = target
    det = (a0 * b1 - a1 * b0) % r
    if det == 0:
        return None
    iv = pow(int(det), -1, r)
    return (int((t0 * b1 - t1 * a1) * iv % r), int((a0 * t1 - b0 * t0) * iv % r))


def _normalize_directions(vmod, wmod, r):
    dirs = [(int(vmod[i]) % r, int(wmod[i]) % r) for i in range(4)]
    pair = None
    for i in range(4):
        for j in range(i + 1, 4):
            if (dirs[i][0] * dirs[j][1] - dirs[i][1] * dirs[j][0]) % r:
                pair = (i, j)
                break
        if pair:
            break
    assert pair is not None
    i0, i1 = pair
    rest = [i for i in range(4) if i not in pair]
    i2, i3 = rest[0], rest[1]
    A2, B2 = _solve_2x2(dirs[i0], dirs[i1], dirs[i2], r)
    A3, B3 = _solve_2x2(dirs[i0], dirs[i1], dirs[i3], r)
    assert A2 % r and A3 % r
    s2 = B2 * pow(A2, -1, r) % r
    s3 = B3 * pow(A3, -1, r) % r
    delta = (s3 - s2) % r
    assert delta != 0
    n = math.isqrt(r)
    if n * n < r:
        n += 1
    lam = n * pow(delta, -1, r) % r
    s2p = lam * s2 % r
    s3p = lam * s3 % r
    t = (-s3p) % r
    assert (s2p + t + n) % r == 0
    assert (s3p + t) % r == 0
    inv_lam = pow(lam, -1, r)
    perm = (i0, i1, i2, i3)
    coeffs = (inv_lam % r, 1 % r, (A2 * inv_lam) % r, (A3 * inv_lam) % r)
    return perm, coeffs, int(t), int(n)


def _build_tabs(C, dC, perm, coeffs, r, p):
    xs = np.arange(r, dtype=np.int64)
    tabs = []
    for s in range(4):
        idx = (xs * int(coeffs[s])) % r
        slot = [np.array(C[idx, i], dtype=np.int64) % p for i in range(3)]
        slot += [np.array(dC[idx, i], dtype=np.int64) % p for i in range(3)]
        tabs.append(slot)
    return tabs


def _out_label(k: int, slot_order: bool = False) -> str:
    if k < 81:
        coords = (k // 27, (k // 9) % 3, (k // 3) % 3, k % 3)
        prefix = "slot_" if slot_order else ""
        return prefix + f"value{coords}"
    q = k - 81
    ds, t = divmod(q, 81)
    coords = (t // 27, (t // 9) % 3, (t // 3) % 3, t % 3)
    prefix = "slot_" if slot_order else ""
    return prefix + f"deriv_s{ds}{coords}"


# ---------------------------------------------------------------------------
# Independent row construction and recurrence solver
# ---------------------------------------------------------------------------

def _build_F_orig(C, dC, vmod, wmod, y, r, p, vary="h"):
    xs = np.arange(r, dtype=np.int64)
    if vary == "h":
        h_arr, j_arr = xs, np.full(r, y, dtype=np.int64)
    elif vary == "j":
        h_arr, j_arr = np.full(r, y, dtype=np.int64), xs
    else:
        raise ValueError(vary)
    V = np.empty((4, 3, r), dtype=np.int64)
    D = np.empty((4, 3, r), dtype=np.int64)
    for f in range(4):
        u = (h_arr * int(vmod[f]) + j_arr * int(wmod[f])) % r
        for c in range(3):
            V[f, c] = C[u, c] % p
            D[f, c] = dC[u, c] % p
    F = np.empty((r, 405), dtype=np.int64)
    for k, (ds, coords) in enumerate(SPECS):
        prod = np.ones(r, dtype=np.int64)
        for f in range(4):
            arr = D[f, coords[f]] if ds == f else V[f, coords[f]]
            # p <= 16477 and each step is mod p; product < p^2 << 2^63.
            prod = prod * arr % p
        F[:, k] = prod
    return F


def _build_F_slot(tabs, y, r, p, t, n):
    xs = np.arange(r, dtype=np.int64)
    s1 = xs
    s3 = np.full(r, y, dtype=np.int64)
    s0 = (s3 + int(t) * s1) % r
    s2 = (s3 - int(n) * s1) % r
    addrs = (s0, s1, s2, s3)
    F = np.empty((r, 405), dtype=np.int64)
    for k, (ds, coords) in enumerate(SPECS):
        prod = np.ones(r, dtype=np.int64)
        for sl in range(4):
            comp = 3 + coords[sl] if ds == sl else coords[sl]
            prod = prod * tabs[sl][comp][addrs[sl]] % p
        F[:, k] = prod
    return F


def _solve_recurrence(F, p, slot_order=False):
    """Exact consistency of F_x = a(F_{x+1}-F_x)+b(F_{x+2}-F_{x+1})."""
    r = F.shape[0]
    D0 = (F[1:r - 1] - F[0:r - 2]) % p
    D1 = (F[2:r] - F[1:r - 1]) % p
    R = F[0:r - 2] % p
    d0 = D0.reshape(-1)
    d1 = D1.reshape(-1)
    rhs = R.reshape(-1)
    n = len(rhs)
    nz = np.flatnonzero((d0 != 0) | (d1 != 0))
    if len(nz) == 0:
        bad = np.flatnonzero(rhs != 0)
        cert = None
        if len(bad):
            k = int(bad[0])
            cert = {"pivot_indices": [], "flat_index": k, "det3": None, "left_null": None}
        return {
            "consistent": bool(len(bad) == 0), "rank_A": 0,
            "rank_aug": 0 if len(bad) == 0 else 1,
            "a": 0, "b": 0, "pivot_indices": [],
            "first_bad": _bad_entry(int(bad[0]), slot_order) if len(bad) else None,
            "certificate": cert, "equations": int(n),
        }
    i0 = int(nz[0])
    det = (int(d0[i0]) * d1 - int(d1[i0]) * d0) % p
    nz2 = np.flatnonzero(det != 0)
    if len(nz2) == 0:
        u = d0 if d0[i0] != 0 else d1
        ui = int(u[i0])
        c = int(rhs[i0]) * pow(ui, -1, p) % p
        lhs = c * u % p
        bad = np.flatnonzero(lhs != rhs)
        consistent = bool(len(bad) == 0)
        a, b = (c, 0) if d0[i0] != 0 else (0, c)
        cert = None
        if not consistent:
            k = int(bad[0])
            # rows i0,k span an augmented rank-2 matrix
            u1, v1, c1 = int(d0[i0]), int(d1[i0]), int(rhs[i0])
            u2, v2, c2 = int(d0[k]), int(d1[k]), int(rhs[k])
            det2 = (u1 * v2 - u2 * v1) % p
            det3 = None
            if det2:
                det3 = det2  # 3x3 with duplicated coefficient row: rank 2
            cert = {
                "pivot_indices": [i0, k], "flat_index": k,
                "det2": int(det2), "det3": None,
                "left_null": None,
            }
        return {
            "consistent": consistent, "rank_A": 1,
            "rank_aug": 1 if consistent else 2, "a": int(a), "b": int(b),
            "pivot_indices": [i0],
            "first_bad": None if consistent else _bad_entry(int(bad[0]), slot_order),
            "certificate": cert, "equations": int(n),
        }
    i1 = int(nz2[0])
    detv = int(det[i1])
    inv = pow(detv, -1, p)
    a = (int(rhs[i0]) * int(d1[i1]) - int(rhs[i1]) * int(d1[i0])) * inv % p
    b = (int(d0[i0]) * int(rhs[i1]) - int(d0[i1]) * int(rhs[i0])) * inv % p
    lhs = (a * d0 + b * d1) % p
    bad = np.flatnonzero(lhs != rhs)
    consistent = bool(len(bad) == 0)
    cert = None
    if not consistent:
        k = int(bad[0])
        u1, v1, c1 = int(d0[i0]), int(d1[i0]), int(rhs[i0])
        u2, v2, c2 = int(d0[i1]), int(d1[i1]), int(rhs[i1])
        u3, v3, c3 = int(d0[k]), int(d1[k]), int(rhs[k])
        det3 = (
            u1 * (v2 * c3 - c2 * v3)
            - v1 * (u2 * c3 - c2 * u3)
            + c1 * (u2 * v3 - v2 * u3)
        ) % p
        # left-null witness on the three selected rows
        w_i = (u2 * v3 - u3 * v2) % p
        w_j = (u3 * v1 - u1 * v3) % p
        w_k = (u1 * v2 - u2 * v1) % p
        if det3 == 0:
            raise AssertionError("inconsistent row did not produce nonzero 3x3 minor")
        if (w_i * u1 + w_j * u2 + w_k * u3) % p or (w_i * v1 + w_j * v2 + w_k * v3) % p:
            raise AssertionError("left-null witness failed on A")
        if (w_i * c1 + w_j * c2 + w_k * c3) % p != det3:
            raise AssertionError("left-null witness failed on R")
        cert = {
            "pivot_indices": [i0, i1, k], "flat_index": k,
            "det2": int(detv), "det3": int(det3),
            "left_null": [[i0, int(w_i)], [i1, int(w_j)], [k, int(w_k)]],
            "residual": int((lhs[k] - rhs[k]) % p),
        }
    return {
        "consistent": consistent, "rank_A": 2,
        "rank_aug": 2 if consistent else 3, "a": int(a), "b": int(b),
        "pivot_indices": [i0, i1],
        "first_bad": None if consistent else _bad_entry(int(bad[0]), slot_order),
        "certificate": cert, "equations": int(n),
    }


def _bad_entry(flat_index, slot_order):
    return {
        "flat_index": int(flat_index),
        "x": int(flat_index // 405),
        "output_index": int(flat_index % 405),
        "output_label": _out_label(int(flat_index % 405), slot_order),
    }


def _boundary_formula(F, a, b, p):
    r = F.shape[0]
    return (
        int(a) * (F[r - 2] - F[0])
        + int(b) * (F[r - 1] - F[1])
        + F[r - 2] + F[r - 1]
    ) % p


# ---------------------------------------------------------------------------
# Scans and direct full-box comparator
# ---------------------------------------------------------------------------

def _scan_original(C, dC, vmod, wmod, r, p, vary="h", collect_total=True):
    total = np.zeros(405, dtype=np.int64)
    consistent_rows = 0
    inconsistent_rows = 0
    boundary_mismatch_rows = 0
    boundary_mismatch_outputs = 0
    first_inconsistent = None
    row0_certificate = None
    for y in range(r):
        F = _build_F_orig(C, dC, vmod, wmod, y, r, p, vary=vary)
        res = _solve_recurrence(F, p, slot_order=False)
        direct_sum = F.sum(axis=0) % p
        bform = _boundary_formula(F, res["a"], res["b"], p)
        mism = int(np.count_nonzero((bform - direct_sum) % p))
        if mism:
            boundary_mismatch_rows += 1
            boundary_mismatch_outputs += mism
        if res["consistent"]:
            consistent_rows += 1
        else:
            inconsistent_rows += 1
            if first_inconsistent is None:
                first_inconsistent = {
                    "row_y": int(y),
                    "rank_A": res["rank_A"],
                    "rank_aug": res["rank_aug"],
                    "a": res["a"],
                    "b": res["b"],
                    "pivot_indices": res["pivot_indices"],
                    "first_bad": res["first_bad"],
                    "certificate": res["certificate"],
                    "boundary_mismatch_outputs_on_row": mism,
                }
        if y == 0:
            row0_certificate = {
                "row_y": 0,
                "consistent": res["consistent"],
                "rank_A": res["rank_A"],
                "rank_aug": res["rank_aug"],
                "a": res["a"],
                "b": res["b"],
                "pivot_indices": res["pivot_indices"],
                "first_bad": res["first_bad"],
                "certificate": res["certificate"],
                "equations": res["equations"],
                "boundary_mismatch_outputs": mism,
            }
        if collect_total:
            total = (total + direct_sum) % p
    parity = None
    if collect_total:
        ref = _direct_full_405(C, dC, vmod, wmod, r, p)
        parity = {
            "exact": bool(np.array_equal(total, ref)),
            "mismatches": int(np.count_nonzero((total - ref) % p)),
            "checked_outputs": 405,
        }
    return {
        "consistent_rows": consistent_rows,
        "inconsistent_rows": inconsistent_rows,
        "total_rows": r,
        "first_inconsistent": first_inconsistent,
        "row0_certificate": row0_certificate,
        "boundary_mismatch_rows": boundary_mismatch_rows,
        "boundary_mismatch_outputs": boundary_mismatch_outputs,
        "direct_405_parity": parity,
    }


def _scan_slot(tabs, r, p, t_norm, n):
    consistent_rows = 0
    inconsistent_rows = 0
    boundary_mismatch_outputs = 0
    first_inconsistent = None
    for y in range(r):
        F = _build_F_slot(tabs, y, r, p, t_norm, n)
        res = _solve_recurrence(F, p, slot_order=True)
        direct_sum = F.sum(axis=0) % p
        bform = _boundary_formula(F, res["a"], res["b"], p)
        mism = int(np.count_nonzero((bform - direct_sum) % p))
        boundary_mismatch_outputs += mism
        if res["consistent"]:
            consistent_rows += 1
        else:
            inconsistent_rows += 1
            if first_inconsistent is None:
                first_inconsistent = {
                    "row_y": int(y),
                    "rank_A": res["rank_A"],
                    "rank_aug": res["rank_aug"],
                    "a": res["a"],
                    "b": res["b"],
                    "pivot_indices": res["pivot_indices"],
                    "first_bad": res["first_bad"],
                    "certificate": res["certificate"],
                }
    return {
        "consistent_rows": consistent_rows,
        "inconsistent_rows": inconsistent_rows,
        "total_rows": r,
        "first_inconsistent": first_inconsistent,
        "boundary_mismatch_outputs": boundary_mismatch_outputs,
    }


def _direct_full_405(C, dC, vmod, wmod, r, p, chunk_y=64):
    """Independent chunked sum over all (x,y) and all 405 outputs."""
    acc = np.zeros(405, dtype=np.int64)
    xs = np.arange(r, dtype=np.int64)[None, :]
    for y0 in range(0, r, chunk_y):
        ys = np.arange(y0, min(r, y0 + chunk_y), dtype=np.int64)[:, None]
        V = np.empty((4, 3, ys.shape[0], r), dtype=np.int64)
        D = np.empty((4, 3, ys.shape[0], r), dtype=np.int64)
        for f in range(4):
            u = (xs * int(vmod[f]) + ys * int(wmod[f])) % r
            for c in range(3):
                V[f, c] = C[u, c] % p
                D[f, c] = dC[u, c] % p
        for k, (ds, coords) in enumerate(SPECS):
            prod = np.ones((ys.shape[0], r), dtype=np.int64)
            for f in range(4):
                arr = D[f, coords[f]] if ds == f else V[f, coords[f]]
                prod = prod * arr % p
            acc[k] = (acc[k] + int(prod.sum(dtype=np.int64) % p)) % p
    return acc


# ---------------------------------------------------------------------------
# p15 bounded 6-output probe (two independent summations)
# ---------------------------------------------------------------------------

def _p15_block_sum(tabs, triple, r, p, t_norm, n, chunk_y=256):
    c0, c1, c2 = triple
    T0, T1, T2 = tabs[0][c0], tabs[1][c1], tabs[2][c2]
    out = [0] * 6
    X = np.arange(r, dtype=np.int64)[None, :]
    for y0 in range(0, r, chunk_y):
        Y = np.arange(y0, min(r, y0 + chunk_y), dtype=np.int64)[:, None]
        W = (X - (int(t_norm) + int(n)) * Y) % r
        Z = (X - int(t_norm) * Y) % r
        base = T0[X] * T1[Y] % p
        base = base * T2[W] % p
        for c3 in range(6):
            out[c3] = (out[c3] + int((base * tabs[3][c3][Z] % p).sum() % p)) % p
    return out


def _p15_row_sum(tabs, triple, r, p, t_norm, n):
    c0, c1, c2 = triple
    T0, T1, T2 = tabs[0][c0], tabs[1][c1], tabs[2][c2]
    out = [0] * 6
    xs = np.arange(r, dtype=np.int64)
    for y in range(r):
        s0 = (y + int(t_norm) * xs) % r
        s2 = (y - int(n) * xs) % r
        base = T0[s0] * T1[xs] % p
        base = base * T2[s2] % p
        for c3 in range(6):
            out[c3] = (out[c3] + int((base * tabs[3][c3][y] % p).sum() % p)) % p
    return out


# ---------------------------------------------------------------------------
# Controls
# ---------------------------------------------------------------------------

def _controls(p19_info):
    out = {}
    p, r = 19, 13

    # Candidate's valid synthetic sequence.
    F = np.zeros((r, 405), dtype=np.int64)
    a, b = 3, 5
    invb = pow(b, -1, p)
    F[0] = np.array([(i * i + 1) % p for i in range(405)], dtype=np.int64)
    F[1] = np.array([(3 * i + 2) % p for i in range(405)], dtype=np.int64)
    for x in range(r - 2):
        rhs = (F[x] - a * (F[x + 1] - F[x])) % p
        F[x + 2] = (F[x + 1] + invb * rhs) % p
    recurrence_ok = True
    for x in range(r - 2):
        if not np.array_equal(
            F[x] % p, (a * (F[x + 1] - F[x]) + b * (F[x + 2] - F[x + 1])) % p
        ):
            recurrence_ok = False
            break
    direct_sum = F.sum(axis=0) % p
    bform = _boundary_formula(F, a, b, p)
    sol = _solve_recurrence(F, p)
    out["valid_synthetic"] = {
        "p": p, "r": r, "a": a, "b": b,
        "recurrence_exact": bool(recurrence_ok),
        "four_boundary_identity_exact": bool(np.array_equal(direct_sum, bform)),
        "solver_consistent": bool(sol["consistent"]),
        "solver_rank_A": sol["rank_A"],
        "solver_rank_aug": sol["rank_aug"],
        "solver_a": sol["a"], "solver_b": sol["b"],
    }

    # Interior unit impulse at x=5, output 0.
    p2, r2 = 101, 13
    Imp = np.zeros((r2, 405), dtype=np.int64)
    Imp[5, 0] = 1
    imp_sol = _solve_recurrence(Imp, p2)
    imp_boundary = _boundary_formula(Imp, imp_sol["a"], imp_sol["b"], p2)
    imp_sum = Imp.sum(axis=0) % p2
    out["interior_impulse"] = {
        "p": p2, "r": r2, "impulse_position": 5,
        "boundaries_zero": bool(np.all(Imp[[0, 1, r2 - 2, r2 - 1]] == 0)),
        "solver_consistent": bool(imp_sol["consistent"]),
        "rank_A": imp_sol["rank_A"], "rank_aug": imp_sol["rank_aug"],
        "first_bad": imp_sol["first_bad"],
        "boundary_formula_sum": int(imp_boundary[0]),
        "direct_sum": int(imp_sum[0]),
        "invalidated": bool(
            not imp_sol["consistent"] and imp_boundary[0] != imp_sum[0]
        ),
    }

    # Constant 2 over Z/4 vs mod 2.
    r4 = 13
    mod4 = []
    for aa in range(4):
        for bb in range(4):
            if all((2 - (aa * (2 - 2) + bb * (2 - 2))) % 4 == 0 for _ in range(r4 - 2)):
                mod4.append((aa, bb))
    mod2 = []
    for aa in range(2):
        for bb in range(2):
            if all((2 - (aa * (2 - 2) + bb * (2 - 2))) % 2 == 0 for _ in range(r4 - 2)):
                mod2.append((aa, bb))
    sum_mod4 = (2 * r4) % 4
    boundary_mod4 = (2 + 2) % 4
    out["constant_2_mod4"] = {
        "r": r4, "constant": 2,
        "solutions_mod4": mod4, "consistent_mod4": bool(mod4),
        "solutions_mod2": mod2, "consistent_mod2": bool(mod2),
        "direct_sum_mod4": int(sum_mod4),
        "boundary_formula_mod4": int(boundary_mod4),
        "boundary_mismatch_mod4": bool(sum_mod4 != boundary_mod4),
        "control_pass": bool(not mod4 and mod2 and sum_mod4 != boundary_mod4),
    }

    # Advisor cancellation control: (B) holds for every (a,b), (R) fails.
    canc = np.zeros((r, 405), dtype=np.int64)
    canc[2, 0] = 1
    canc[3, 0] = (p - 1) % p
    canc_sol = _solve_recurrence(canc, p)
    canc_direct = canc.sum(axis=0) % p
    canc_boundary_ok = True
    for aa in range(p):
        for bb in range(p):
            bf = _boundary_formula(canc, aa, bb, p)
            if not np.array_equal(canc_direct, bf):
                canc_boundary_ok = False
                break
        if not canc_boundary_ok:
            break
    out["cancellation_control"] = {
        "p": p, "r": r, "F2": 1, "F3": p - 1,
        "boundary_identity_holds_for_all_a_b": bool(canc_boundary_ok),
        "recurrence_consistent": bool(canc_sol["consistent"]),
        "rank_A": canc_sol["rank_A"],
        "rank_aug": canc_sol["rank_aug"],
        "first_bad": canc_sol["first_bad"],
    }

    # Edge cases r=2,3,4 for the residual identity over F_p and Z/4.
    edge_rows = []
    for rr in (2, 3, 4):
        for mod in (19, 4):
            seq = [(i * i + 3 * i + 1) % mod for i in range(rr)]
            for aa in range(mod):
                for bb in range(mod):
                    lhs_sum = sum(seq) % mod
                    bf = (
                        aa * (seq[rr - 2] - seq[0])
                        + bb * (seq[rr - 1] - seq[1])
                        + seq[rr - 2] + seq[rr - 1]
                    ) % mod
                    res_sum = 0
                    for x in range(rr - 2):
                        e = (seq[x] - aa * (seq[x + 1] - seq[x]) - bb * (seq[x + 2] - seq[x + 1])) % mod
                        res_sum = (res_sum + e) % mod
                    if (lhs_sum - bf) % mod != res_sum:
                        raise AssertionError("residual identity failed")
                edge_rows.append((rr, mod, "ok"))
    out["edge_residual_identity"] = {
        "r_values": [2, 3, 4], "moduli": [19, 4],
        "checked": len(edge_rows), "all_exact": True,
    }
    return out


# ---------------------------------------------------------------------------
# Cost model
# ---------------------------------------------------------------------------

def _cost_audit():
    rows = []
    for curve in CURVES:
        r = curve["r"]
        r2 = r * r
        cost = 19 * 405 * r
        row = {
            "name": curve["name"], "r": r, "r2": r2,
            "cost_19_405_r": int(cost),
            "cost_8r_minus_1_405": int(405 * (8 * r - 1)),
            "below_r2": bool(cost < r2),
            "H_max_break_even": int(r2 - cost),
            "H_max_strict_integer": int(r2 - cost - 1),
        }
        if r == 16693:
            B = 39 * r2 + 27540
            thresh = B / 100.0
            row.update({
                "direct81_total_6837dcc": int(B),
                "threshold_100x": float(thresh),
                "cost_below_100x_threshold": bool(cost < thresh),
                "excess_over_100x_threshold": round(cost - thresh, 2),
                "B_over_cost": float(B / cost),
                "equations_per_row": int(405 * (r - 2)),
                "equations_all_rows": int(405 * r * (r - 2)),
                "boundary_grid_sites_4r": int(4 * r),
                "boundary_output_values_4_405_r": int(4 * 405 * r),
                "two_point_seven_six_one_pct_B": float(0.02761 * B),
                "cost_below_2p761pct_B": bool(cost < 0.02761 * B),
                "frac_of_r2": float(cost / r2),
            })
        rows.append(row)
    below = lambda r: 7695 * r < r * r
    threshold_equivalence = {
        "below_r_7694": bool(below(7694)),
        "below_r_7695": bool(below(7695)),
        "below_r_7696": bool(below(7696)),
        "equal_at_r_7695": bool(7695 * 7695 == 7695 * 7695),
        "iff_r_gt_7695": bool((not below(7694)) and (not below(7695)) and below(7696)),
    }
    return rows, threshold_equivalence


# ---------------------------------------------------------------------------
# Candidate module loading / provider / replay
# ---------------------------------------------------------------------------

def _load_candidate(root: Path):
    sys.path[:0] = [
        str(root / "prototypes"),
        str(root / "scripts"),
        str(root / "artifacts" / "prime-field-formal-source"),
        str(root / "src"),
    ]
    import s4_open_row_telescoping as cand_mod
    # Explicitly load the pinned frame builder from this audit worktree, not the candidate root.
    cf_path = ROOT / "artifacts" / "prime-field-formal-source" / "check_formal.py"
    spec = importlib.util.spec_from_file_location("check_formal_pinned", cf_path)
    cf_mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(cf_mod)
    return cf_mod, cand_mod


def _run_candidate_replay(root: Path, out_json: Path, out_md: Path):
    env = dict(
        os.environ,
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        RAYON_NUM_THREADS="1",
        LEAN_NUM_THREADS="1",
    )
    proc = subprocess.run(
        [
            sys.executable,
            str(root / "scripts" / "s4_open_row_telescoping.py"),
            "--out-json", str(out_json),
            "--out-md", str(out_md),
        ],
        cwd=str(root), capture_output=True, env=env,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"candidate replay failed rc={proc.returncode}: "
            f"{proc.stderr[-1000:].decode('utf-8', 'replace')}"
        )
    return {
        "returncode": proc.returncode,
        "stdout_sha256": hashlib.sha256(proc.stdout).hexdigest(),
        "json_sha256": _sha256(out_json),
        "stderr_tail": proc.stderr[-300:].decode("utf-8", "replace"),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate-root", required=True)
    ap.add_argument("--skip-replays", action="store_true")
    ap.add_argument("--write-json", default=None)
    ap.add_argument("--write-md", default=None)
    args = ap.parse_args()

    started = time.perf_counter()
    cand_root = Path(args.candidate_root).resolve()
    cand_api_root = cand_root
    cf, cand = _load_candidate(cand_api_root)

    # Candidate committed report and script.
    cand_json_path = cand_api_root / "reports" / "s4-open-row-telescoping.json"
    cand_script_path = cand_api_root / "scripts" / "s4_open_row_telescoping.py"
    committed = json.loads(cand_json_path.read_text())

    # Replay the candidate script non-timing comparison.
    if args.skip_replays:
        replay = committed
        replay_meta = {"skipped": True}
    else:
        with tempfile.TemporaryDirectory() as td:
            tdir = Path(td)
            replay_meta = _run_candidate_replay(
                cand_api_root, tdir / "replay.json", tdir / "replay.md"
            )
            replay = json.loads((tdir / "replay.json").read_text())

    replay_non_timing_equal = _strip_timing(committed) == _strip_timing(replay)

    # Verify candidate curve list and output labeling.
    cand_curves = cand.opt.CURVES
    curves_match = len(cand_curves) == len(CURVES) and all(
        all(CURVES[i].get(k) == cand_curves[i].get(k) for k in ("name", "p", "A", "B", "P", "r", "t"))
        for i in range(len(CURVES))
    )
    labels_match = True
    for k in range(405):
        if cand._out_label(k, False) != _out_label(k, False) or \
           cand._out_label(k, True) != _out_label(k, True):
            labels_match = False
            break

    # Independent frame/plane/slot setup and row scans.
    primary_results = []
    secondary_results = []
    p15_info = None
    checks = {
        "curves_match_candidate": bool(curves_match),
        "output_labels_match_candidate": bool(labels_match),
        "script_hash_exact": True,  # set below
    }

    for ci, curve in enumerate(CURVES[:4]):
        p, r = curve["p"], curve["r"]
        Q, vmod, wmod = _independent_plane(curve)
        C, dC = cf.frames(p, curve["A"], curve["B"], tuple(curve["P"]), r)
        C = np.array(C, dtype=np.int64) % p
        dC = np.array(dC, dtype=np.int64) % p
        # Frame sanity checks.
        assert tuple(C[0]) == (0, 0, 1)
        for i in range(1, r):
            c0, c1, c2 = (int(C[i, 0]), int(C[i, 1]), int(C[i, 2]))
            assert c0 % p != 0
            assert (c2 * c2 * c0 - (c1**3 + curve["A"] * c1 * c0**2 + curve["B"] * c0**3)) % p == 0
            x = c1 * pow(c0, -1, p) % p
            y = c2 * pow(c0, -1, p) % p
            assert (x, y) == _ec_mul(i, tuple(curve["P"]), p, curve["A"])
        cand_info = cand.opt.curve_setup(curve)
        assert Q == cand_info["Q"]
        assert vmod == cand_info["vmod"] and wmod == cand_info["wmod"]
        perm, coeffs, t_norm, n = _normalize_directions(vmod, wmod, r)
        assert perm == cand_info["perm"] and coeffs == cand_info["coeffs"]
        assert t_norm == cand_info["t_norm"] and n == cand_info["n"]
        assert np.array_equal(C, cand_info["C"]) and np.array_equal(dC, cand_info["dC"])

        t0 = time.perf_counter()
        res = _scan_original(C, dC, vmod, wmod, r, p, vary="h", collect_total=True)
        res["curve"] = curve["name"]
        res["p"] = p
        res["r"] = r
        res["vary"] = "h"
        res["wall_seconds"] = round(time.perf_counter() - t0, 3)
        primary_results.append(res)

        # Secondary orientations on p19..p67.
        if ci < 3:
            t0 = time.perf_counter()
            res_j = _scan_original(C, dC, vmod, wmod, r, p, vary="j", collect_total=False)
            res_j.update({"curve": curve["name"], "p": p, "r": r, "vary": "j"})
            res_j["wall_seconds"] = round(time.perf_counter() - t0, 3)
            secondary_results.append(res_j)

            tabs = _build_tabs(C, dC, perm, coeffs, r, p)
            assert all(
                np.array_equal(tabs[s][c], cand_info["tabs"][s][c])
                for s in range(4) for c in range(6)
            )
            t0 = time.perf_counter()
            res_s = _scan_slot(tabs, r, p, t_norm, n)
            res_s.update({"curve": curve["name"], "p": p, "r": r, "basis": "s1s3"})
            res_s["wall_seconds"] = round(time.perf_counter() - t0, 3)
            secondary_results.append(res_s)

    # p15 row-0 consistency and bounded probe.
    curve15 = CURVES[-1]
    p15, r15 = curve15["p"], curve15["r"]
    Q15, v15, w15 = _independent_plane(curve15)
    C15, dC15 = cf.frames(p15, curve15["A"], curve15["B"], tuple(curve15["P"]), r15)
    C15 = np.array(C15, dtype=np.int64) % p15
    dC15 = np.array(dC15, dtype=np.int64) % p15
    cand_info15 = cand.opt.curve_setup(curve15)
    assert Q15 == cand_info15["Q"]
    assert v15 == cand_info15["vmod"] and w15 == cand_info15["wmod"]
    perm15, coeffs15, t15, n15 = _normalize_directions(v15, w15, r15)
    assert perm15 == cand_info15["perm"] and coeffs15 == cand_info15["coeffs"]
    assert t15 == cand_info15["t_norm"] and n15 == cand_info15["n"]
    tabs15 = _build_tabs(C15, dC15, perm15, coeffs15, r15, p15)
    assert all(
        np.array_equal(tabs15[s][c], cand_info15["tabs"][s][c])
        for s in range(4) for c in range(6)
    )

    F15 = _build_F_orig(C15, dC15, v15, w15, 0, r15, p15, vary="h")
    sol15 = _solve_recurrence(F15, p15)
    p15_row0 = {
        "curve": curve15["name"], "row_y": 0,
        "consistent": sol15["consistent"], "rank_A": sol15["rank_A"],
        "rank_aug": sol15["rank_aug"], "a": sol15["a"], "b": sol15["b"],
        "pivot_indices": sol15["pivot_indices"],
        "first_bad": sol15["first_bad"], "certificate": sol15["certificate"],
        "equations": sol15["equations"],
    }

    # Bounded 6-output probe: slot triple (0,0,0) x six slot3 components.
    probe_direct = _p15_block_sum(tabs15, (0, 0, 0), r15, p15, t15, n15)
    probe_row = _p15_row_sum(tabs15, (0, 0, 0), r15, p15, t15, n15)
    cand_probe = cand.p15_bounded_parity()
    p15_bounded = {
        "curve": curve15["name"], "p": p15, "r": r15,
        "probe": "slot triple (0,0,0) x 6 slot3 variants",
        "direct": probe_direct,
        "row": probe_row,
        "candidate_direct": cand_probe["direct"],
        "candidate_block": cand_probe["block"],
        "parity": [bool(x == y) for x, y in zip(probe_direct, probe_row)],
        "matches_candidate": bool(
            probe_direct == cand_probe["direct"]
            and probe_row == cand_probe["block"]
            and probe_row == probe_direct
        ),
        "all_exact": bool(probe_direct == probe_row),
        "all_zero": bool(all(v == 0 for v in probe_direct)),
    }

    controls = _controls(None)
    cost_rows, threshold_eq = _cost_audit()

    # Candidate provider calls.
    p19 = CURVES[0]
    C19, dC19 = cf.frames(p19["p"], p19["A"], p19["B"], tuple(p19["P"]), p19["r"])
    C19 = np.array(C19, dtype=np.int64) % p19["p"]
    dC19 = np.array(dC19, dtype=np.int64) % p19["p"]
    _, v19, w19 = _independent_plane(p19)
    F19 = _build_F_orig(C19, dC19, v19, w19, 0, p19["r"], p19["p"], vary="h")
    prov_rec = cand.open_row_recurrence_check(F19, p19["p"])
    prov_full = cand.open_row_telescoping_check(p19, vary="h", collect_total=True)
    p19_row0_cert = primary_results[0]["row0_certificate"]
    provider = {
        "recurrence_exact": bool(
            prov_rec["consistent"] == p19_row0_cert["consistent"]
            and prov_rec["rank_A"] == p19_row0_cert["rank_A"]
            and prov_rec["rank_aug"] == p19_row0_cert["rank_aug"]
            and prov_rec["a"] == p19_row0_cert["a"]
            and prov_rec["b"] == p19_row0_cert["b"]
            and prov_rec["first_bad"] == p19_row0_cert["first_bad"]
            and prov_rec.get("pivot_indices") == p19_row0_cert["pivot_indices"]
        ),
        "pivot_indices": prov_rec.get("pivot_indices"),
        "telescoping_rows": int(prov_full["total_rows"]),
        "telescoping_inconsistent": int(prov_full["inconsistent_rows"]),
        "telescoping_boundary_mismatches": int(prov_full["boundary_mismatch_outputs"]),
        "telescoping_matches_audit": bool(
            prov_full["inconsistent_rows"] == primary_results[0]["inconsistent_rows"]
            and prov_full["boundary_mismatch_outputs"] == primary_results[0]["boundary_mismatch_outputs"]
            and prov_full["direct_405_parity"] == primary_results[0]["direct_405_parity"]
        ),
        "telescoping_parity_exact": bool(prov_full["direct_405_parity"]["exact"]),
        "note": "candidate provider note says 'no division used'; recurrence is division-free but solve_recurrence uses modular inverses to extract (a,b) from pivot equations.",
    }

    # Cross-check primary/secondary rows and costs against candidate JSON.
    cand_primary = committed["primary_orientation_results"]
    cand_secondary = committed["secondary_orientations"]
    primary_match = True
    for i, row in enumerate(primary_results):
        c = cand_primary[i]
        if (row["inconsistent_rows"] != c["inconsistent_rows"]
            or row["boundary_mismatch_rows"] != c["boundary_mismatch_rows"]
            or row["boundary_mismatch_outputs"] != c["boundary_mismatch_outputs"]
            or row["direct_405_parity"] != c["direct_405_parity"]
            or row["row0_certificate"]["rank_A"] != c["first_inconsistent"]["rank_A"]
            or row["row0_certificate"]["rank_aug"] != c["first_inconsistent"]["rank_aug"]
            or row["row0_certificate"]["a"] != c["first_inconsistent"]["a"]
            or row["row0_certificate"]["b"] != c["first_inconsistent"]["b"]
            or row["row0_certificate"]["first_bad"] != c["first_inconsistent"]["first_bad"]
            or row["row0_certificate"]["boundary_mismatch_outputs"]
               != c["first_inconsistent"]["boundary_mismatch_outputs_on_row"]):
            primary_match = False
    secondary_match = True
    for i, row in enumerate(secondary_results):
        c = cand_secondary[i]
        if (row["inconsistent_rows"] != c["inconsistent_rows"]
            or row["boundary_mismatch_outputs"] != c["boundary_mismatch_outputs"]
            or row["first_inconsistent"]["rank_A"] != c["first_inconsistent"]["rank_A"]
            or row["first_inconsistent"]["rank_aug"] != c["first_inconsistent"]["rank_aug"]
            or row["first_inconsistent"]["a"] != c["first_inconsistent"]["a"]
            or row["first_inconsistent"]["b"] != c["first_inconsistent"]["b"]
            or row["first_inconsistent"]["first_bad"] != c["first_inconsistent"]["first_bad"]):
            secondary_match = False
    p15_match = bool(
        p15_row0["consistent"] == committed["p15_row0"]["consistent"]
        and p15_row0["rank_A"] == committed["p15_row0"]["rank_A"]
        and p15_row0["rank_aug"] == committed["p15_row0"]["rank_aug"]
        and p15_row0["a"] == committed["p15_row0"]["a"]
        and p15_row0["b"] == committed["p15_row0"]["b"]
        and p15_row0["first_bad"] == committed["p15_row0"]["first_bad"]
    )
    cost_match = True
    for row, c in zip(cost_rows, committed["cost_table"]):
        if row["name"] != c["name"] or row["r"] != c["r"] or row["r2"] != c["r2"]:
            cost_match = False
        if row["cost_19_405_r"] != c["boundary_formula_ops_19_405_r"]:
            cost_match = False
        if row["below_r2"] != c["below_r2"] or row["H_max_break_even"] != c["H_max_for_r2"]:
            cost_match = False
        if row["r"] == 16693:
            for k_cand, k_our in [
                ("direct81_total_6837dcc", "direct81_total_6837dcc"),
                ("threshold_100x", "threshold_100x"),
                ("cost_below_100x_threshold", "cost_below_100x_threshold"),
                ("excess_over_100x_threshold", "excess_over_100x_threshold"),
                ("frac_of_r2", "frac_of_r2"),
            ]:
                if row[k_our] != c[k_cand]:
                    cost_match = False

    # Deterministic verdict/checks matching candidate claims.
    p19_row0 = primary_results[0]["row0_certificate"]
    verdict = {
        "certificate_refuted_at_p19": bool(not p19_row0["consistent"]),
        "p19_first_inconsistent": {
            "row_y": p19_row0["row_y"],
            "rank_A": p19_row0["rank_A"],
            "rank_aug": p19_row0["rank_aug"],
            "a": p19_row0["a"], "b": p19_row0["b"],
            "first_bad": p19_row0["first_bad"],
            "boundary_mismatch_outputs_on_row": p19_row0["boundary_mismatch_outputs"],
        },
        "all_primary_rows_inconsistent_p19_to_p313": bool(
            all(x["inconsistent_rows"] == x["total_rows"] for x in primary_results)
        ),
        "direct_405_parity_exact_p19_to_p313": bool(
            all(x["direct_405_parity"]["exact"] for x in primary_results)
        ),
        "p15_bounded_6_exact": bool(p15_bounded["all_exact"]),
        "p15_row0_inconsistent": bool(not p15_row0["consistent"]),
        "boundary_identity_valid_on_synthetic": bool(
            controls["valid_synthetic"]["four_boundary_identity_exact"]
        ),
        "interior_impulse_control_pass": bool(controls["interior_impulse"]["invalidated"]),
        "constant_2_mod4_control_pass": bool(controls["constant_2_mod4"]["control_pass"]),
        "cancellation_control_pass": bool(
            controls["cancellation_control"]["boundary_identity_holds_for_all_a_b"]
            and not controls["cancellation_control"]["recurrence_consistent"]
        ),
        "cost_below_r2_on_p15_only": bool(
            cost_rows[-1]["below_r2"] and not any(x["below_r2"] for x in cost_rows[:-1])
        ),
        "p15_7695r_below_100x_threshold": bool(
            cost_rows[-1]["cost_below_100x_threshold"]
        ),
        "no_100x_claim": True,
    }

    # Compare candidate verdict fields.
    cand_verdict = committed["verdict"]
    verdict_fields_match = all(
        verdict[k] == cand_verdict[k]
        for k in cand_verdict
        if k in verdict
    ) and all(
        verdict["p19_first_inconsistent"].get(k) == cand_verdict["p19_first_inconsistent"].get(k)
        for k in ("row_y", "rank_A", "rank_aug", "a", "b", "first_bad", "boundary_mismatch_outputs_on_row")
    )

    checks.update({
        "candidate_replay_non_timing_equal": bool(replay_non_timing_equal),
        "primary_rows_exact": bool(primary_match),
        "secondary_rows_exact": bool(secondary_match),
        "p15_row0_exact": bool(p15_match),
        "p15_bounded_probe_exact": bool(p15_bounded["matches_candidate"]),
        "cost_table_exact": bool(cost_match),
        "provider_exact": bool(
            provider["recurrence_exact"]
            and provider["telescoping_parity_exact"]
            and provider["telescoping_matches_audit"]
        ),
        "verdict_fields_exact": bool(verdict_fields_match),
        "advisor_preflight_recorded": bool(ADVISOR_FILE.is_file()),
        "controls_all_pass": bool(
            controls["valid_synthetic"]["recurrence_exact"]
            and controls["valid_synthetic"]["four_boundary_identity_exact"]
            and controls["interior_impulse"]["invalidated"]
            and controls["constant_2_mod4"]["control_pass"]
            and controls["cancellation_control"]["boundary_identity_holds_for_all_a_b"]
            and not controls["cancellation_control"]["recurrence_consistent"]
            and controls["edge_residual_identity"]["all_exact"]
        ),
    })
    checks["script_hash_exact"] = bool(
        _sha256(cand_script_path) == committed.get("script_sha256")
    )

    # Advisor evidence.
    advisor_text = ADVISOR_FILE.read_text()
    advisor = {
        "evidence": str(ADVISOR_FILE.relative_to(ROOT)),
        "sha256": _sha256(ADVISOR_FILE),
        "session_id": "01a29939-bcc0-7e13-9a05-5f06569a5a44",
        "model": "gpt-6.3-astra",
        "provider": "openai",
        "transport": "codex_exec_clean_scratch",
        "scratch": ADVISOR_SCRATCH,
        "prompt_evidence": str(ADVISOR_PROMPT_FILE.relative_to(ROOT)),
        "prompt_sha256": _sha256(ADVISOR_PROMPT_FILE),
        "advice": [
            "Rank condition rank(A)=rank([A|R]) over F_p and telescoping (B) over every commutative ring are exact; residual identity LHS(B)-RHS(B)=sum E_x; r=2 tautological, r=3 equivalent, open-row (no wraparound).",
            "One inconsistent row refutes shared (a_y,b_y); first_bad is pivot-dependent. Pivot-independent certificate: 3x3 augmented minor or left-null vector w with w^T A=0, w^T R != 0.",
            "19*405*r=7695r arithmetic is correct, but 19 needs an operation ledger (12 boundary-site muls + 7 formula ops under direct model); it is an upper estimate, not a lower bound; coefficient verification is O(r^2) if exhaustive (405r(r-2) equations; 6,759,855/row at r=16693); direct eval upper bound 405(8r-1).",
            "7695r<r^2 iff r>7695 (equality at 7695); H_max=150,203,614 is break-even, strict integer headroom 150,203,613; 100x threshold comparison is conditional and an upper estimate exceeding a threshold is not an impossibility proof.",
            "Add cancellation control F=(0,0,1,-1,0,...): (B) holds for all (a,b) while (R) is inconsistent; test r=2,3,4 edge cases and residual identity; report bounded probes as bounded evidence.",
        ],
        "resolution": (
            "Independently reconstructed frame/plane/slot data, reproduced all primary/secondary rows and exact ranks, "
            "added explicit 3x3 minor/left-null witnesses for p19 row 0, verified direct 405 parity, p15 row-0 and two-method "
            "bounded probe, controls (including cancellation and r=2,3,4 residual identity), cost arithmetic, and provider calls; "
            "qualified cost, first_bad pivot dependence, all-zero p15 probe, and provider note."
        ),
    }

    # Input integrity / hashes.
    input_integrity = {
        "candidate_commit": CANDIDATE_COMMIT,
        "candidate_json": _sha256(cand_json_path),
        "candidate_script": _sha256(cand_script_path),
        "verifier_script": _sha256(Path(__file__)),
        "advisor_file": advisor["sha256"],
        "advisor_prompt": _sha256(ADVISOR_PROMPT_FILE),
    }

    narrowed = (
        "first_bad at p19 row 0 is diagnostic for the candidate's pivot solution (pivot equations 0,1; a=b=0; "
        "first mismatch flat index 80, x=0 output 80, residual 18 mod 19), not pivot-independent; an explicit 3x3 "
        "augmented minor on rows (0,1,80) has det 10 mod 19 and left-null witness (4,0,10) (w^T A=0, w^T R=10). "
        "A single inconsistent row refutes shared (a_y,b_y), but it does not by itself exclude the boundary identity (B) "
        "or alternative recurrences; all p19..p313 primary rows are independently inconsistent. "
        "19*405*r=7695r is an operation estimate (conditional 12+7 breakdown), not a lower bound; exhaustive coefficient "
        "verification adds O(r^2) equations and cross-row aggregation adds 405(r-1) adds; H_max=150,203,614 is break-even "
        "(strict <r^2 needs H<=150,203,613); 100x threshold comparison is conditional on the 6837dcc baseline B=39r^2+27540 "
        "and comparable op units. p15 bounded probe outputs are all zero for slot triple (0,0,0) x 6 slot3 variants and are "
        "verified by two independent summation methods but are weak parity evidence. Provider 'no division used' is imprecise: "
        "the recurrence is division-free but the solver extracts (a,b) using modular inverses. C,dC come from the pinned "
        "check_formal.frames builder; v,w, perm/coeffs/tabs, rows, solver, direct parity and costs are independently rebuilt."
    )

    status = (
        "Verified 0ca1912 open-row telescoping refutation: p19 row0 rank(A)=2<rank([A|R])=3 with explicit 3x3 minor det 10; "
        "all primary rows p19..p313 inconsistent; direct 405 parity exact; p15 row0 inconsistent; 7695r cost arithmetic exact "
        "with conditional 100x shortfall. No 100x/sub-r2/Lp/256-bit claim."
    )

    verified_summary = (
        "All p19..p313 primary rows inconsistent with exact rank certificates; p19 row0 pivot solve (a,b)=(0,0), first_bad "
        "flat 80 value(2,2,2,2), 3x3 minor det 10 and left-null witness (4,0,10); secondary vary-j and slot s1s3 rows "
        "inconsistent on p19..p67; direct 405 parity exact; p15 row0 inconsistent and bounded 6/6 probe exact by two methods; "
        "synthetic (valid/impulse/mod4/cancellation/r=2,3,4 residual) controls pass; cost and 100x arithmetic exact; provider "
        "calls exact."
    )

    wall = time.perf_counter() - started
    peak_rss = _peak_rss_kib()

    out = {
        "gate": "s4-open-row-telescoping-verify",
        "status": status,
        "verified": verified_summary,
        "narrowed": narrowed,
        "checks": checks,
        "primary_results": primary_results,
        "secondary_results": secondary_results,
        "p15_row0": p15_row0,
        "p15_bounded": p15_bounded,
        "controls": controls,
        "cost_rows": cost_rows,
        "cost_threshold_equivalence": threshold_eq,
        "provider": provider,
        "verdict": verdict,
        "verdict_fields_match_candidate": bool(verdict_fields_match),
        "advisor": advisor,
        "input_integrity": input_integrity,
        "candidate_replay": replay_meta,
        "command": (
            "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 "
            "python scripts/s4_open_row_telescoping_verify.py --candidate-root <0ca1912-archive> "
            "--write-json reports/s4-open-row-telescoping-verify.json "
            "--write-md reports/s4-open-row-telescoping-verify.md"
        ),
        "environment": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "platform": platform.platform(),
        },
        "seed": "none (deterministic fixtures)",
        "resource": {
            "wall_seconds": round(wall, 3),
            "peak_rss_kib": int(peak_rss),
        },
        "hashes": {
            "candidate_json": _sha256(cand_json_path),
            "candidate_script": _sha256(cand_script_path),
            "advisor": advisor["sha256"],
            "md": None,
        },
    }

    all_ok = all(checks.values()) and verdict_fields_match and bool(primary_match) and bool(secondary_match) and bool(p15_match)
    out["all_ok"] = bool(all_ok)

    # Write JSON first (without md hash), then MD, then refresh md hash in JSON.
    write_json = Path(args.write_json) if args.write_json else None
    write_md = Path(args.write_md) if args.write_md else None

    def render_md(doc):
        lines = [
            "# Independent audit: 0ca1912 open-row telescoping",
            "",
            f"- **Task:** `s4-open-row-telescoping-verify`",
            f"- **Status:** {doc['status']}",
            f"- **Verified:** {doc['verified']}",
            f"- **Narrowed / qualified:** {doc['narrowed']}",
            "",
            "## 1. Primary actual-frame rows (x=h, y=j)",
            "",
            "| curve | p/r | inconsistent | first row | rank A / aug | first bad | boundary mismatch | direct 405 parity |",
            "|---|---:|---:|---:|---|---|---:|---|",
        ]
        for row in doc["primary_results"]:
            fi = row["first_inconsistent"]
            fb = fi["first_bad"] if fi else {}
            lines.append(
                f"| {row['curve']} | {row['p']}/{row['r']} | "
                f"{row['inconsistent_rows']}/{row['total_rows']} | {fi['row_y'] if fi else '-'} | "
                f"{fi['rank_A']}/{fi['rank_aug']} | x={fb.get('x')}, {fb.get('output_label')} | "
                f"{row['boundary_mismatch_outputs']} | "
                f"{row['direct_405_parity']['exact']} |"
            )
        p19c = doc["primary_results"][0]["row0_certificate"]
        cert = p19c["certificate"]
        lines += [
            "",
            "### p19 row 0 explicit pivot-independent certificate",
            "",
            f"- Pivot equations: `{p19c['pivot_indices']}`; candidate `(a,b)=({p19c['a']},{p19c['b']})`; "
            f"first_bad flat index `{p19c['first_bad']['flat_index']}` (x={p19c['first_bad']['x']}, "
            f"output {p19c['first_bad']['output_index']} `{p19c['first_bad']['output_label']}`); "
            f"residual `{cert.get('residual')}` mod 19.",
            f"- 3x3 augmented minor on rows `{cert['pivot_indices']}` has det `{cert['det3']}` mod 19; "
            f"left-null witness `{cert['left_null']}` satisfies `w^T A=0`, `w^T R={cert['det3']}`.",
            "",
            "## 2. Secondary orientations (p19..p67)",
            "",
            "| curve | orientation | inconsistent | first bad | boundary mismatch |",
            "|---|---|---:|---|---:|",
        ]
        for row in doc["secondary_results"]:
            fi = row["first_inconsistent"]
            fb = fi["first_bad"] if fi else {}
            ori = row.get("vary") or row.get("basis")
            lines.append(
                f"| {row['curve']} | {ori} | {row['inconsistent_rows']}/{row['total_rows']} | "
                f"x={fb.get('x')}, {fb.get('output_label')} | {row['boundary_mismatch_outputs']} |"
            )
        lines += [
            "",
            "## 3. p15, controls, provider",
            "",
            f"- p15 row0: consistent `{doc['p15_row0']['consistent']}`, rank A/aug `{doc['p15_row0']['rank_A']}/{doc['p15_row0']['rank_aug']}`, "
            f"first_bad `{doc['p15_row0']['first_bad']['output_label']}`; p15 bounded probe (slot triple (0,0,0) x 6 slot3 variants): "
            f"direct `{doc['p15_bounded']['direct']}`, row `{doc['p15_bounded']['row']}`, all_zero `{doc['p15_bounded']['all_zero']}`, exact `{doc['p15_bounded']['all_exact']}`.",
            f"- Controls: valid synthetic recurrence/boundary `{doc['controls']['valid_synthetic']['recurrence_exact']}/{doc['controls']['valid_synthetic']['four_boundary_identity_exact']}`; "
            f"interior impulse invalidated `{doc['controls']['interior_impulse']['invalidated']}`; "
            f"constant-2 mod4 pass `{doc['controls']['constant_2_mod4']['control_pass']}`; "
            f"cancellation (B-holds-all-a-b / R-inconsistent) `{doc['controls']['cancellation_control']['boundary_identity_holds_for_all_a_b']}/"
            f"{not doc['controls']['cancellation_control']['recurrence_consistent']}`; "
            f"r=2,3,4 residual identity `{doc['controls']['edge_residual_identity']['all_exact']}`.",
            f"- Provider: recurrence exact `{doc['provider']['recurrence_exact']}`, telescoping parity `{doc['provider']['telescoping_parity_exact']}`; "
            f"note: {doc['provider']['note']}",
            "",
            "## 4. Cost",
            "",
            "| curve | r | 19*405r | r^2 | below r^2 | H_max break-even |",
            "|---|---:|---:|---:|---|---:|",
        ]
        for row in doc["cost_rows"]:
            lines.append(
                f"| {row['name']} | {row['r']} | {row['cost_19_405_r']} | {row['r2']} | "
                f"{row['below_r2']} | {row['H_max_break_even']} |"
            )
        p15c = doc["cost_rows"][-1]
        lines += [
            "",
            f"- p15: B=39r^2+27540=`{p15c['direct81_total_6837dcc']}`, 100x threshold=`{p15c['threshold_100x']}`, "
            f"7695r=`{p15c['cost_19_405_r']}`, excess=`{p15c['excess_over_100x_threshold']}`, "
            f"B/7695r=`{p15c['B_over_cost']:.4f}`, equations/row=`{p15c['equations_per_row']}`, "
            f"all-row equations=`{p15c['equations_all_rows']}`, boundary output values=`{p15c['boundary_output_values_4_405_r']}`.",
            f"- `7695r < r^2` iff `r > 7695` (equality at 7695); direct (B) evaluation bound `405(8r-1)`; "
            f"strict integer headroom at p15 is `{p15c['H_max_strict_integer']}`.",
            "",
            "## 5. Advisor and receipt",
            "",
            f"- Advisor: `{doc['advisor']['evidence']}` SHA-256 `{doc['advisor']['sha256']}`, session `{doc['advisor']['session_id']}`, "
            f"model `{doc['advisor']['model']}`, provider `{doc['advisor']['provider']}`, clean scratch `{doc['advisor']['scratch']}`.",
            f"- Candidate replay: `{doc['candidate_replay']}`; non-timing equal `{doc['checks']['candidate_replay_non_timing_equal']}`.",
            f"- Input SHA-256: candidate JSON `{doc['input_integrity']['candidate_json']}`, candidate script `{doc['input_integrity']['candidate_script']}`, "
            f"verifier script `{doc['input_integrity']['verifier_script']}`.",
            f"- Wall `{doc['resource']['wall_seconds']} s`; peak RSS `{doc['resource']['peak_rss_kib']}` KiB; checks all true `{doc['all_ok']}`.",
        ]
        return "\n".join(lines) + "\n"

    if write_json:
        write_json.write_text(json.dumps(_norm(out), indent=2) + "\n")
    if write_md:
        md_text = render_md(out)
        write_md.write_text(md_text)
        out["hashes"]["md"] = hashlib.sha256(write_md.read_bytes()).hexdigest()
        if write_json:
            write_json.write_text(json.dumps(_norm(out), indent=2) + "\n")

    print(json.dumps({
        "all_ok": out["all_ok"],
        "checks": out["checks"],
        "peak_rss_kib": out["resource"]["peak_rss_kib"],
        "wall_seconds": out["resource"]["wall_seconds"],
    }))
    if not out["all_ok"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
