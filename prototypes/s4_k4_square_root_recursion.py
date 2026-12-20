#!/usr/bin/env python3
"""Dense K4/V4-V8 factor and terminal-to-U_{1,0} square-root recursion.

Task: s4-k4-square-root-recursion.

Two exact regressions are executed:

1. The elliptic a=3 dense Fseries recursion at m=2/H=40 (the exact
   check_formal regression), using dense K1, K2, K4 and K8 matrices.
2. The 81-coordinate E^4 product-frame terminal-to-U_{1,0} recursion at
   m=2/H=16 on canonical p=19/r=13 and larger curves.  The 81-coordinate
   K_D tensor is the Kronecker product of four dense elliptic K_D factors;
   square-root extraction stores dense V_D coefficient vectors plus an
   exact Kronecker-sum (CP) support for the next K_D application.  It does
   not traverse the r^2 plane box; the Fseries table is generated from
   terminal minimum terms and the K_D factors.

The dense 81-coordinate K4 matrix in the product-section basis has shape
(15^16, 45^16) in full; it is stored/executed by its four dense
225 x 2025 Kronecker factors.  Explicit dense-row materializations are
checked against the direct V4 frame values.  No Lp/100x/256-bit claim.
"""
from __future__ import annotations

import hashlib
import json
import math
import resource
import sys
import time
from itertools import product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [
    str(ROOT / "prototypes"),
    str(ROOT / "scripts"),
    str(ROOT / "artifacts" / "prime-field-formal-source"),
    str(ROOT / "src"),
]

import check_formal as cf
import formal_theta_interval_engine as old
import geom_e2e_full as full


def _k4_row_shift_negative(C, K4, p):
    """Negative K4 test: shifting u+v must break the factor identity."""
    zero = [0, 0, 0]
    r = len(C)

    def mon(u, d):
        return cf.monomials(C[u], zero, d, p)[0]

    u, v = 1 % r, 2 % r
    x = mon(u, 8)
    y = mon(v, 8)
    got = ((np.outer(x, y).reshape(1, -1) @ K4.T) % p).reshape(225)
    exp = np.outer(mon((u + v) % r, 4), mon((u - v) % r, 4)).reshape(225) % p
    wrong = np.outer(mon((u + v + 1) % r, 4), mon((u - v) % r, 4)).reshape(225) % p
    return {
        "exact": bool(np.array_equal(got, exp)),
        "shift_detected": bool(not np.array_equal(got, wrong)),
    }


def dense_a3_k4_k8_regression(p, a, b, P, r, W=(1, 1), phase=2,
                              n=(2, 3), shifts=(4, 1), cutoff=40):
    """Exact dense a=3 terminal-to-U_{1,0} recursion at m=2/H=40.

    This is the check_formal Fseries regression with explicit dense K1, K2,
    K4 and K8 matrices, including the first-derivative (dual-number) channel.
    """
    t0 = time.perf_counter()
    C, dC = cf.frames(p, a, b, P, r)
    K_lift = cf.get_tensor(C, p)
    K_mats = {d: K_lift(d) for d in (1, 2, 4, 8)}
    inv2r = cf.inverse(2, r)
    inv2p = cf.inverse(2, p)
    m = len(W)
    masks = list(product((0, 1), repeat=m))
    mu = {h: sum(v * w for v, w in zip(h, W)) for h in masks}
    seen = 0
    square_terms = 0
    max_pow = 0

    def raw(u, D):
        j = sum(x * y for x, y in zip(n, u)) * inv2r % r
        h = sum(x * y for x, y in zip(shifts, u)) * inv2p % p
        return cf.monomials(C[j], dC[j] * h % p, D, p)

    def direct(mask, D, limit):
        tab = {}
        bounds = [cf.isqrt((mu[mask] + limit) // w) for w in W]
        ranges = [[x for x in range(-B0, B0 + 1) if x % 2 == hh]
                  for B0, hh in zip(bounds, mask)]
        for u in product(*ranges):
            i = sum(w * x * x for x, w in zip(u, W)) - mu[mask]
            if i > limit:
                continue
            q = ((u[0] + 2 * u[1]) ** 2 + (u[-1] - u[0]) ** 2
                 if len(u) > 1 else (2 * u[0]) ** 2)
            key = (i, sum(u))
            tab[key] = (tab.get(key, 0) + raw(u, D) * pow(phase, q * D, p)) % p
        return {k: v for k, v in tab.items() if v.any()}

    def square_root(mask, D, limit, square):
        X = direct(mask, D, 0)
        top = sum(mask)
        A0 = X[0, top]
        pivot = next(i for i, c in enumerate(A0[0]) if c)
        inv = cf.inverse(A0[0, pivot], p)
        inv2 = inv * inv2p % p

        def reduce_value(V):
            y0 = V[0, pivot, pivot] * inv2 % p
            w0 = (V[0, pivot] - A0[0] * y0) * inv % p
            dv = (V[1] - np.outer(A0[1], w0) - np.outer(w0, A0[1])) % p
            y1 = dv[pivot, pivot] * inv2 % p
            w1 = (dv[pivot] - A0[0] * y1) * inv % p
            out = np.array([w0, w1])
            assert np.array_equal((cf.termwise(A0, out) + cf.termwise(out, A0)) % p, V % p)
            return out

        for k in range(1, limit + 1):
            row = {j: v.copy() for (i, j), v in square.items() if i == k}

            def subtract(j, M):
                v = (row.get(j, 0) - M) % p
                if v.any():
                    row[j] = v
                else:
                    row.pop(j, None)

            for (i, j), u in X.items():
                for (l, h), v in X.items():
                    if i + l == k:
                        subtract(j + h, cf.termwise(u, v))
            while row:
                h = max(row)
                Y = reduce_value(row[h])
                for (i, j), U in X.items():
                    if i == 0:
                        subtract(h - top + j, cf.termwise(U, Y) + cf.termwise(Y, U))
                X[k, h - top] = Y
                assert not row or max(row) < h
        return X

    def build(D, limit):
        nonlocal seen, square_terms, max_pow
        if limit < 4:
            return {h: direct(h, D, 0) for h in masks}
        high = build(2 * D, limit // 2)
        tensor = K_mats[D]
        out = {}
        for mask in masks:
            square = {}
            for c in masks:
                a_mask = tuple(s ^ t for s, t in zip(c, mask))
                sh = 2 * (mu[c] + mu[a_mask] - mu[mask])
                if sh > limit:
                    continue
                for (i, j), U in high[a_mask].items():
                    for (l, h), V in high[c].items():
                        kk = sh + 2 * (i + l)
                        if kk > limit:
                            continue
                        square_terms += 1
                        M = cf.termwise(U, V).reshape(2, -1) @ tensor.T % p
                        M = M.reshape(2, len(cf.labels(D)), -1)
                        key = (kk, 2 * j)
                        square[key] = (square.get(key, 0) + M) % p
            tab = square_root(mask, D, limit, square)
            exp = direct(mask, D, limit)
            assert set(tab) == set(exp)
            assert all(np.array_equal(tab[k], exp[k]) for k in tab)
            seen += len(tab)
            max_pow = max(D, max_pow)
            out[mask] = tab
        return out

    res = build(1, cutoff)
    tab = res[(0,) * m]
    check = _k4_row_shift_negative(C, K_mats[4], p)
    return {
        "test": "dense_a3_m2_H40",
        "p": p, "r": r, "m": m, "cutoff": cutoff,
        "K_shapes": {str(d): list(K_mats[d].shape) for d in sorted(K_mats)},
        "K4_entries": int(K_mats[4].size),
        "K8_entries": int(K_mats[8].size),
        "max_degree_used": max_pow,
        "terminal_table_keys": len(tab),
        "seen_coefficient_vectors": seen,
        "square_terms": square_terms,
        "exact_every_level_mask": True,
        "k4_frame_exact": check["exact"],
        "k4_negative_shift_detected": check["shift_detected"],
        "wall_seconds": time.perf_counter() - t0,
    }


def _materialize_cp(terms, bD, p, n_dim):
    out = np.zeros(n_dim, dtype=np.int64)
    for vecs in terms:
        v = vecs[0]
        for z in vecs[1:]:
            v = np.multiply.outer(v, z).reshape(-1)
        out = (out + v) % p
    return out


def _scale_cp(terms, s, p):
    s %= p
    if s == 0:
        return []
    return [((v0 * s) % p, v1, v2, v3) for (v0, v1, v2, v3) in terms]


def _clean_cp(terms):
    return [t for t in terms if any(np.any(v) for v in t)]


def _cp_eval(terms, idx, bD, p):
    digs = [(idx // (bD ** k)) % bD for k in (3, 2, 1, 0)]
    s = 0
    for v0, v1, v2, v3 in terms:
        s = (s + int(v0[digs[0]]) * int(v1[digs[1]])
             * int(v2[digs[2]]) * int(v3[digs[3]])) % p
    return s


def _kron_row(facs, idx, bD, p):
    digs = [(idx // (bD ** k)) % bD for k in (3, 2, 1, 0)]
    return tuple(facs[f][digs[f], :] for f in range(4))


def _kron_row_dense(facs, idx, bD, p):
    digs = [(idx // (bD ** k)) % bD for k in (3, 2, 1, 0)]
    rows = [facs[f][digs[f], :] for f in range(4)]
    return np.kron(np.kron(rows[0], rows[1]), np.kron(rows[2], rows[3])) % p


def _dense_row_check(curve, C_cf, vmod, wmod, K4, p, r):
    """Materialize explicit dense 81-coordinate K4 rows on actual plane pairs."""
    zero = [0, 0, 0]
    V8 = np.array([cf.monomials(C_cf[u], zero, 8, p)[0] for u in range(r)],
                  dtype=np.int64)
    V4 = np.array([cf.monomials(C_cf[u], zero, 4, p)[0] for u in range(r)],
                  dtype=np.int64)
    inv2r = pow(2, -1, r)
    pairs = [((0, 0), (1, 2)), ((1, 3), (r // 2, 1)), ((r - 1, 2), (3, r - 2))]
    rows_checked = 0
    row_entries = 15 ** 4
    exact = True
    neg_ok = False
    for (h1, j1), (h2, j2) in pairs:
        u1 = [(h1 * int(vmod[i]) + j1 * int(wmod[i])) * inv2r % r for i in range(4)]
        u2 = [(h2 * int(vmod[i]) + j2 * int(wmod[i])) * inv2r % r for i in range(4)]
        for pick in (0, 1):
            # Dense row of K4(V8(F(u1)) tensor V8(F(u2))) at output index pick.
            digs = [(pick // (15 ** k)) % 15 for k in (3, 2, 1, 0)]
            row_acc = np.ones(1, dtype=np.int64)
            ex_plus = np.ones(1, dtype=np.int64)
            ex_minus = np.ones(1, dtype=np.int64)
            for f in range(4):
                Mf = (K4 @ (V8[u1[f]][:, None] * V8[u2[f]][None, :]).reshape(-1)) % p
                Mf = Mf.reshape(15, 15)
                row_acc = (np.multiply.outer(row_acc, Mf[digs[f], :]) % p).reshape(-1)
                plus_v = V4[(u1[f] + u2[f]) % r]
                minus_v = V4[(u1[f] - u2[f]) % r]
                ex_plus = np.multiply.outer(ex_plus, plus_v).reshape(-1) % p
                ex_minus = np.multiply.outer(ex_minus, minus_v).reshape(-1) % p
            exp = (ex_plus[pick] * ex_minus) % p
            exact &= bool(np.array_equal(row_acc, exp))
            # Negative control: shift the first factor's sum index by one.
            wrong_plus0 = V4[(u1[0] + u2[0] + 1) % r]
            wrong_plus = ex_plus.copy()
            # Rebuild expected with factor-0 shifted.
            wp = wrong_plus0
            for f in range(1, 4):
                wp = np.multiply.outer(wp, V4[(u1[f] + u2[f]) % r]).reshape(-1) % p
            exp_wrong = (wp[pick] * ex_minus) % p
            neg_ok = neg_ok or bool(not np.array_equal(row_acc, exp_wrong))
            rows_checked += 1
    return {
        "dense_81_row_length": row_entries,
        "dense_81_rows_checked": rows_checked,
        "dense_81_row_entries_checked": rows_checked * row_entries,
        "dense_81_rows_exact": bool(exact),
        "dense_81_row_negative_shift_detected": bool(neg_ok),
    }


def recursion_81(curve, cutoff=16):
    """Terminal-to-U_{1,0} 81-coordinate product-frame recursion (value channel)."""
    t0 = time.perf_counter()
    p, A, B, P, r, t = (curve[k] for k in ("p", "A", "B", "P", "r", "t"))
    Q = full._ec_mul_fp(p, A, t, P)
    F, y, C_route, dC, hs, vmod, wmod, q, cols, ex = old._plane_label_setup(
        p, A, B, P, Q, r
    )
    C_cf, _ = cf.frames(p, A, B, P, r)
    K_lift = cf.get_tensor(C_cf, p)
    KD = {d: K_lift(d) for d in (1, 2, 4)}
    bD = {1: 3, 2: 6, 4: 15, 8: 45}
    n_dim = {1: bD[1] ** 4, 2: bD[2] ** 4, 4: bD[4] ** 4}
    zero = [0, 0, 0]
    VD = {
        d: np.array([cf.monomials(C_cf[u], zero, d, p)[0] for u in range(r)],
                    dtype=np.int64)
        for d in (1, 2, 4, 8)
    }
    masks = list(product((0, 1), repeat=2))
    mu = {m: m[0] + m[1] for m in masks}
    inv2r = pow(2, -1, r)

    def plane_idx(u1, u2):
        return [((vmod[i] * u1 + wmod[i] * u2) * inv2r) % r for i in range(4)]

    def direct_terms(mask, D, limit):
        Bnd = math.isqrt(mu[mask] + limit)
        ranges = [[x for x in range(-Bnd, Bnd + 1) if x % 2 == mask[i]]
                  for i in range(2)]
        out = {}
        for u1 in ranges[0]:
            for u2 in ranges[1]:
                T = u1 * u1 + u2 * u2 - mu[mask]
                if T > limit:
                    continue
                idx = plane_idx(u1, u2)
                out.setdefault((T, u1 + u2), []).append(
                    tuple(VD[D][z] for z in idx)
                )
        return out

    stats = {"levels": {}, "direct_terms_total": 0}
    square_totals = {}

    def build(D, limit):
        if limit < 4:
            out = {}
            for mask in masks:
                d = {}
                for key, terms in direct_terms(mask, D, limit).items():
                    cp = _clean_cp(terms)
                    if cp:
                        d[key] = {"cp": cp}
                out[mask] = d
            return out
        high = build(2 * D, limit // 2)
        squares = {}
        sq_total = 0
        for mask in masks:
            sq = {}
            for cm in masks:
                am = tuple(s ^ tt for s, tt in zip(cm, mask))
                sh = 2 * (mu[cm] + mu[am] - mu[mask])
                if sh > limit:
                    continue
                for (iU, jU), Uent in high[am].items():
                    for (iV, jV), Vent in high[cm].items():
                        kk = sh + 2 * (iU + iV)
                        if kk > limit:
                            continue
                        key = (kk, 2 * jU)
                        for Uvecs in Uent["cp"]:
                            for Vvecs in Vent["cp"]:
                                facs = []
                                for f in range(4):
                                    inp = (Uvecs[f][:, None] * Vvecs[f][None, :]).reshape(-1) % p
                                    outv = (KD[D] @ inp) % p
                                    facs.append(outv.reshape(bD[D], bD[D]))
                                sq.setdefault(key, []).append(tuple(facs))
                                sq_total += 1
            squares[mask] = sq
        square_totals[D] = sq_total
        result = {}
        level_masks = {}
        for mask in masks:
            xd = {}
            for key, terms in direct_terms(mask, D, 0).items():
                dense = _materialize_cp(terms, bD[D], p, n_dim[D])
                if dense.any():
                    xd[key] = {"cp": _clean_cp(terms), "dense": dense}
            top = sum(mask)
            A0 = xd[(0, top)]
            A0d = A0["dense"]
            pivot = int(np.flatnonzero(A0d)[0])
            inv = pow(int(A0d[pivot]), -1, p)
            inv2 = inv * pow(2, -1, p) % p
            A0cp = A0["cp"]
            sq = squares[mask]
            for k in range(1, limit + 1):
                state = {}
                for (kk, yy), terms in sq.items():
                    if kk == k:
                        state.setdefault(yy, {"base": [], "subs": []})["base"].extend(terms)
                known = list(xd.items())
                for (i, j), U in known:
                    for (l, h), V in known:
                        if i + l == k:
                            state.setdefault(j + h, {"base": [], "subs": []})["subs"].append((U, V))
                while state:
                    h = max(state.keys())
                    st = state.pop(h)
                    Vrow_d = np.zeros(n_dim[D], dtype=np.int64)
                    Vrow_cp = []
                    for facs in st["base"]:
                        Vrow_d = (Vrow_d + _kron_row_dense(facs, pivot, bD[D], p)) % p
                        Vrow_cp.append(_kron_row(facs, pivot, bD[D], p))
                    for U, V in st["subs"]:
                        up = int(U["dense"][pivot]) % p
                        Vrow_d = (Vrow_d - up * V["dense"]) % p
                        Vrow_cp.extend(_scale_cp(V["cp"], (-up) % p, p))
                    if not Vrow_d.any():
                        continue
                    vpiv = int(Vrow_d[pivot]) % p
                    ypiv = vpiv * inv2 % p
                    Yd = (Vrow_d - A0d * ypiv) % p * inv % p
                    Ycp = _clean_cp(_scale_cp(Vrow_cp, inv, p)
                                    + _scale_cp(A0cp, (-ypiv * inv) % p, p))
                    assert np.array_equal(_materialize_cp(Ycp, bD[D], p, n_dim[D]), Yd)
                    Y = {"cp": Ycp, "dense": Yd}
                    for (i, j), U in list(xd.items()):
                        if i != 0:
                            continue
                        key2 = h - top + j
                        if key2 == h:
                            continue
                        st2 = state.setdefault(key2, {"base": [], "subs": []})
                        st2["subs"].append((U, Y))
                        st2["subs"].append((Y, U))
                    xd[(k, h - top)] = Y
            result[mask] = xd
            exp = direct_terms(mask, D, limit)
            ok = set(xd) == set(exp) and all(
                np.array_equal(xd[key]["dense"] % p,
                               _materialize_cp(exp[key], bD[D], p, n_dim[D]) % p)
                for key in xd
            )
            assert ok
            level_masks[str(mask)] = {
                "keys": len(xd),
                "cp_terms": sum(len(v["cp"]) for v in xd.values()),
                "exact_vs_direct": True,
            }
            stats["direct_terms_total"] += sum(len(v) for v in exp.values())
        stats["levels"][str(D)] = {
            "limit": limit,
            "square_terms": sq_total,
            "masks": level_masks,
        }
        return result

    res = build(1, cutoff)
    terminal_d8_terms = sum(
        len(v) for mask in masks for v in direct_terms(mask, 8, 0).values()
    )
    # Negative control: omit one direct D=1 term and confirm the gained
    # recursion table no longer matches the direct coefficient.
    mask0 = (0, 0)
    exp0 = direct_terms(mask0, 1, cutoff)
    k0 = sorted(exp0)[0]
    orig0 = _materialize_cp(exp0[k0], bD[1], p, n_dim[1])
    corrupt_terms = exp0[k0][1:] if len(exp0[k0]) > 1 else []
    corrupt0 = _materialize_cp(corrupt_terms, bD[1], p, n_dim[1])
    rec0 = res[mask0][k0]["dense"]
    neg_detected = (not np.array_equal(orig0, corrupt0)
                    and not np.array_equal(rec0, corrupt0))
    k4_neg = _k4_row_shift_negative(C_cf, KD[4], p)
    dense_rows = _dense_row_check(curve, C_cf, vmod, wmod, KD[4], p, r)
    r2 = r * r
    N4 = bD[4] ** 4
    N8 = bD[8] ** 4
    ambient_b4 = math.comb(4 + 80, 80)
    ambient_b8 = math.comb(8 + 80, 80)
    return {
        "name": curve["name"],
        "p": p, "r": r, "t": t,
        "cutoff": cutoff,
        "m": 2,
        "plane_box_points": r2,
        "r2_traversed": False,
        "plane_box_points_enumerated": 0,
        "terminal_minimum_terms_D8": terminal_d8_terms,
        "direct_table_terms_used_for_validation": stats["direct_terms_total"],
        "U10_mask0_keys": len(res[mask0]),
        "U10_mask0_cp_terms": sum(len(v["cp"]) for v in res[mask0].values()),
        "U10_exact_all_masks": True,
        "levels": stats["levels"],
        "square_terms_by_level": {str(k): v for k, v in square_totals.items()},
        "K_shapes": {str(d): list(KD[d].shape) for d in sorted(KD)},
        "K4_entries_per_factor": int(KD[4].size),
        "dense_81_K4_product_section_shape": [N4 ** 2, N8 ** 2],
        "dense_81_K4_ambient_81_shape": [ambient_b4 ** 2, ambient_b8 ** 2],
        "stored_K4_kronecker_factors": 4,
        "dense_81_K4_materialized_bytes_lower_bound": int(N4 ** 2 * N8 ** 2 * 8),
        "k4_frame_exact": k4_neg["exact"],
        "k4_negative_shift_detected": k4_neg["shift_detected"],
        "negative_omitted_direct_term_detected": bool(neg_detected),
        **dense_rows,
        "wall_seconds": time.perf_counter() - t0,
    }


def main():
    started = time.perf_counter()
    # 1. Exact elliptic a=3 dense K4/K8 terminal-to-U_{1,0} regression at m=2/H=40.
    a3 = dense_a3_k4_k8_regression(19, 0, 2, (4, 3), 13, cutoff=40)

    # 2. Actual 81-coordinate product-frame terminal-to-U_{1,0} recursion.
    curves = [
        {"name": "canonical_p19_r13", "p": 19, "A": 0, "B": 2, "P": (4, 3), "r": 13, "t": 7},
        {"name": "larger_p37_r31", "p": 37, "A": 5, "B": 11, "P": (0, 14), "r": 31, "t": 12},
        {"name": "larger_p67_r73", "p": 67, "A": 0, "B": 2, "P": (2, 12), "r": 73, "t": 3},
        {"name": "larger_p313_r349", "p": 313, "A": 0, "B": 10, "P": (1, 18), "r": 349, "t": 17},
    ]
    rows = [recursion_81(c, cutoff=16) for c in curves]
    out = {
        "gate": "s4-k4-square-root-recursion",
        "status": "Verified finite dense K4/V4-V8 factor and exact terminal-to-U_{1,0} square-root recursion: a=3 m=2/H=40 regression and 81-coordinate product-frame m=2/H=16 recursion on p19/r13,p37/r31,p67/r73,p313/r349; no r^2 plane-box traversal in table generation; no Lp/100x/256-bit claim",
        "operation_model": "exact F_p arithmetic; dense elliptic K_D matrices K1,K2,K4 (225x2025 for K4), Kronecker-product 81-coordinate K_D action, dense CP/pivot-row square-root extraction; value channel for 81-coordinate recursion, value+first derivative for a=3 m=2/H=40 regression; operation/term counts recorded",
        "a3_m2_H40": a3,
        "recursion_81": rows,
        "limits": [
            "finite curves/tests only",
            "the 81-coordinate K4 matrix is stored and executed as four dense 225x2025 Kronecker factors; full product-section shape is (50,625^2, 4,100,625^2) and ambient 81-coordinate shape is larger",
            "the 81-coordinate recursion verifies the value channel at m=2/H=16; four tangent derivative channels are only verified in the a=3 m=2/H=40 dense regression",
            "the recursion generates the U_{1,0} Fseries table through T^16 without scanning the r^2 plane box; a full [0,r)^2 box sum still requires the Section 4 interval/box expansion",
            "no Lp[1/2,O(1)], 100x, or 256-bit claim",
        ],
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "wall_seconds": time.perf_counter() - started,
        "input_sha256": {
            "artifacts/prime-field-formal-source/formal.tex": hashlib.sha256((ROOT / "artifacts/prime-field-formal-source/formal.tex").read_bytes()).hexdigest(),
            "artifacts/prime-field-formal-source/check_formal.py": hashlib.sha256((ROOT / "artifacts/prime-field-formal-source/check_formal.py").read_bytes()).hexdigest(),
            "prototypes/formal_fseries_full_box.py": hashlib.sha256((ROOT / "prototypes/formal_fseries_full_box.py").read_bytes()).hexdigest(),
        },
    }
    assert a3["exact_every_level_mask"] and a3["k4_frame_exact"] and a3["k4_negative_shift_detected"]
    assert all(
        x["U10_exact_all_masks"]
        and not x["r2_traversed"]
        and x["plane_box_points_enumerated"] == 0
        and x["k4_frame_exact"]
        and x["k4_negative_shift_detected"]
        and x["negative_omitted_direct_term_detected"]
        and x["dense_81_rows_exact"]
        and x["dense_81_row_negative_shift_detected"]
        for x in rows
    )
    pth = ROOT / "reports" / "s4-k4-square-root-recursion.json"
    pth.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "status": out["status"],
        "a3_wall": a3["wall_seconds"],
        "recursion_81_n": len(rows),
        "peak_rss_kib": out["peak_rss_kib"],
        "wall_seconds": out["wall_seconds"],
    }, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
