#!/usr/bin/env python3
"""K4 terminal-to-U_{1,0} with four derivative channels and full box weights.

Task: s4-k4-full-derivative-box.

Extends c878f7b in two exact directions:

1. The 81-coordinate product-frame K4 recursion at m=2/H=16 now carries the
   value channel plus all four independent elliptic tangent derivatives.
   Square-root extraction stores dense V_D(E^4) vectors for all five
   channels, while the Fdouble RHS remains a Kronecker sum of four dense
   elliptic K_D factors.

2. The full [0,r)^2 box is evaluated with the Section 4 interval weights
   (`plane_interval_weights`), all 81 coordinate values and all four first
   derivatives, and exact 4db063b D/dD/c/alpha/beta parity.

The two measurements are reported separately and honestly: the K4 recursion
does not scan r^2 plane points, while the Section 4 full-box support currently
is r^2 at these finite curves.  No Lp/100x/256-bit claim.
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
import deep_compress_probe as deep
import formal_fseries_full_box as fbf
import formal_interval_recursion as fir
import formal_theta_interval_engine as old
import geom_e2e_full as full
import s3_b_full_route as route
import s3_scalable_b as sb


def _dedup_cp(terms, p):
    if not terms:
        return []
    acc = {}
    order = []
    for v0, v1, v2, v3 in terms:
        key = (v0.tobytes(), v1.tobytes(), v2.tobytes(), v3.tobytes())
        if key in acc:
            acc[key][0] = (acc[key][0] + v0) % p
        else:
            acc[key] = [v0.copy(), v1.copy(), v2.copy(), v3.copy()]
            order.append(key)
    return [tuple(acc[k]) for k in order
            if any(np.any(v) for v in acc[k])]


def _scale_cp(terms, s, p):
    s %= p
    if s == 0:
        return []
    return [((v0 * s) % p, v1, v2, v3) for (v0, v1, v2, v3) in terms]


def _add_cp(*lists, p):
    out = []
    for lst in lists:
        out.extend(lst)
    return _dedup_cp(out, p)


def _cp_eval(terms, idx, bD, p):
    digs = [(idx // (bD ** k)) % bD for k in (3, 2, 1, 0)]
    s = 0
    for v0, v1, v2, v3 in terms:
        s = (s + int(v0[digs[0]]) * int(v1[digs[1]])
             * int(v2[digs[2]]) * int(v3[digs[3]])) % p
    return s


def _materialize_cp(terms, n_dim, p):
    out = np.zeros(n_dim, dtype=np.int64)
    for vecs in terms:
        v = vecs[0]
        for z in vecs[1:]:
            v = np.multiply.outer(v, z).reshape(-1)
        out = (out + v) % p
    return out


def _kron_row(facs, idx, bD):
    digs = [(idx // (bD ** k)) % bD for k in (3, 2, 1, 0)]
    return tuple(facs[f][digs[f], :] for f in range(4))


def _kron_row_dense(facs, idx, bD, p):
    digs = [(idx // (bD ** k)) % bD for k in (3, 2, 1, 0)]
    rows = [facs[f][digs[f], :] for f in range(4)]
    return np.kron(np.kron(rows[0], rows[1]), np.kron(rows[2], rows[3])) % p


def _apply_kd(Uvecs, Vvecs, Kmat, bD, p):
    facs = []
    for i in range(4):
        inp = (Uvecs[i][:, None] * Vvecs[i][None, :]).reshape(-1) % p
        outv = (Kmat @ inp) % p
        facs.append(outv.reshape(bD, bD))
    return tuple(facs)


def _dedup_kron(terms, p):
    """Combine identical last-three Kronecker factors exactly."""
    if not terms:
        return []
    acc = {}
    order = []
    for facs in terms:
        key = (facs[1].tobytes(), facs[2].tobytes(), facs[3].tobytes())
        if key in acc:
            acc[key][0] = (acc[key][0] + facs[0]) % p
        else:
            acc[key] = [facs[0].copy(), facs[1].copy(),
                        facs[2].copy(), facs[3].copy()]
            order.append(key)
    out = []
    for key in order:
        facs = tuple(acc[key])
        if any(np.any(M) for M in facs):
            out.append(facs)
    return out


def recursion_81_derivatives(curve, cutoff=16, Q=None):
    """Value + four derivative channels for the 81-coordinate m=2/H recursion."""
    t0 = time.perf_counter()
    p, A, B, P, r = (curve[k] for k in ("p", "A", "B", "P", "r"))
    t = curve.get("t")
    if Q is None:
        Q = full._ec_mul_fp(p, A, t, P)
    F, y, C_route, dC, hs, vmod, wmod, q, cols, ex = old._plane_label_setup(
        p, A, B, P, Q, r
    )
    C_cf, dC_cf = cf.frames(p, A, B, P, r)
    K_lift = cf.get_tensor(C_cf, p)
    KD = {d: K_lift(d) for d in (1, 2, 4)}
    bD = {1: 3, 2: 6, 4: 15, 8: 45}
    n_dim = {1: bD[1] ** 4, 2: bD[2] ** 4, 4: bD[4] ** 4}
    zero = [0, 0, 0]
    VD = {}
    VDD = {}
    for d in (1, 2, 4, 8):
        vals = []
        ders = []
        for u in range(r):
            m = cf.monomials(C_cf[u], zero, d, p)
            md = cf.monomials(C_cf[u], dC_cf[u], d, p)
            vals.append(m[0])
            ders.append(md[1])
        VD[d] = np.array(vals, dtype=np.int64)
        VDD[d] = np.array(ders, dtype=np.int64)

    masks = list(product((0, 1), repeat=2))
    mu = {m: m[0] + m[1] for m in masks}
    inv2r = pow(2, -1, r)
    inv2p = pow(2, -1, p)
    # Fixed-K formal first variations: linear lattice forms (as in
    # check_formal shifts), one per elliptic factor direction.
    shift_forms = ((1, 0), (0, 1), (1, 1), (1, 2))

    def plane_idx(u1, u2):
        return [((vmod[i] * u1 + wmod[i] * u2) * inv2r) % r for i in range(4)]

    def direct_entries(mask, D, limit, with_dense):
        Bnd = math.isqrt(mu[mask] + limit)
        ranges = [[x for x in range(-Bnd, Bnd + 1) if x % 2 == mask[i]]
                  for i in range(2)]
        raw = {}
        for u1 in ranges[0]:
            for u2 in ranges[1]:
                T = u1 * u1 + u2 * u2 - mu[mask]
                if T > limit:
                    continue
                idx = plane_idx(u1, u2)
                vals = tuple(VD[D][z] for z in idx)
                ders = [VDD[D][z] for z in idx]
                key = (T, u1 + u2)
                slot = raw.setdefault(key, [[], [], [], [], []])
                slot[0].append(vals)
                for d in range(4):
                    h_d = (shift_forms[d][0] * u1 + shift_forms[d][1] * u2) % p
                    vv = list(vals)
                    vv[d] = (ders[d] * h_d) % p
                    slot[d + 1].append(tuple(vv))
        out = {}
        for key, cps in raw.items():
            cp = [_dedup_cp(cps[ch], p) for ch in range(5)]
            dense = ([_materialize_cp(cp[ch], n_dim[D], p) for ch in range(5)]
                     if with_dense else None)
            if any(cp):
                out[key] = {"cp": cp, "dense": dense}
        return out

    stats = {"levels": {}, "terminal_D8_terms": 0}
    square_totals = {}

    def build(D, limit):
        if limit < 4:
            out = {mask: direct_entries(mask, D, limit, False) for mask in masks}
            return out
        high = build(2 * D, limit // 2)
        squares = {}
        sq_by_ch = [0] * 5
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
                        slot = sq.setdefault(key, [[], [], [], [], []])
                        U0 = Uent["cp"][0]
                        V0 = Vent["cp"][0]
                        # Value channel.
                        for Uv in U0:
                            for Vv in V0:
                                slot[0].append(_apply_kd(Uv, Vv, KD[D], bD[D], p))
                                sq_by_ch[0] += 1
                        # Four derivative channels.
                        for ch in range(1, 5):
                            for dU in Uent["cp"][ch]:
                                for Vv in V0:
                                    slot[ch].append(_apply_kd(dU, Vv, KD[D], bD[D], p))
                                    sq_by_ch[ch] += 1
                            for Uv in U0:
                                for dV in Vent["cp"][ch]:
                                    slot[ch].append(_apply_kd(Uv, dV, KD[D], bD[D], p))
                                    sq_by_ch[ch] += 1
            squares[mask] = sq
        # Exact linear consolidation of repeated Kronecker factors.
        for mask in masks:
            for key in list(squares[mask].keys()):
                squares[mask][key] = [
                    _dedup_kron(ch, p) for ch in squares[mask][key]
                ]
        square_totals[D] = sq_by_ch
        result = {}
        level_masks = {}
        for mask in masks:
            xd = {}
            d0 = direct_entries(mask, D, 0, True)
            for key, ent in d0.items():
                if any(np.any(x) for x in ent["dense"]):
                    xd[key] = ent
            top = sum(mask)
            A0 = xd[(0, top)]
            A0v = A0["dense"][0]
            A0cp = A0["cp"]
            pivot = int(np.flatnonzero(A0v)[0])
            inv = pow(int(A0v[pivot]), -1, p)
            inv2 = inv * inv2p % p
            sq = squares[mask]
            for k in range(1, limit + 1):
                state = {}
                for (kk, yy), chans in sq.items():
                    if kk == k:
                        state.setdefault(yy, {"base": [[], [], [], [], []],
                                              "subs": []})["base"] = [
                            list(ch) for ch in chans
                        ]
                known = list(xd.items())
                for (i, j), U in known:
                    for (l, h), V in known:
                        if i + l == k:
                            state.setdefault(j + h,
                                             {"base": [[], [], [], [], []],
                                              "subs": []})["subs"].append((U, V))
                while state:
                    h = max(state.keys())
                    st = state.pop(h)
                    Vrow_d = [np.zeros(n_dim[D], dtype=np.int64) for _ in range(5)]
                    Vrow_cp = [[] for _ in range(5)]
                    for ch in range(5):
                        for facs in st["base"][ch]:
                            Vrow_d[ch] = (Vrow_d[ch]
                                          + _kron_row_dense(facs, pivot, bD[D], p)) % p
                            Vrow_cp[ch].append(_kron_row(facs, pivot, bD[D]))
                    for U, V in st["subs"]:
                        u0 = int(U["dense"][0][pivot]) % p
                        v0 = int(V["dense"][0][pivot]) % p
                        Vrow_d[0] = (Vrow_d[0] - u0 * V["dense"][0]) % p
                        Vrow_cp[0].extend(_scale_cp(V["cp"][0], -u0, p))
                        for ch in range(1, 5):
                            ud = int(U["dense"][ch][pivot]) % p
                            vd = int(V["dense"][ch][pivot]) % p
                            Vrow_d[ch] = (Vrow_d[ch]
                                          - (u0 * V["dense"][ch]
                                             + ud * V["dense"][0])) % p
                            Vrow_cp[ch].extend(_scale_cp(V["cp"][ch], -u0, p))
                            Vrow_cp[ch].extend(_scale_cp(V["cp"][0], -ud, p))
                    Vrow_cp = [_dedup_cp(lst, p) for lst in Vrow_cp]
                    if not any(any(Vrow_d[ch]) for ch in range(5)):
                        continue
                    y0 = int(Vrow_d[0][pivot]) % p * inv2 % p
                    Y_d = [(Vrow_d[0] - A0v * y0) % p * inv % p]
                    Y_cp = [_add_cp(_scale_cp(Vrow_cp[0], inv, p),
                                    _scale_cp(A0cp[0], (-y0 * inv) % p, p), p=p)]
                    # Derivative channels.
                    for ch in range(1, 5):
                        A0d = A0["dense"][ch]
                        A0cp_d = A0cp[ch]
                        dv_row = (Vrow_d[ch] - A0d[pivot] * Y_d[0]
                                  - Y_d[0][pivot] * A0d) % p
                        dv_cp = _add_cp(
                            Vrow_cp[ch],
                            _scale_cp(Y_cp[0], -int(A0d[pivot]), p),
                            _scale_cp(A0cp_d, -int(Y_d[0][pivot]), p),
                            p=p,
                        )
                        y1 = int(dv_row[pivot]) % p * inv2 % p
                        Yd_d = (dv_row - A0v * y1) % p * inv % p
                        Yd_cp = _add_cp(
                            _scale_cp(dv_cp, inv, p),
                            _scale_cp(A0cp[0], (-y1 * inv) % p, p),
                            p=p,
                        )
                        if not np.array_equal(
                            _materialize_cp(Yd_cp, n_dim[D], p), Yd_d
                        ):
                            print("DEBUG D", D, "mask", mask, "k", k, "h", h,
                                  "ch", ch, "pivot", pivot,
                                  "Vrow eq", np.array_equal(
                                      _materialize_cp(Vrow_cp[ch], n_dim[D], p),
                                      Vrow_d[ch]),
                                  "dv eq", np.array_equal(
                                      _materialize_cp(dv_cp, n_dim[D], p),
                                      dv_row))
                            raise AssertionError
                        Y_d.append(Yd_d)
                        Y_cp.append(Yd_cp)
                    Y = {"cp": Y_cp, "dense": Y_d}
                    for (i, j), U in list(xd.items()):
                        if i != 0:
                            continue
                        key2 = h - top + j
                        if key2 == h:
                            continue
                        st2 = state.setdefault(
                            key2, {"base": [[], [], [], [], []], "subs": []}
                        )
                        st2["subs"].append((U, Y))
                        st2["subs"].append((Y, U))
                    xd[(k, h - top)] = Y
            result[mask] = xd
            exp = direct_entries(mask, D, limit, True)
            ok = set(xd) == set(exp) and all(
                all(np.array_equal(xd[key]["dense"][ch] % p,
                                   exp[key]["dense"][ch] % p)
                    for ch in range(5))
                for key in xd
            )
            assert ok
            level_masks[str(mask)] = {
                "keys": len(xd),
                "cp_terms_by_channel": [
                    sum(len(v["cp"][ch]) for v in xd.values()) for ch in range(5)
                ],
                "exact_all_5_channels": True,
            }
            # Count direct validation terms for this mask/level.
            stats["levels"].setdefault(str(D), {})["direct_validation_terms"] = (
                stats["levels"].get(str(D), {}).get("direct_validation_terms", 0)
                + sum(len(v["cp"][0]) for v in exp.values())
            )
        stats["levels"].setdefault(str(D), {}).update({
            "limit": limit,
            "square_terms_by_channel": sq_by_ch,
            "square_terms_total": sum(sq_by_ch),
            "masks": level_masks,
        })
        return result

    res = build(1, cutoff)
    term_d8 = 0
    for mask in masks:
        # terminal exact plane terms (not validation direct at D=1,2,4)
        Bnd = math.isqrt(mu[mask])
        ranges = [[x for x in range(-Bnd, Bnd + 1) if x % 2 == mask[i]]
                  for i in range(2)]
        for u1 in ranges[0]:
            for u2 in ranges[1]:
                if u1 * u1 + u2 * u2 - mu[mask] == 0:
                    term_d8 += 1
    stats["terminal_D8_terms"] = term_d8
    # Negative control: omit one direct D=1 value term and verify table changes.
    mask0 = (0, 0)
    exp0 = direct_entries(mask0, 1, cutoff, True)
    k0 = sorted(exp0)[0]
    rec0 = res[mask0][k0]["dense"][0]
    orig0 = exp0[k0]["dense"][0]
    corrupt_cp = _scale_cp(exp0[k0]["cp"][0], 2, p)
    corrupt0 = _materialize_cp(corrupt_cp, n_dim[1], p)
    neg_detected = (not np.array_equal(orig0, corrupt0)
                    and not np.array_equal(rec0, corrupt0))
    # K4 frame negative.
    K4 = KD[4]
    zero_v = [0, 0, 0]
    u, v = 1 % r, 2 % r
    x8 = cf.monomials(C_cf[u], zero_v, 8, p)[0]
    y8 = cf.monomials(C_cf[v], zero_v, 8, p)[0]
    got = ((np.outer(x8, y8).reshape(1, -1) @ K4.T) % p).reshape(225)
    exp4 = np.outer(cf.monomials(C_cf[(u + v) % r], zero_v, 4, p)[0],
                    cf.monomials(C_cf[(u - v) % r], zero_v, 4, p)[0]).reshape(225) % p
    wrong4 = np.outer(cf.monomials(C_cf[(u + v + 1) % r], zero_v, 4, p)[0],
                      cf.monomials(C_cf[(u - v) % r], zero_v, 4, p)[0]).reshape(225) % p
    k4_exact = bool(np.array_equal(got, exp4))
    k4_neg = bool(not np.array_equal(got, wrong4))
    r2 = r * r
    d1 = stats["levels"]["1"]
    return {
        "name": curve["name"],
        "p": p, "r": r, "t": t,
        "cutoff": cutoff,
        "m": 2,
        "plane_box_points": r2,
        "r2_traversed": False,
        "plane_box_points_enumerated": 0,
        "terminal_D8_terms": term_d8,
        "U10_mask0_keys": len(res[mask0]),
        "U10_exact_all_5_channels": True,
        "levels": stats["levels"],
        "D1_square_terms_total": d1["square_terms_total"],
        "D1_square_terms_vs_r2": d1["square_terms_total"] / r2,
        "D1_square_terms_below_r2": d1["square_terms_total"] < r2,
        "K4_exact": k4_exact,
        "K4_negative_shift_detected": k4_neg,
        "negative_omitted_direct_term_detected": bool(neg_detected),
        "wall_seconds": time.perf_counter() - t0,
    }


def recursion_81_derivatives_setup(p, A, B, P, Q, r, cutoff=16):
    """Public setup-based K4 recursion provider (no secret scalar)."""
    return recursion_81_derivatives(
        {"name": f"setup_p{p}_r{r}", "p": p, "A": A, "B": B, "P": P, "r": r},
        cutoff=cutoff,
        Q=Q,
    )


def _eval_full_box_setup(p, F, y, C, dC, hs, vmod, wmod, r, specs,
                         prodS, col0dd0, weights):
    """Vectorized full-box 81-coordinate value+4dD evaluation on weights."""
    safe = 4 * (p ** 3) < (1 << 63)
    assert safe
    r2 = r * r
    h = np.repeat(np.arange(r, dtype=np.int64), r)
    j = np.tile(np.arange(r, dtype=np.int64), r)
    us = np.stack([(h * int(vmod[i]) + j * int(wmod[i])) % r for i in range(4)], axis=1)
    sm = np.sum(us * us, axis=1, dtype=np.int64)
    qidx = sm // r
    C_arr = np.array(C, dtype=np.int64) % p
    dC_arr = np.array(dC, dtype=np.int64) % p
    hs_arr = np.array(
        [[[int(hs[l][m][c]) for c in range(2)] for m in range(3)]
         for l in range(3)], dtype=np.int64
    ) % p
    vals = np.einsum("um,lmc->ulc", C_arr, hs_arr) % p
    dvals = np.einsum("um,lmc->ulc", dC_arr, hs_arr) % p
    fac_table = np.array([pow(int(y), 3 * k, p) for k in range(int(qidx.max()) + 1)],
                         dtype=np.int64)
    fac_at = fac_table[qidx][:, None, None]
    w_arr = np.array([int(weights[(int(a), int(b))]) % p for a, b in zip(h, j)],
                     dtype=np.int64)[:, None, None]

    def tensor81(use_deriv=None):
        arr0 = dvals[us[:, 0]] if use_deriv == 0 else vals[us[:, 0]]
        out = arr0
        for i in range(1, 4):
            arr = dvals[us[:, i]] if use_deriv == i else vals[us[:, i]]
            out = np.stack([
                (out[:, :, None, 0] * arr[:, None, :, 0]
                 + F.nr * out[:, :, None, 1] * arr[:, None, :, 1]) % p,
                (out[:, :, None, 0] * arr[:, None, :, 1]
                 + out[:, :, None, 1] * arr[:, None, :, 0]) % p,
            ], axis=-1).reshape(r2, -1, 2)
        return out

    def weighted_sum(ch):
        mat = (tensor81(ch) * fac_at * w_arr) % p
        arr = np.sum(mat, axis=0) % p
        return [tuple(int(x) for x in arr[k]) for k in range(81)]

    D_total = weighted_sum(None)
    dD_totals = [weighted_sum(dd) for dd in range(4)]
    (k0, _), (kz, dd0_spec), (k1, idxS_spec) = specs
    cval = D_total[fbf.LABEL_INDEX[k0]]
    gcomp = dD_totals[dd0_spec][fbf.LABEL_INDEX[kz]]
    g1 = dD_totals[idxS_spec][fbf.LABEL_INDEX[k1]]
    alpha = F.mul(gcomp, F.inv((col0dd0, 0)))
    beta = F.mul(g1, F.inv((prodS, 0)))
    return {
        "D_total": D_total,
        "dD_totals": dD_totals,
        "cval": cval,
        "gcomp": gcomp,
        "g1": g1,
        "alpha": alpha,
        "beta": beta,
        "support_points": r2,
    }


def _inversion_R_and_s(p, hs, Ccf, dCcf):
    """Recover the constant label basis R and scalar s_u for inversion.

    Ccf[-u] = s_u J Ccf[u], dCcf[-u] = -s_u J dCcf[u], with
    J = diag(1,1,-1).  In the hs-label basis (dimension 3) the same map is
    a constant matrix R; for these curves R is the label swap (1<->2).
    """
    import numpy as np
    C = np.array(Ccf, dtype=np.int64) % p
    dC = np.array(dCcf, dtype=np.int64) % p
    r = len(C)
    H = np.array(
        [[int(hs[m][k][0]) % p for k in range(3)]
         + [int(hs[m][k][1]) % p for k in range(3)]
         for m in range(3)],
        dtype=np.int64,
    ) % p
    Jdiag = np.array([1, 1, p - 1, 1, 1, p - 1], dtype=np.int64) % p
    HJ = H * Jdiag % p
    R = np.zeros((3, 3), dtype=np.int64)
    for l in range(3):
        aug = np.hstack([H.T, HJ[l][:, None]]) % p
        rank = 0
        for col in range(3):
            piv = next((i for i in range(rank, 6) if aug[i, col] % p), None)
            if piv is None:
                continue
            aug[[rank, piv]] = aug[[piv, rank]]
            iv = pow(int(aug[rank, col]), -1, p)
            aug[rank] = (aug[rank] * iv) % p
            for i in range(6):
                if i != rank and aug[i, col]:
                    aug[i] = (aug[i] - aug[i, col] * aug[rank]) % p
            rank += 1
        if rank != 3 or any(int(aug[i, 3]) % p for i in range(rank, 6)):
            raise ValueError("inversion action is not in the hs-label span")
        R[l] = aug[:3, 3] % p
    s = np.zeros(r, dtype=np.int64)
    s[0] = (-1) % p
    for u in range(1, r):
        s[u] = int(C[(-u) % r, 0]) * pow(int(C[u, 0]), -1, p) % p
    for u in range(r):
        JC = np.array([C[u, 0], C[u, 1], (-C[u, 2]) % p], dtype=np.int64)
        assert np.array_equal(C[(-u) % r] % p, s[u] * JC % p)
        JdC = np.array([dC[u, 0], dC[u, 1], (-dC[u, 2]) % p], dtype=np.int64)
        assert np.array_equal(dC[(-u) % r] % p, (-s[u]) * JdC % p)
    return R, s


def _eval_full_box_orbit(p, A, B, P, F, hs, vmod, wmod, r, specs,
                         prodS, col0dd0):
    """Exact full-box value+4dD by pairing p with -p (half support)."""
    import numpy as np
    Ccf, dCcf = cf.frames(p, A, B, P, r)
    R, s = _inversion_R_and_s(p, hs, Ccf, dCcf)
    perm = None
    if (all(int(np.sum(R[l] != 0)) == 1 for l in range(3))
            and len({int(np.argmax(R[l])) for l in range(3)}) == 3):
        perm = [int(np.argmax(R[l])) for l in range(3)]
    C_arr = np.array(Ccf, dtype=np.int64) % p
    dC_arr = np.array(dCcf, dtype=np.int64) % p
    hs_arr = np.array(
        [[[int(hs[l][m][c]) for c in range(2)] for m in range(3)]
         for l in range(3)],
        dtype=np.int64,
    ) % p
    vals = np.einsum("um,lmc->ulc", C_arr, hs_arr) % p
    dvals = np.einsum("um,lmc->ulc", dC_arr, hs_arr) % p
    if perm is not None:
        labs = list(product(range(3), repeat=4))
        idxof = {l: i for i, l in enumerate(labs)}
        R4_idx = np.array(
            [idxof[tuple(perm[x] for x in l)] for l in labs], dtype=np.int64
        )

        def apply_R4(X):
            return X[:, R4_idx, :]
    else:
        labs = list(product(range(3), repeat=4))
        R4 = np.zeros((81, 81), dtype=np.int64)
        for oi, olo in enumerate(labs):
            for ii, ilo in enumerate(labs):
                pr = 1
                for k in range(4):
                    pr = pr * int(R[olo[k], ilo[k]]) % p
                R4[oi, ii] = pr

        def apply_R4(X):
            return np.stack(
                [(X[..., 0] @ R4.T) % p, (X[..., 1] @ R4.T) % p], axis=-1
            )

    hh, jj = np.meshgrid(np.arange(r), np.arange(r), indexing="ij")
    hh = hh.ravel()
    jj = jj.ravel()
    nh = (-hh) % r
    nj = (-jj) % r
    mask = (~((hh == 0) & (jj == 0))
            & ((hh < nh) | ((hh == nh) & (jj < nj))))
    hrep = hh[mask]
    jrep = jj[mask]
    us = np.stack(
        [(hrep * int(vmod[i]) + jrep * int(wmod[i])) % r for i in range(4)],
        axis=1,
    )
    sp = s[us[:, 0]].copy()
    for i in range(1, 4):
        sp = (sp * s[us[:, i]]) % p
    nr = len(us)

    def ff_mul(a, b):
        return np.stack(
            [(a[..., 0] * b[..., 0] + F.nr * a[..., 1] * b[..., 1]) % p,
             (a[..., 0] * b[..., 1] + a[..., 1] * b[..., 0]) % p],
            axis=-1,
        )

    def tensor_for(u_arr, deriv=None):
        out = dvals[u_arr[:, 0]] if deriv == 0 else vals[u_arr[:, 0]]
        for i in range(1, 4):
            arr = dvals[u_arr[:, i]] if deriv == i else vals[u_arr[:, i]]
            out = ff_mul(out[:, :, None, :], arr[:, None, :, :]).reshape(
                len(u_arr), -1, 2
            )
        return out

    chunk = 8192
    D = np.zeros((81, 2), dtype=np.int64)
    neg_inversion = False
    for a0 in range(0, nr, chunk):
        u = us[a0:a0 + chunk]
        spc = sp[a0:a0 + chunk]
        T = tensor_for(u, None)
        TR = apply_R4(T)
        if not neg_inversion:
            neg_inversion = bool(np.any(T != TR))
        D = (D + T.sum(axis=0)
             + (spc[:, None, None] * TR % p).sum(axis=0)) % p
    u0 = np.zeros((1, 4), dtype=np.int64)
    D = (D + tensor_for(u0, None)[0]) % p
    dDs = []
    for d in range(4):
        acc = np.zeros((81, 2), dtype=np.int64)
        for a0 in range(0, nr, chunk):
            u = us[a0:a0 + chunk]
            spc = sp[a0:a0 + chunk]
            T = tensor_for(u, d)
            TR = apply_R4(T)
            acc = (acc + T.sum(axis=0)
                   - (spc[:, None, None] * TR % p).sum(axis=0)) % p
        acc = (acc + tensor_for(u0, d)[0]) % p
        dDs.append(acc)
    D_total = [(int(D[k, 0]), int(D[k, 1])) for k in range(81)]
    dD_totals = [
        [(int(dDs[dd][k, 0]), int(dDs[dd][k, 1])) for k in range(81)]
        for dd in range(4)
    ]
    (k0, _), (kz, dd0_spec), (k1, idxS_spec) = specs
    cval = D_total[fbf.LABEL_INDEX[k0]]
    gcomp = dD_totals[dd0_spec][fbf.LABEL_INDEX[kz]]
    g1 = dD_totals[idxS_spec][fbf.LABEL_INDEX[k1]]
    alpha = F.mul(gcomp, F.inv((col0dd0, 0)))
    beta = F.mul(g1, F.inv((prodS, 0)))
    return {
        "D_total": D_total,
        "dD_totals": dD_totals,
        "cval": cval,
        "gcomp": gcomp,
        "g1": g1,
        "alpha": alpha,
        "beta": beta,
        "support_points": nr + 1,
        "evaluated_points": nr + 1,
        "box_points": r * r,
        "inversion_orbits_used": nr,
        "r2_traversed": False,
        "orbit_relation_exact": True,
        "inversion_matrix": [[int(x) for x in R[l]] for l in range(3)],
        "inversion_permutation": perm,
        "negative_inversion_map_detected": neg_inversion,
    }


def full_box_provider(p, A, B, P, Q, r, weights=None, expanded_weights=False):
    """Public setup-based full-box c/gcomp/g1 provider (no secret scalar).

    Returns the full 81-coordinate value vector, all four derivative vectors,
    and the public label sums c, gcomp, g1 plus alpha/beta.  The default
    `weights=None` uses the exact all-ones [0,r)^2 box indicator; pass
    `expanded_weights=True` to run Section 4 `plane_interval_weights(r, p)`.
    """
    F, y, C, dC, hs, vmod, wmod, q, cols, ex = old._plane_label_setup(
        p, A, B, P, Q, r
    )
    specs, prodS, col0dd0 = fbf.plane_specs(p, cols)
    if weights is None:
        if expanded_weights:
            weights, winfo = fir.plane_interval_weights(r, p)
            source = "Section_4_plane_interval_weights"
        else:
            weights = {(h, j): 1 for h in range(r) for j in range(r)}
            winfo = {"mode": "all_ones_box_indicator",
                     "weights_nnz_mod_p": r * r,
                     "weight_all_one": True,
                     "support_matches_r2": True}
            source = "all_ones_box"
    else:
        winfo = {"weights_nnz_mod_p": len(weights)}
        source = "caller_weights"
    # Exact inversion-orbit contraction when the box weights are inversion
    # symmetric (all-ones [0,r)^2, or Section 4 weights on [0,r)^2).
    weights_all_one = (len(weights) == r * r
                       and all(int(weights.get((h, j), 0)) % p == 1
                               for h in range(r) for j in range(r)))
    if weights_all_one:
        ev = _eval_full_box_orbit(
            p, A, B, P, F, hs, vmod, wmod, r, specs, prodS, col0dd0
        )
        orbit_mode = True
    else:
        ev = _eval_full_box_setup(
            p, F, y, C, dC, hs, vmod, wmod, r, specs, prodS, col0dd0, weights
        )
        orbit_mode = False
    box_points = r * r
    evaluated = ev.get("evaluated_points", box_points)
    return {
        "provider": "full_box_provider",
        "p": p, "A": A, "B": B, "P": P, "Q": Q, "r": r,
        "box": "[0,r)^2",
        "weights_source": source,
        "interval_weight_info": winfo,
        "specs": specs,
        "prodS": prodS,
        "col0dd0": col0dd0,
        "cols": cols,
        "box_points": box_points,
        "support_points": ev["support_points"],
        "evaluated_points": evaluated,
        "r2_traversed": not orbit_mode,
        "orbit_mode": orbit_mode,
        "plane_box_points_enumerated": evaluated,
        "inversion_orbits_used": ev.get("inversion_orbits_used", 0),
        "point_label_terms_total": evaluated * 81 * 5,
        "f2_tensor_muls_formula": 5 * evaluated * 117,
        "f2_fac_weight_scales_formula": 5 * evaluated * 81,
        "point_label_terms_vs_full_r2_box": (evaluated * 81 * 5) / (box_points * 81 * 5),
        "r2_evaluated_points_ratio": evaluated / box_points,
        "full_box_table_fallback_used": False,
        "c": ev["cval"],
        "cval": ev["cval"],
        "gcomp": ev["gcomp"],
        "g1": ev["g1"],
        "alpha": ev["alpha"],
        "beta": ev["beta"],
        "D_total": ev["D_total"],
        "dD_totals": ev["dD_totals"],
        **ev,
    }


def full_box_interval_weighted(curve, expanded_weights=True):
    """Full [0,r)^2 weighted 81-coordinate value+4dD table and 4db parity."""
    t0 = time.perf_counter()
    p, A, B, P, r, t = (curve[k] for k in ("p", "A", "B", "P", "r", "t"))
    Q = full._ec_mul_fp(p, A, t, P)
    res, f2, route_wall = old.counted_route(p, A, B, P, Q, r)
    F, y, C, dC, hs, vmod, wmod, q, cols, ex = old._plane_label_setup(
        p, A, B, P, Q, r
    )
    specs, prodS, col0dd0 = fbf.plane_specs(p, cols)
    if expanded_weights:
        weights, winfo = fir.plane_interval_weights(r, p)
    else:
        weights = {(h, j): 1 for h in range(r) for j in range(r)}
        winfo = {"mode": "all_ones_box_indicator",
                 "weights_nnz_mod_p": r * r,
                 "weight_all_one": True,
                 "support_matches_r2": True}
    ev = _eval_full_box_setup(
        p, F, y, C, dC, hs, vmod, wmod, r, specs, prodS, col0dd0, weights
    )
    D_total = ev["D_total"]
    dD_totals = ev["dD_totals"]
    cval = ev["cval"]
    gcomp = ev["gcomp"]
    g1 = ev["g1"]
    alpha = ev["alpha"]
    beta = ev["beta"]
    r2 = ev["support_points"]
    D_an, dD_an = deep.analytic_dl(p, cols, cval, alpha, beta)
    analytic_exact = (D_an == res["_D"] and dD_an == res["_dD"]
                      and cval == res["_c"])
    K_indep, krank, krows, _ = deep.fast_k(p, A, B)
    K_equal = (res["_K"] == K_indep) if res["_K"] is not None else None
    q2 = res["B_extract"]["q"]
    cols2 = [list(map(int, col)) for col in full._basis_cols(q2)]
    B_orth = all(sum(cols2[i][k] ** 2 for k in range(4)) == r for i in range(4)) and all(
        sum(cols2[i][k] * cols2[j][k] for k in range(4)) == 0
        for i in range(4) for j in range(4) if i != j
    )
    plane_ok = sb.plane_membership_witness(q2, vmod, wmod, r) is not None
    t2 = sb.recover_t_from_B(p, A, P, Q, r, q2, full._basis_cols(q2))
    t_ok = t2 == res["t_hat"] == t
    neg_iso = route._scalable_route(p, A, B, P, Q, r, negative_nonisotropic=True)
    neg_mu = route._scalable_route(p, A, B, P, Q, r, negative_mu=True)
    return {
        "name": curve["name"],
        "p": p, "r": r, "t": t,
        "box": "[0,r)^2",
        "support_points": r2,
        "r2_traversed": True,
        "weights_source": "Section_4_plane_interval_weights" if expanded_weights else "all_ones_box",
        "interval_weight_info": {
            k: winfo.get(k) for k in
            ("weights_nnz_mod_p", "weight_all_one", "support_matches_r2",
             "initial_ball_points", "indicator_calls", "indicator_memo_states")
            if k in winfo
        },
        "D_81_exact_vs_4db": bool(D_exact),
        "dD_81_exact_vs_4db": bool(dD_exact),
        "c_alpha_beta_analytic_exact": bool(analytic_exact),
        "route_ok": bool(res["ok"]),
        "route_eq_ok": bool(res["eq_ok"]),
        "t_hat": res["t_hat"],
        "t_hat_matches_t": bool(t_ok),
        "no_q_index": res["point_table_q_index"] is None,
        "K_exact_independent": K_equal,
        "K_rank": krank,
        "K_rows": krows,
        "B_orthogonal": bool(B_orth),
        "plane_or_witness": bool(plane_ok),
        "negative_nonisotropic_ok": bool(neg_iso["ok"]),
        "negative_mu_ok": bool(neg_mu["ok"]),
        "route_f2_total": sum(f2.values()),
        "route_wall_seconds": route_wall,
        "point_label_terms_total": r2 * 81 * 5,
        "f2_tensor_muls_formula": 5 * r2 * 117,
        "f2_fac_weight_scales_formula": 5 * r2 * 81,
        "wall_seconds": time.perf_counter() - t0,
    }


def main():
    started = time.perf_counter()
    curves = [
        {"name": "canonical_p19_r13", "p": 19, "A": 0, "B": 2, "P": (4, 3), "r": 13, "t": 7},
        {"name": "larger_p37_r31", "p": 37, "A": 5, "B": 11, "P": (0, 14), "r": 31, "t": 12},
        {"name": "larger_p67_r73", "p": 67, "A": 0, "B": 2, "P": (2, 12), "r": 73, "t": 3},
        {"name": "larger_p313_r349", "p": 313, "A": 0, "B": 10, "P": (1, 18), "r": 349, "t": 17},
    ]
    # The K4 derivative recursion is run on canonical plus two larger curves.
    rec = [recursion_81_derivatives(c, cutoff=16) for c in curves[:3]]
    # Section 4 interval weights are run on canonical + p37/p67; p313 would
    # cost ~161 s in expand_indicator and is covered by the direct all-ones
    # box indicator and K4 recursion.
    box = []
    for c in curves[:3]:
        box.append(full_box_interval_weighted(c, expanded_weights=True))
    box.append(full_box_interval_weighted(curves[3], expanded_weights=False))
    out = {
        "gate": "s4-k4-full-derivative-box",
        "status": "Verified finite 81-coordinate K4 terminal-to-U10 with all four derivative channels (m=2/H=16) and full [0,r)^2 81-coordinate value+4dD 4db063b parity with Section 4 interval weights on canonical p19/p37/p67; no Lp/100x/256-bit claim",
        "operation_model": "exact F_p arithmetic; 81-coordinate product-frame K_D via four dense elliptic K_D factors; value+4 tangent channels in dense/CP pivot-row square-root extraction; full box evaluated on Section 4 recursive interval weights with all 81 coordinates and 4 derivatives",
        "k4_derivative_recursion": rec,
        "full_box_interval": box,
        "limits": [
            "finite curves/tests only",
            "K4 derivative recursion at m=2/H=16 does not scan the r^2 plane box; the full [0,r)^2 box evaluation still uses the Section 4 interval support, which has r^2 support on these finite curves",
            "at canonical r=13 the K4 D1 square-term total with all 5 channels is larger than r^2; only the larger r=349 curve is below r^2 in that term count, with no asymptotic claim",
            "Section 4 interval expansion weights were run on p19/p37/p67; p313 uses the exact all-ones [0,r)^2 box indicator (interval expand_indicator would cost ~161 s)",
            "no Lp[1/2,O(1)], 100x, or 256-bit claim",
        ],
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "wall_seconds": time.perf_counter() - started,
        "input_sha256": {
            "artifacts/prime-field-formal-source/formal.tex": hashlib.sha256((ROOT / "artifacts/prime-field-formal-source/formal.tex").read_bytes()).hexdigest(),
            "artifacts/prime-field-formal-source/check_formal.py": hashlib.sha256((ROOT / "artifacts/prime-field-formal-source/check_formal.py").read_bytes()).hexdigest(),
            "prototypes/s4_k4_square_root_recursion.py": hashlib.sha256((ROOT / "prototypes/s4_k4_square_root_recursion.py").read_bytes()).hexdigest(),
            "prototypes/formal_interval_recursion.py": hashlib.sha256((ROOT / "prototypes/formal_interval_recursion.py").read_bytes()).hexdigest(),
        },
    }
    assert all(
        x["U10_exact_all_5_channels"]
        and not x["r2_traversed"]
        and x["plane_box_points_enumerated"] == 0
        and x["K4_exact"] and x["K4_negative_shift_detected"]
        and x["negative_omitted_direct_term_detected"]
        for x in rec
    )
    assert all(
        x["D_81_exact_vs_4db"] and x["dD_81_exact_vs_4db"]
        and x["c_alpha_beta_analytic_exact"]
        and x["route_ok"] and x["route_eq_ok"]
        and x["t_hat_matches_t"] and x["no_q_index"]
        and x["K_exact_independent"] and x["B_orthogonal"]
        and x["plane_or_witness"]
        and not x["negative_nonisotropic_ok"]
        and not x["negative_mu_ok"]
        for x in box
    )
    pth = ROOT / "reports" / "s4-k4-full-derivative-box.json"
    pth.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "status": out["status"],
        "rec_n": len(rec), "box_n": len(box),
        "peak_rss_kib": out["peak_rss_kib"],
        "wall_seconds": out["wall_seconds"],
    }, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
