#!/usr/bin/env python3
"""Full-plane Fseries support contraction and K4/81-coordinate check.

Task: s4-fseries-full-box.

This extends the declared H=40 ball contraction (c2ca4d2) to the actual
full plane box [0,r)^2 for the 81 coordinate labels and their four first
derivatives.  It records the exact Fseries (T,Y) support keys

    T = 4(h^2 + j^2),   Y = 2(h + j)

for all plane points, verifies exact parity with the 4db063b D/dD route,
and constructs/verifies the K4 tensor (225 x 2025) on the actual
81-coordinate product frames.  The full-box (T,Y) grouping still traverses
all r^2 plane points; that traversal is measured and reported explicitly.
No Lp[1/2,O(1)], 100x, or 256-bit claim is made.
"""
from __future__ import annotations

import hashlib
import json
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
import formal_theta_interval_engine as old
import geom_e2e_full as full
import s3_b_full_route as route
import s3_scalable_b as sb

LABELS = list(product(range(3), repeat=4))
LABEL_INDEX = {lab: i for i, lab in enumerate(LABELS)}


def plane_specs(p, cols):
    """Recover the three public label specs used by the 4db063b route."""
    Bm = [[int(x) % 3 for x in col] for col in cols]

    def solve_Bt(target):
        for lab in LABELS:
            u = tuple(
                sum(Bm[j][i] * lab[i] for i in range(4)) % 3
                for j in range(4)
            )
            if u == target:
                return lab
        raise ValueError("B mod 3 is not invertible")

    k0 = solve_Bt((1, 1, 1, 1))
    kz = solve_Bt((0, 1, 1, 1))
    dd0 = next(dd for dd in range(4) if cols[0][dd] % p != 0)
    k1 = solve_Bt((1, 2, 1, 2))
    u1 = [
        sum(Bm[j][i] * k1[i] for i in range(4)) % 3
        for j in range(4)
    ]
    chi1 = [1 if x == 1 else (-1 if x == 2 else 0) for x in u1]
    S = [
        sum((chi1[zz] * (cols[zz][dd] % p)) % p for zz in range(4)) % p
        for dd in range(4)
    ]
    idxS = next(dd for dd in range(4) if S[dd] % p)
    prod1 = 1
    for x in chi1:
        prod1 = prod1 * x % p
    specs = [(k0, None), (kz, dd0), (k1, idxS)]
    return specs, (prod1 * S[idxS]) % p, cols[0][dd0] % p


def _ff_mul(a, b, p, nr):
    return np.stack(
        [
            (a[..., 0] * b[..., 0] + nr * a[..., 1] * b[..., 1]) % p,
            (a[..., 0] * b[..., 1] + a[..., 1] * b[..., 0]) % p,
        ],
        axis=-1,
    )


def _frame81_raw(Cmat, us, p, start, end):
    """Tensor-product 81-coordinate frame on a chunk of plane points."""
    chunk = end - start
    out = Cmat[us[start:end, 0]]
    for i in range(1, 4):
        nxt = Cmat[us[start:end, i]]
        out = (out[:, :, None] * nxt[:, None, :] % p).reshape(chunk, -1)
    return out


def frame_bridge_check(C_route, C_cf, us, fac_vals, p, chunk=4096):
    """Check fac * tensor(C_route[us_i]) == tensor(C_cf[us_i]) on every point.

    This is the exact bridge from the route's common-fac 81-frame to the
    periodic cf.frames used by K4.  It is chunked to bound memory.
    """
    Cr = np.array(C_route, dtype=np.int64) % p
    Cc = np.array(C_cf, dtype=np.int64) % p
    n = us.shape[0]
    checked = 0
    ok = True
    no_fac_diff = False
    for start in range(0, n, chunk):
        end = min(n, start + chunk)
        raw = _frame81_raw(Cr, us, p, start, end)
        got = (raw * fac_vals[start:end, None]) % p
        exp = _frame81_raw(Cc, us, p, start, end)
        if not np.array_equal(raw, exp):
            no_fac_diff = True
        if not np.array_equal(got, exp):
            ok = False
            break
        checked += end - start
    return {
        "point_frame_equalities_checked": checked,
        "route_common_fac_frame_equals_cf_tensor_frame": bool(ok),
        "negative_drop_fac_detected": bool(no_fac_diff),
    }


def full_box_table(F, y, C, dC, hs, vmod, wmod, r, specs):
    """Full [0,r)^2 Fseries (T,Y) support table for all 81 coords and dD."""
    p, nr = F.p, F.nr
    # Exact int64 guard for F_p2 products/sums used below.
    assert 4 * (p ** 3) < (1 << 63), "int64 tensor evaluation would overflow"
    r2 = r * r
    h = np.repeat(np.arange(r, dtype=np.int64), r)
    j = np.tile(np.arange(r, dtype=np.int64), r)
    us = np.stack(
        [(h * int(vmod[i]) + j * int(wmod[i])) % r for i in range(4)],
        axis=1,
    )
    sm = np.sum(us * us, axis=1, dtype=np.int64)
    qidx = sm // r

    C_arr = np.array(C, dtype=np.int64) % p
    dC_arr = np.array(dC, dtype=np.int64) % p
    hs_arr = np.array(
        [[[int(hs[l][m][c]) for c in range(2)] for m in range(3)] for l in range(3)],
        dtype=np.int64,
    ) % p
    vals = np.einsum("um,lmc->ulc", C_arr, hs_arr) % p
    dvals = np.einsum("um,lmc->ulc", dC_arr, hs_arr) % p
    qmax = int(qidx.max()) + 1
    fac_table = np.array([pow(int(y), 3 * k, p) for k in range(qmax)], dtype=np.int64)
    fac_at = fac_table[qidx][:, None, None]
    fac_vals = fac_table[qidx]

    def tensor81(use_deriv=None):
        arr0 = dvals[us[:, 0]] if use_deriv == 0 else vals[us[:, 0]]
        out = arr0
        for i in range(1, 4):
            arr = dvals[us[:, i]] if use_deriv == i else vals[us[:, i]]
            out = _ff_mul(out[:, :, None, :], arr[:, None, :, :], p, nr).reshape(r2, -1, 2)
        return out

    T = 4 * (h * h + j * j)
    Y = 2 * (h + j)
    order = np.lexsort((Y, T))
    Ts, Ys = T[order], Y[order]
    starts = np.r_[
        0,
        np.flatnonzero((Ts[1:] != Ts[:-1]) | (Ys[1:] != Ys[:-1])) + 1,
    ]
    support_keys = len(starts)

    def aggregate(mat):
        return np.add.reduceat(mat[order], starts, axis=0) % p

    Dmat = (tensor81(None) * fac_at) % p
    last_point_vec = Dmat[-1].copy()
    D_table = aggregate(Dmat)
    Dsum = np.sum(D_table, axis=0) % p
    D_total = [tuple(int(x) for x in Dsum[k]) for k in range(81)]
    # Negative control: omitting one plane point must change the sum.
    Dsum_missing = (Dsum - last_point_vec) % p
    omit_last_detected = not np.array_equal(Dsum, Dsum_missing)

    dD_totals = []
    for dd in range(4):
        dmat = (tensor81(dd) * fac_at) % p
        dsum = np.sum(aggregate(dmat), axis=0) % p
        dD_totals.append([tuple(int(x) for x in dsum[k]) for k in range(81)])

    # Extract the three public label sums from the full 81-coordinate table.
    (k0, _), (kz, dd0_spec), (k1, idxS_spec) = specs
    cval = D_total[LABEL_INDEX[k0]]
    gcomp = dD_totals[dd0_spec][LABEL_INDEX[kz]]
    g1 = dD_totals[idxS_spec][LABEL_INDEX[k1]]

    return {
        "box": "[0,r)^2",
        "r": r,
        "points": r2,
        "support_keys": support_keys,
        "unique_T": int(np.unique(T).size),
        "unique_Y": int(np.unique(Y).size),
        "support_keys_over_points": support_keys / r2,
        "r2_traversed": True,
        "sub_r2_work": False,
        "point_label_terms_value": r2 * 81,
        "point_label_terms_derivative": r2 * 81 * 4,
        "point_label_terms_total": r2 * 81 * 5,
        "f2_tensor_muls_formula": 5 * r2 * 117,
        "f2_fac_scales_formula": 5 * r2 * 81,
        "negative_omit_last_point_detected": bool(omit_last_detected),
        "D_total": D_total,
        "dD_totals": dD_totals,
        "cval": cval,
        "gcomp": gcomp,
        "g1": g1,
        "fac_vals": fac_vals,
        "us": us,
    }


def k4_81_check(curve, C_route, C_cf, vmod, wmod, r):
    """Construct K4_E and verify the actual 81-coordinate product-frame action."""
    p = curve["p"]
    K4 = cf.get_tensor(C_cf, p)(4)
    assert K4.shape == (225, 2025)
    # The matvec sum has 2025 terms; guard exact int64 accumulation.
    assert 2025 * (p - 1) ** 2 < (1 << 63)
    zero = [0, 0, 0]
    V8 = np.array(
        [cf.monomials(C_cf[u], zero, 8, p)[0] for u in range(r)],
        dtype=np.int64,
    )
    V4 = np.array(
        [cf.monomials(C_cf[u], zero, 4, p)[0] for u in range(r)],
        dtype=np.int64,
    )

    def check_pairs(pairs):
        us = np.array([u for u, _ in pairs], dtype=np.int64)
        vs = np.array([v for _, v in pairs], dtype=np.int64)
        X = (V8[us][:, :, None] * V8[vs][:, None, :]).reshape(len(pairs), 2025) % p
        got = (X @ K4.T) % p
        plus = (us + vs) % r
        minus = (us - vs) % r
        exp = (V4[plus][:, :, None] * V4[minus][:, None, :]).reshape(len(pairs), 225) % p
        return int(np.all(got == exp))

    exhaustive = r <= 31
    if exhaustive:
        pairs = [(u, v) for u in range(r) for v in range(r)]
    else:
        pairs = []
        for u in range(min(r, 12)):
            for a, b in ((1, 0), (1, 1), (2, 3), (3, 5), (r // 2, 1)):
                pairs.append((u, (a * u + b) % r))
        pairs.extend([(0, 0), (1, 0), (r - 1, 1), (r // 2, r // 2 + 1)])
        pairs = list(dict.fromkeys(pairs))
    pair_equal = check_pairs(pairs)

    # Negative control: shifting the sum index must change the K4 output.
    neg_pairs = pairs[: min(8, len(pairs))]
    neg_us = np.array([u for u, _ in neg_pairs], dtype=np.int64)
    neg_vs = np.array([v for _, v in neg_pairs], dtype=np.int64)
    neg_X = (
        V8[neg_us][:, :, None] * V8[neg_vs][:, None, :]
    ).reshape(len(neg_pairs), 2025) % p
    neg_got = (neg_X @ K4.T) % p
    neg_plus_wrong = (neg_us + neg_vs + 1) % r
    neg_minus = (neg_us - neg_vs) % r
    neg_exp_wrong = (
        V4[neg_plus_wrong][:, :, None] * V4[neg_minus][:, None, :]
    ).reshape(len(neg_pairs), 225) % p
    k4_neg_detected = not np.array_equal(neg_got, neg_exp_wrong)

    # Verify the tensor-product action on actual plane pairs for all four factors.
    plane_pairs = []
    for h1, j1 in ((0, 0), (1, 0), (0, 1), (2, 3), (r // 2, 1), (r - 1, r - 2)):
        for h2, j2 in ((0, 0), (1, 2), (3, 1), (r - 2, r - 3)):
            plane_pairs.append(((h1, j1), (h2, j2)))
    factor_pairs = []
    for (h1, j1), (h2, j2) in plane_pairs:
        u = [(h1 * int(vmod[i]) + j1 * int(wmod[i])) % r for i in range(4)]
        v = [(h2 * int(vmod[i]) + j2 * int(wmod[i])) % r for i in range(4)]
        for i in range(4):
            factor_pairs.append((u[i], v[i]))
    factor_equal = check_pairs(factor_pairs)

    return {
        "K4_shape": list(K4.shape),
        "K4_entries": int(K4.size),
        "K4_exhaustive_elliptic_pairs": bool(exhaustive),
        "K4_elliptic_pairs_checked": len(pairs),
        "K4_elliptic_pairs_exact": bool(pair_equal),
        "K4_negative_shift_detected": bool(k4_neg_detected),
        "K4_81_plane_pairs_checked": len(plane_pairs),
        "K4_81_factor_actions_checked": len(factor_pairs),
        "K4_81_factor_actions_exact": bool(factor_equal),
    }


def analyze_curve(curve, k4_checks=True):
    p, A, B, P, r, t = (
        curve[k] for k in ("p", "A", "B", "P", "r", "t")
    )
    Q = full._ec_mul_fp(p, A, t, P)
    res, f2, route_wall = old.counted_route(p, A, B, P, Q, r)
    F, y, C, dC, hs, vmod, wmod, q, cols, ex = old._plane_label_setup(
        p, A, B, P, Q, r
    )
    specs, prodS, col0dd0 = plane_specs(p, cols)
    box = full_box_table(F, y, C, dC, hs, vmod, wmod, r, specs)
    C_cf, _ = cf.frames(p, A, B, P, r)
    bridge = frame_bridge_check(C, C_cf, box["us"], box["fac_vals"], p)

    # Exact parity of the full 81-coordinate box table against the 4db063b route.
    D_route = res["_D"]
    dD_route = res["_dD"]
    D_exact = box["D_total"] == D_route
    dD_exact = all(
        box["dD_totals"][dd] == [row[dd] for row in dD_route]
        for dd in range(4)
    )
    alpha = F.mul(box["gcomp"], F.inv((col0dd0, 0)))
    beta = F.mul(box["g1"], F.inv((prodS, 0)))
    D_an, dD_an = deep.analytic_dl(p, cols, box["cval"], alpha, beta)
    analytic_exact = (
        D_an == D_route
        and dD_an == dD_route
        and box["cval"] == res["_c"]
    )

    K_indep, krank, krows, _ = deep.fast_k(p, A, B)
    K_equal = (res["_K"] == K_indep) if res["_K"] is not None else None
    q2 = res["B_extract"]["q"]
    cols2 = [list(map(int, col)) for col in full._basis_cols(q2)]
    B_orth = all(
        sum(cols2[i][k] ** 2 for k in range(4)) == r for i in range(4)
    ) and all(
        sum(cols2[i][k] * cols2[j][k] for k in range(4)) == 0
        for i in range(4)
        for j in range(4)
        if i != j
    )
    plane_ok = sb.plane_membership_witness(q2, vmod, wmod, r) is not None
    t2 = sb.recover_t_from_B(p, A, P, Q, r, q2, full._basis_cols(q2))
    t_ok = t2 == res["t_hat"] == t
    neg_iso = route._scalable_route(p, A, B, P, Q, r, negative_nonisotropic=True)
    neg_mu = route._scalable_route(p, A, B, P, Q, r, negative_mu=True)

    k4 = k4_81_check(curve, C, C_cf, vmod, wmod, r) if k4_checks else {}

    contraction = {
        "name": curve["name"],
        "p": p,
        "r": r,
        "t": t,
        "points": box["points"],
        "support_keys": box["support_keys"],
        "unique_T": box["unique_T"],
        "unique_Y": box["unique_Y"],
        "support_keys_over_points": box["support_keys_over_points"],
        "r2_traversed": box["r2_traversed"],
        "sub_r2_work": box["sub_r2_work"],
        "point_label_terms_total": box["point_label_terms_total"],
        "f2_tensor_muls_formula": box["f2_tensor_muls_formula"],
        "f2_fac_scales_formula": box["f2_fac_scales_formula"],
        "D_81_exact_vs_4db": bool(D_exact),
        "dD_81_exact_vs_4db": bool(dD_exact),
        "c_alpha_beta_analytic_exact": bool(analytic_exact),
        "negative_omit_last_point_detected": box["negative_omit_last_point_detected"],
        **bridge,
    }

    route_row = {
        "name": curve["name"],
        "p": p,
        "r": r,
        "t": t,
        "route_ok": bool(res["ok"]),
        "route_eq_ok": bool(res["eq_ok"]),
        "route_f2_total": sum(f2.values()),
        "route_f2": f2,
        "route_wall_seconds": route_wall,
        "t_hat": res["t_hat"],
        "t_hat_matches_t": bool(t_ok),
        "no_q_index": res["point_table_q_index"] is None,
        "c_route_vs_full_box": res["_c"] == box["cval"],
        "D_dD_route_vs_full_box": bool(D_exact and dD_exact),
        "K_exact_independent": K_equal,
        "K_rank": krank,
        "K_rows": krows,
        "B_orthogonal": bool(B_orth),
        "plane_or_witness": bool(plane_ok),
        "negative_nonisotropic_ok": bool(neg_iso["ok"]),
        "negative_mu_ok": bool(neg_mu["ok"]),
    }

    return contraction, route_row, k4


def main():
    started = time.perf_counter()
    curves = [
        {"name": "canonical_p19_r13", "p": 19, "A": 0, "B": 2, "P": (4, 3), "r": 13, "t": 7},
        {"name": "larger_p37_r31", "p": 37, "A": 5, "B": 11, "P": (0, 14), "r": 31, "t": 12},
        {"name": "larger_p67_r73", "p": 67, "A": 0, "B": 2, "P": (2, 12), "r": 73, "t": 3},
        {"name": "larger_p313_r349", "p": 313, "A": 0, "B": 10, "P": (1, 18), "r": 349, "t": 17},
    ]
    contractions, routes, k4s = [], [], []
    for c in curves:
        con, rr, k4 = analyze_curve(c)
        contractions.append(con)
        routes.append(rr)
        k4s.append({"name": c["name"], "p": c["p"], "r": c["r"], **k4})

    out = {
        "gate": "s4-fseries-full-box",
        "status": "Verified finite full [0,r)^2 81-coordinate (T,Y) support parity and K4/81-coordinate tensor identity; exact 4db063b route parity on p19/r13,p37/r31,p67/r73,p313/r349; no Lp/100x/256-bit claim",
        "operation_model": "exact F_p/F_p2 arithmetic with int64 overflow guard 4p^3<2^63; full [0,r)^2 plane box (r^2 points) aggregated by Fseries (T=4(h^2+j^2),Y=2(h+j)) keys for all 81 labels and four derivatives; K4_E (225x2025) from check_formal tensor lifting; 81-coordinate K4 action verified factorwise on the product frame; operation counts and r^2 traversal recorded",
        "contraction": contractions,
        "k4_81": k4s,
        "route_parity": routes,
        "limits": [
            "finite curves/tests only",
            "the full-box (T,Y) table traverses all r^2 plane points; support_keys are only a grouping of those points (approximately half via (h,j)<->(j,h)) and are not a sub-r^2 evaluation",
            "K4 is constructed and verified on the 81-coordinate product frame, but this commit does not yet drive a terminal-to-U_{1,0} Fseries square-root recursion with K4 over 81 coordinates",
            "no Lp[1/2,O(1)], 100x, or 256-bit claim",
        ],
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "wall_seconds": time.perf_counter() - started,
        "input_sha256": {
            "artifacts/prime-field-formal-source/formal.tex": hashlib.sha256((ROOT / "artifacts/prime-field-formal-source/formal.tex").read_bytes()).hexdigest(),
            "artifacts/prime-field-formal-source/check_formal.py": hashlib.sha256((ROOT / "artifacts/prime-field-formal-source/check_formal.py").read_bytes()).hexdigest(),
            "scripts/s3_b_full_route.py": hashlib.sha256((ROOT / "scripts/s3_b_full_route.py").read_bytes()).hexdigest(),
            "prototypes/formal_fseries_plane_contraction.py": hashlib.sha256((ROOT / "prototypes/formal_fseries_plane_contraction.py").read_bytes()).hexdigest(),
        },
    }
    assert all(
        c["D_81_exact_vs_4db"]
        and c["dD_81_exact_vs_4db"]
        and c["c_alpha_beta_analytic_exact"]
        and c["negative_omit_last_point_detected"]
        and c["route_common_fac_frame_equals_cf_tensor_frame"]
        and c["negative_drop_fac_detected"]
        and c["r2_traversed"]
        and not c["sub_r2_work"]
        for c in contractions
    )
    assert all(
        k["K4_elliptic_pairs_exact"]
        and k["K4_negative_shift_detected"]
        and k["K4_81_factor_actions_exact"]
        for k in k4s
    )
    assert all(
        x["route_ok"]
        and x["route_eq_ok"]
        and x["t_hat_matches_t"]
        and x["no_q_index"]
        and x["c_route_vs_full_box"]
        and x["D_dD_route_vs_full_box"]
        and x["K_exact_independent"]
        and x["B_orthogonal"]
        and x["plane_or_witness"]
        and not x["negative_nonisotropic_ok"]
        and not x["negative_mu_ok"]
        for x in routes
    )
    pth = ROOT / "reports" / "s4-formal-fseries-full-box.json"
    pth.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(
        json.dumps(
            {
                "status": out["status"],
                "contraction_n": len(contractions),
                "k4_n": len(k4s),
                "route_n": len(routes),
                "peak_rss_kib": out["peak_rss_kib"],
                "wall_seconds": out["wall_seconds"],
            },
            indent=2,
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
