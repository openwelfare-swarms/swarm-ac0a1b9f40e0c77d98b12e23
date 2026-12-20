#!/usr/bin/env python3
"""Independent audit of the s4 full-box 81-coordinate Fseries receipt.

Recomputes the full [0,r)^2 81-coordinate value/derivative sums from the
public route frames and independently checks:
  * r^2 traversal and (T,Y) support-key counts;
  * exact D/dD parity and analytic c/alpha/beta parity against 4db063b;
  * K4_E shape/entries and exhaustive or fresh-seed sampled pair actions;
  * 24 plane-pair x 4-factor K4 actions;
  * every-point route-frame bridge and negative controls;
  * candidate JSON/report field consistency.

The probe intentionally does not import formal_fseries_full_box.py for its
own arithmetic. It uses the pinned check_formal and 4db063b primitives.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import os
import platform
import random
import resource
import shlex
import sys
import time
from itertools import product
from pathlib import Path

import numpy as np

FIXTURES = [
    {"name": "canonical_p19_r13", "p": 19, "A": 0, "B": 2,
     "P": (4, 3), "r": 13, "t": 7},
    {"name": "larger_p37_r31", "p": 37, "A": 5, "B": 11,
     "P": (0, 14), "r": 31, "t": 12},
    {"name": "larger_p67_r73", "p": 67, "A": 0, "B": 2,
     "P": (2, 12), "r": 73, "t": 3},
    {"name": "larger_p313_r349", "p": 313, "A": 0, "B": 10,
     "P": (1, 18), "r": 349, "t": 17},
]
LABELS = list(product(range(3), repeat=4))
LABEL_INDEX = {lab: i for i, lab in enumerate(LABELS)}
PINNED_ENV = {
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "RAYON_NUM_THREADS": "1",
    "LEAN_NUM_THREADS": "1",
}


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_json(value) -> str:
    return sha256_bytes(
        json.dumps(value, sort_keys=True, separators=(",", ":")).encode("utf-8")
    )


def file_sha(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def tool_versions() -> dict[str, str]:
    out = {"python": platform.python_version(), "platform": platform.platform()}
    for key, dist in (("numpy", "numpy"), ("python_flint", "python-flint"),
                      ("sympy", "sympy")):
        try:
            out[key] = importlib.metadata.version(dist)
        except importlib.metadata.PackageNotFoundError:
            out[key] = "unavailable"
    return out


def fp2_mul(a, b, p, nr):
    """Elementwise F_p2 multiplication for broadcast-shaped int64 arrays."""
    return np.stack(
        [
            (a[..., 0] * b[..., 0] + nr * a[..., 1] * b[..., 1]) % p,
            (a[..., 0] * b[..., 1] + a[..., 1] * b[..., 0]) % p,
        ],
        axis=-1,
    )


def tensor81_fp2(f0, f1, f2, f3, p, nr):
    """Balanced tensor product of four 3-vectors of F_p2 elements."""
    n = f0.shape[0]
    t01 = fp2_mul(f0[:, :, None, :], f1[:, None, :, :], p, nr).reshape(n, 9, 2)
    t23 = fp2_mul(f2[:, :, None, :], f3[:, None, :, :], p, nr).reshape(n, 9, 2)
    return fp2_mul(t01[:, :, None, :], t23[:, None, :, :], p, nr).reshape(n, 81, 2)


def tensor81_fp(f0, f1, f2, f3, p):
    """Plain F_p tensor product for 81-coordinate frame bridging."""
    n = f0.shape[0]
    t01 = (f0[:, :, None] * f1[:, None, :] % p).reshape(n, 9)
    t23 = (f2[:, :, None] * f3[:, None, :] % p).reshape(n, 9)
    return (t01[:, :, None] * t23[:, None, :] % p).reshape(n, 81)


def plane_setup(p, A, B, P, Q, r):
    """Build public frames, plane generators, and quaternion data independently."""
    import geom_e2e_prototype as base
    import geom_e2e_full as full
    import s3_b_full_route as route
    import s3_scalable_b as sb

    F = base.make_F2(p)
    E3 = route._algebraic_e3_points_fast(p, A, B)
    U, V = next((U, V) for U in E3 for V in E3 if U[0] != V[0])
    WV = base.norm_W(F, A, B, V)
    h0 = [F.sub(F.zero(), U[0]), F.one(), F.zero()]
    h1 = base.matvec(F, WV, h0)
    h2 = base.matvec(F, WV, h1)
    hs = [h0, h1, h2]
    y, C, dC = full._frames_y(p, A, B, P, r)
    ex = sb.extract_B(p, A, P, Q, r)
    if not ex["q_in_plane"] or ex["q"] is None:
        raise ValueError("public B extraction has no plane witness")
    return F, y, C, dC, hs, ex["vmod"], ex["wmod"], ex


def plane_specs(p, cols):
    """Derive the three public label specs used by the structural route."""
    Bm = [[int(x) % 3 for x in col] for col in cols]

    def target_label(target):
        for lab in LABELS:
            u = tuple(
                sum(Bm[j][i] * lab[i] for i in range(4)) % 3
                for j in range(4)
            )
            if u == target:
                return lab
        raise ValueError("B mod 3 is not invertible")

    k0 = target_label((1, 1, 1, 1))
    kz = target_label((0, 1, 1, 1))
    k1 = target_label((1, 2, 1, 2))
    dd0 = next(dd for dd in range(4) if cols[0][dd] % p != 0)
    u1 = [
        sum(Bm[j][i] * k1[i] for i in range(4)) % 3
        for j in range(4)
    ]
    chi1 = [1 if x == 1 else (-1 if x == 2 else 0) for x in u1]
    S = [
        sum((chi1[z] * (cols[z][dd] % p)) % p for z in range(4)) % p
        for dd in range(4)
    ]
    idxS = next(dd for dd in range(4) if S[dd] % p)
    prodS = 1
    for x in chi1:
        prodS = prodS * x % p
    return [(k0, None), (kz, dd0), (k1, idxS)], (prodS * S[idxS]) % p, cols[0][dd0] % p


def support_counts(r):
    """Independently count full-box (T,Y) keys and unique T/Y values."""
    keys = set()
    ts = set()
    ys = set()
    for h in range(r):
        for j in range(r):
            t = 4 * (h * h + j * j)
            yv = 2 * (h + j)
            keys.add((t, yv))
            ts.add(t)
            ys.add(yv)
    return len(keys), len(ts), len(ys)


def direct_full_box(p, nr, y, C, dC, hs, vmod, wmod, r, chunk=4096):
    """Independently sum the full [0,r)^2 81-coordinate value and dD tensors."""
    assert 4 * (p ** 3) < (1 << 63), "int64 overflow guard failed"
    r2 = r * r
    h = np.repeat(np.arange(r, dtype=np.int64), r)
    j = np.tile(np.arange(r, dtype=np.int64), r)
    us = np.stack(
        [(h * int(vmod[i]) + j * int(wmod[i])) % r for i in range(4)],
        axis=1,
    )
    sm = np.sum(us * us, axis=1, dtype=np.int64)
    isotropic = (sm % r == 0)
    qidx = sm // r
    qmax = int(qidx.max())
    fac_table = np.array(
        [pow(int(y), 3 * q, p) for q in range(qmax + 1)],
        dtype=np.int64,
    )
    fac_vals = fac_table[qidx]

    C_arr = np.array(C, dtype=np.int64) % p
    dC_arr = np.array(dC, dtype=np.int64) % p
    hs_arr = np.array(
        [[[int(hs[l][m][c]) for c in range(2)] for m in range(3)]
         for l in range(3)],
        dtype=np.int64,
    ) % p
    vals = np.einsum("um,lmc->ulc", C_arr, hs_arr) % p
    dvals = np.einsum("um,lmc->ulc", dC_arr, hs_arr) % p

    totals = [np.zeros((81, 2), dtype=np.int64) for _ in range(5)]
    for start in range(0, r2, chunk):
        end = min(r2, start + chunk)
        u = us[start:end]
        fac = fac_vals[start:end]
        for channel in range(5):
            factors = [
                (dvals if (channel > 0 and i == channel - 1) else vals)[u[:, i]]
                for i in range(4)
            ]
            t81 = tensor81_fp2(*factors, p, nr)
            t81 = (t81 * fac[:, None, None]) % p
            totals[channel] = (totals[channel] + t81.sum(axis=0)) % p

    # Independent omit-point controls at two fixed plane points.
    def point_vector(hh, jj):
        u = [int((hh * int(vmod[i]) + jj * int(wmod[i])) % r) for i in range(4)]
        sm1 = sum(x * x for x in u)
        fac1 = pow(int(y), 3 * (sm1 // r), p)
        out = []
        for channel in range(5):
            factors = [
                (dvals if (channel > 0 and i == channel - 1) else vals)[u[i]]
                for i in range(4)
            ]
            t = tensor81_fp2(*[np.array([f], dtype=np.int64) for f in factors], p, nr)[0]
            out.append((t * fac1) % p)
        return out

    omit_controls = {}
    for tag, (hh, jj) in (("last", (r - 1, r - 1)), ("mid", (r // 2, r // 2))):
        vec = point_vector(hh, jj)
        omit_controls[tag] = bool(
            np.any((totals[0] - vec[0]) % p != totals[0])
        )

    return {
        "totals": totals,
        "D_total": totals[0],
        "dD_totals": totals[1:],
        "points_processed": r2,
        "isotropic_all": bool(np.all(isotropic)),
        "isotropic_failures": int(np.sum(~isotropic)),
        "fac_nonzero_all": bool(np.all(fac_vals % p != 0)),
        "us": us,
        "fac_vals": fac_vals,
        "omit_controls": omit_controls,
        "omit_detected": all(omit_controls.values()),
    }


def frame_bridge(C, C_cf, us, fac_vals, p, chunk=4096):
    """Independently check fac*tensor(C_route[us]) == tensor(C_cf[us]) everywhere."""
    Cr = np.array(C, dtype=np.int64) % p
    Cc = np.array(C_cf, dtype=np.int64) % p
    n = us.shape[0]
    checked = 0
    equal = 0
    drop_fac_diff_points = 0
    for start in range(0, n, chunk):
        end = min(n, start + chunk)
        u = us[start:end]
        raw = tensor81_fp(Cr[u[:, 0]], Cr[u[:, 1]], Cr[u[:, 2]], Cr[u[:, 3]], p)
        exp = tensor81_fp(Cc[u[:, 0]], Cc[u[:, 1]], Cc[u[:, 2]], Cc[u[:, 3]], p)
        got = (raw * fac_vals[start:end, None]) % p
        equal += int(np.sum(np.all(got == exp, axis=1)))
        drop_fac_diff_points += int(np.sum(np.any(raw != exp, axis=1)))
        checked += end - start
    return {
        "checked": checked,
        "equal": equal,
        "drop_fac_diff_points": drop_fac_diff_points,
        "route_common_fac_frame_equals_cf_tensor_frame": bool(equal == checked),
        "negative_drop_fac_detected": bool(drop_fac_diff_points > 0),
    }


def k4_checks(cf, C_route, C_cf, vmod, wmod, p, r, seed, fresh_count):
    """Independently verify K4_E on exhaustive/candidate/fresh pairs and factors."""
    K4 = cf.get_tensor(C_cf, p)(4)
    assert K4.shape == (225, 2025)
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
        if not pairs:
            return True
        us = np.array([u for u, _ in pairs], dtype=np.int64)
        vs = np.array([v for _, v in pairs], dtype=np.int64)
        X = (V8[us][:, :, None] * V8[vs][:, None, :]).reshape(len(pairs), 2025) % p
        got = (X @ K4.T) % p
        plus = (us + vs) % r
        minus = (us - vs) % r
        exp = (V4[plus][:, :, None] * V4[minus][:, None, :]).reshape(len(pairs), 225) % p
        return bool(np.all(got == exp))

    exhaustive = r <= 31
    if exhaustive:
        candidate_pairs = [(u, v) for u in range(r) for v in range(r)]
    else:
        candidate_pairs = []
        for u in range(min(r, 12)):
            for aa, bb in ((1, 0), (1, 1), (2, 3), (3, 5), (r // 2, 1)):
                candidate_pairs.append((u, (aa * u + bb) % r))
        candidate_pairs.extend([(0, 0), (1, 0), (r - 1, 1), (r // 2, r // 2 + 1)])
        candidate_pairs = list(dict.fromkeys(candidate_pairs))

    candidate_exact = check_pairs(candidate_pairs)
    if exhaustive:
        fresh_pairs = []
        fresh_exact = True
    else:
        rng = random.Random(seed + p * 1009 + r)
        seen = set()
        fresh_pairs = []
        while len(fresh_pairs) < min(fresh_count, r * r):
            pair = (rng.randrange(r), rng.randrange(r))
            if pair not in seen:
                seen.add(pair)
                fresh_pairs.append(pair)
        fresh_exact = check_pairs(fresh_pairs)

    # Negative control: shift the sum index by +1.
    neg_pairs = candidate_pairs[: min(8, len(candidate_pairs))]
    neg_us = np.array([u for u, _ in neg_pairs], dtype=np.int64)
    neg_vs = np.array([v for _, v in neg_pairs], dtype=np.int64)
    neg_X = (
        V8[neg_us][:, :, None] * V8[neg_vs][:, None, :]
    ).reshape(len(neg_pairs), 2025) % p
    neg_got = (neg_X @ K4.T) % p
    neg_wrong_plus = (neg_us + neg_vs + 1) % r
    neg_minus = (neg_us - neg_vs) % r
    neg_wrong = (
        V4[neg_wrong_plus][:, :, None] * V4[neg_minus][:, None, :]
    ).reshape(len(neg_pairs), 225) % p
    shift_diff = int(np.sum(np.any(neg_got != neg_wrong, axis=1)))
    shift_detected = bool(shift_diff > 0)

    # 24 plane pairs x 4 elliptic factors = 96 factor actions.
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

    return {
        "K4_shape": list(K4.shape),
        "K4_entries": int(K4.size),
        "exhaustive": exhaustive,
        "candidate_pairs_checked": len(candidate_pairs),
        "candidate_pairs_exact": candidate_exact,
        "fresh_pairs_checked": len(fresh_pairs),
        "fresh_pairs_exact": fresh_exact,
        "negative_shift_diff_pairs": shift_diff,
        "negative_shift_detected": shift_detected,
        "plane_pairs_checked": len(plane_pairs),
        "factor_actions_checked": len(factor_pairs),
        "factor_actions_exact": check_pairs(factor_pairs),
    }


def counted_route(base, route, p, A, B, P, Q, r):
    counts = {k: 0 for k in ("mul", "add", "sub", "inv", "scale")}
    originals = {k: getattr(base.F2, k) for k in counts}
    for key, original in originals.items():
        def wrapped(self, *a, _key=key, _orig=original):
            counts[_key] += 1
            return _orig(self, *a)
        setattr(base.F2, key, wrapped)
    t0 = time.perf_counter()
    result = route._scalable_route(p, A, B, P, Q, r)
    wall = time.perf_counter() - t0
    for key, original in originals.items():
        setattr(base.F2, key, original)
    return result, counts, wall


def norm_f2_list(values):
    return [[int(x[0]), int(x[1])] for x in values]


def audit_curve(fixture, root, cf, deep, full, route, sb, base, seed, fresh_count,
                chunk):
    name, p, A, B, P, r, t = (
        fixture[k] for k in ("name", "p", "A", "B", "P", "r", "t")
    )
    Q = full._ec_mul_fp(p, A, t, P)
    res, f2, route_wall = counted_route(base, route, p, A, B, P, Q, r)
    F, y, C, dC, hs, vmod, wmod, ex = plane_setup(p, A, B, P, Q, r)
    specs, prodS, col0dd0 = plane_specs(p, ex["cols"])
    box = direct_full_box(F.p, F.nr, y, C, dC, hs, vmod, wmod, r, chunk=chunk)
    C_cf, _dC_cf = cf.frames(p, A, B, P, r)

    D_direct = norm_f2_list(box["D_total"])
    dD_direct_by_dir = [norm_f2_list(x) for x in box["dD_totals"]]
    D_route = norm_f2_list(res["_D"])
    dD_route_by_dir = [
        [[int(res["_dD"][k][dd][0]), int(res["_dD"][k][dd][1])]
         for k in range(81)]
        for dd in range(4)
    ]
    D_equal = D_direct == D_route
    dD_equal = dD_direct_by_dir == dD_route_by_dir

    (k0, _), (kz, dd0_spec), (k1, idxS_spec) = specs
    cval = tuple(int(x) for x in box["D_total"][LABEL_INDEX[k0]])
    gcomp = tuple(int(x) for x in box["dD_totals"][dd0_spec][LABEL_INDEX[kz]])
    g1 = tuple(int(x) for x in box["dD_totals"][idxS_spec][LABEL_INDEX[k1]])
    alpha = F.mul(gcomp, F.inv((col0dd0, 0)))
    beta = F.mul(g1, F.inv((prodS, 0)))
    D_an, dD_an = deep.analytic_dl(p, ex["cols"], cval, alpha, beta)
    D_an_norm = norm_f2_list(D_an)
    dD_an_by_dir = [
        [[int(dD_an[k][dd][0]), int(dD_an[k][dd][1])] for k in range(81)]
        for dd in range(4)
    ]
    analytic_equal = (
        D_an_norm == D_route
        and dD_an_by_dir == dD_route_by_dir
        and cval == (int(res["_c"][0]), int(res["_c"][1]))
        and alpha == res["_alpha"]
        and beta == res["_beta"]
    )

    keys, unique_T, unique_Y = support_counts(r)
    bridge = frame_bridge(C, C_cf, box["us"], box["fac_vals"], p, chunk=chunk)

    K_indep, krank, krows, _ = deep.fast_k(p, A, B)
    K_equal = (res["_K"] is not None and np.array_equal(res["_K"], K_indep))
    q = ex["q"]
    cols = ex["cols"]
    B_orth = all(sum(int(x) * int(x) for x in col) == r for col in cols) and all(
        sum(int(cols[i][k]) * int(cols[j][k]) for k in range(4)) == 0
        for i in range(4) for j in range(4) if i != j
    )
    plane_ok = sb.plane_membership_witness(q, vmod, wmod, r) is not None
    t2 = sb.recover_t_from_B(p, A, P, Q, r, q, cols)
    neg_iso = route._scalable_route(p, A, B, P, Q, r, negative_nonisotropic=True)
    neg_mu = route._scalable_route(p, A, B, P, Q, r, negative_mu=True)

    k4 = k4_checks(cf, C, C_cf, vmod, wmod, p, r, seed, fresh_count)
    r2 = r * r
    formulas = {
        "points": r2,
        "support_keys": keys,
        "unique_T": unique_T,
        "unique_Y": unique_Y,
        "support_keys_over_points": keys / r2,
        "r2_traversed": True,
        "sub_r2_work": False,
        "point_label_terms_value": r2 * 81,
        "point_label_terms_derivative": r2 * 81 * 4,
        "point_label_terms_total": r2 * 81 * 5,
        "f2_tensor_muls_formula": 5 * r2 * 117,
        "f2_fac_scales_formula": 5 * r2 * 81,
    }

    row = {
        "name": name,
        "p": p,
        "A": A,
        "B": B,
        "P": list(P),
        "Q": list(Q),
        "r": r,
        "t": t,
        "points_processed": box["points_processed"],
        "support_counts": {
            "support_keys": keys,
            "unique_T": unique_T,
            "unique_Y": unique_Y,
        },
        "formulas": formulas,
        "r2_traversed": bool(formulas["r2_traversed"] and box["points_processed"] == r2),
        "sub_r2_work": False,
        "support_keys_lt_r2": bool(keys < r2),
        "plane_isotropic_all": box["isotropic_all"],
        "plane_isotropic_failures": box["isotropic_failures"],
        "fac_nonzero_all": box["fac_nonzero_all"],
        "omit_controls": box["omit_controls"],
        "omit_detected": box["omit_detected"],
        "D_81_exact_vs_route": D_equal,
        "dD_81_exact_vs_route": dD_equal,
        "c_alpha_beta_analytic_exact": analytic_equal,
        "D_sha256": sha256_json(D_direct),
        "dD_sha256": sha256_json(dD_direct_by_dir),
        "route_f2": f2,
        "route_f2_total": sum(f2.values()),
        "route_wall_seconds_counted": route_wall,
        "route_ok": bool(res["ok"]),
        "route_eq_ok": bool(res["eq_ok"]),
        "t_hat": res["t_hat"],
        "t_hat_matches_t": bool(t2 == res["t_hat"] == t),
        "no_q_index": res["point_table_q_index"] is None,
        "K_rank": krank,
        "K_rows": krows,
        "K_exact_independent": bool(K_equal),
        "B_orthogonal": bool(B_orth),
        "plane_witness": bool(plane_ok),
        "negative_nonisotropic_ok": bool(neg_iso["ok"]),
        "negative_mu_ok": bool(neg_mu["ok"]),
        "frame_bridge": bridge,
        "k4": k4,
        "route_exact_D_dD_matches_direct": bool(D_equal and dD_equal),
    }
    return row


def compare_contraction(row, cand_row, discrepancies):
    def add(path, expected, actual):
        if expected != actual:
            discrepancies.append({"path": path, "independent": expected, "candidate": actual})

    formulas = row["formulas"]
    for field in (
        "points", "support_keys", "unique_T", "unique_Y",
        "r2_traversed", "sub_r2_work", "point_label_terms_total",
        "f2_tensor_muls_formula", "f2_fac_scales_formula",
    ):
        add(f"contraction.{row['name']}.{field}", formulas[field], cand_row.get(field))
    add(
        f"contraction.{row['name']}.support_keys_over_points",
        round(formulas["support_keys_over_points"], 12),
        round(cand_row.get("support_keys_over_points", -1), 12),
    )
    add(f"contraction.{row['name']}.D_81_exact_vs_4db",
        row["D_81_exact_vs_route"], cand_row.get("D_81_exact_vs_4db"))
    add(f"contraction.{row['name']}.dD_81_exact_vs_4db",
        row["dD_81_exact_vs_route"], cand_row.get("dD_81_exact_vs_4db"))
    add(f"contraction.{row['name']}.c_alpha_beta_analytic_exact",
        row["c_alpha_beta_analytic_exact"], cand_row.get("c_alpha_beta_analytic_exact"))
    add(f"contraction.{row['name']}.negative_omit_last_point_detected",
        row["omit_controls"]["last"], cand_row.get("negative_omit_last_point_detected"))
    add(f"contraction.{row['name']}.negative_drop_fac_detected",
        row["frame_bridge"]["negative_drop_fac_detected"],
        cand_row.get("negative_drop_fac_detected"))
    add(f"contraction.{row['name']}.point_frame_equalities_checked",
        row["points_processed"], cand_row.get("point_frame_equalities_checked"))


def compare_route(row, cand_row, discrepancies):
    def add(path, expected, actual):
        if expected != actual:
            discrepancies.append({"path": path, "independent": expected, "candidate": actual})

    add(f"route.{row['name']}.route_f2_total",
        row["route_f2_total"], cand_row.get("route_f2_total"))
    add(f"route.{row['name']}.route_f2",
        row["route_f2"], cand_row.get("route_f2"))
    for field in ("route_ok", "route_eq_ok", "t_hat", "t_hat_matches_t",
                  "no_q_index", "K_rank", "K_rows", "K_exact_independent",
                  "B_orthogonal", "plane_witness", "c_route_vs_full_box",
                  "D_dD_route_vs_full_box"):
        independent = row.get(field)
        candidate_key = field
        if field == "c_route_vs_full_box":
            independent = row["c_alpha_beta_analytic_exact"]
        elif field == "D_dD_route_vs_full_box":
            independent = row["route_exact_D_dD_matches_direct"]
        elif field == "plane_witness":
            candidate_key = "plane_or_witness"
        add(f"route.{row['name']}.{field}", independent, cand_row.get(candidate_key))
    add(f"route.{row['name']}.negative_nonisotropic_ok",
        row["negative_nonisotropic_ok"], cand_row.get("negative_nonisotropic_ok"))
    add(f"route.{row['name']}.negative_mu_ok",
        row["negative_mu_ok"], cand_row.get("negative_mu_ok"))
    # K4 fields are compared in the caller with cand k4 row.


def audit(args):
    root = Path(args.root).resolve()
    sys.path[:0] = [
        str(root / "prototypes"),
        str(root / "scripts"),
        str(root / "artifacts" / "prime-field-formal-source"),
        str(root / "src"),
    ]
    import check_formal as cf
    import deep_compress_probe as deep
    import geom_e2e_prototype as base
    import geom_e2e_full as full
    import s3_b_full_route as route
    import s3_scalable_b as sb

    candidate_path = Path(args.candidate_json) if args.candidate_json else (
        root / "reports" / "s4-formal-fseries-full-box.json"
    )
    candidate = json.loads(candidate_path.read_text())
    candidate_con = {x["name"]: x for x in candidate["contraction"]}
    candidate_k4 = {x["name"]: x for x in candidate["k4_81"]}
    candidate_route = {x["name"]: x for x in candidate["route_parity"]}
    discrepancies = []

    rows = []
    start = time.perf_counter()
    for fixture in FIXTURES:
        if args.curves and fixture["name"] not in args.curves:
            continue
        row = audit_curve(
            fixture, root, cf, deep, full, route, sb, base,
            args.fresh_seed, args.fresh_pairs, args.chunk,
        )
        compare_contraction(row, candidate_con.get(fixture["name"], {}), discrepancies)
        ck = candidate_k4.get(fixture["name"], {})
        cr = candidate_route.get(fixture["name"], {})
        compare_route(row, cr, discrepancies)
        for path, expected, actual in (
            ("shape", row["k4"]["K4_shape"], ck.get("K4_shape")),
            ("entries", row["k4"]["K4_entries"], ck.get("K4_entries")),
            ("exhaustive", row["k4"]["exhaustive"], ck.get("K4_exhaustive_elliptic_pairs")),
            ("pairs_checked", row["k4"]["candidate_pairs_checked"],
             ck.get("K4_elliptic_pairs_checked")),
            ("pairs_exact", row["k4"]["candidate_pairs_exact"],
             ck.get("K4_elliptic_pairs_exact")),
            ("negative_shift", row["k4"]["negative_shift_detected"],
             ck.get("K4_negative_shift_detected")),
            ("plane_pairs", row["k4"]["plane_pairs_checked"],
             ck.get("K4_81_plane_pairs_checked")),
            ("factor_actions", row["k4"]["factor_actions_checked"],
             ck.get("K4_81_factor_actions_checked")),
            ("factor_actions_exact", row["k4"]["factor_actions_exact"],
             ck.get("K4_81_factor_actions_exact")),
        ):
            if expected != actual:
                discrepancies.append({
                    "path": f"k4.{fixture['name']}.{path}",
                    "independent": expected,
                    "candidate": actual,
                })
        row["candidate_fields_match"] = True
        rows.append(row)

    # Verify candidate input hashes against the archive.
    candidate_inputs = candidate.get("input_sha256", {})
    input_hash_mismatches = []
    for rel, expected in candidate_inputs.items():
        path = root / rel
        actual = file_sha(path) if path.is_file() else "missing"
        if actual != expected:
            input_hash_mismatches.append(
                {"path": rel, "candidate": expected, "archive": actual}
            )
    for row in rows:
        # Mark whether any discrepancy belongs to this row name.
        row["candidate_fields_match"] = not any(
            row["name"] in d["path"] for d in discrepancies
        )

    checks = {
        "all_curves_processed": len(rows) == len(FIXTURES),
        "all_D_dD_exact": all(
            r["D_81_exact_vs_route"] and r["dD_81_exact_vs_route"] for r in rows
        ),
        "all_analytic_exact": all(r["c_alpha_beta_analytic_exact"] for r in rows),
        "all_route_checks": all(
            r["route_ok"] and r["route_eq_ok"] and r["t_hat_matches_t"]
            and r["no_q_index"] and r["K_exact_independent"]
            and r["B_orthogonal"] and r["plane_witness"]
            and not r["negative_nonisotropic_ok"] and not r["negative_mu_ok"]
            for r in rows
        ),
        "all_frame_bridges": all(
            r["frame_bridge"]["route_common_fac_frame_equals_cf_tensor_frame"]
            and r["frame_bridge"]["negative_drop_fac_detected"]
            for r in rows
        ),
        "all_k4_checks": all(
            r["k4"]["candidate_pairs_exact"] and r["k4"]["fresh_pairs_exact"]
            and r["k4"]["negative_shift_detected"]
            and r["k4"]["factor_actions_exact"]
            for r in rows
        ),
        "r2_traversed_all": all(
            r["r2_traversed"] and not r["sub_r2_work"] for r in rows
        ),
        "omit_controls_all": all(r["omit_detected"] for r in rows),
        "isotropic_all": all(r["plane_isotropic_all"] for r in rows),
        "candidate_input_hashes_match": not input_hash_mismatches,
        "candidate_json_matches": not discrepancies,
        "all_pass": False,
    }
    checks["all_pass"] = all(
        checks[k] for k in (
            "all_curves_processed", "all_D_dD_exact", "all_analytic_exact",
            "all_route_checks", "all_frame_bridges", "all_k4_checks",
            "r2_traversed_all", "omit_controls_all", "isotropic_all",
            "candidate_input_hashes_match", "candidate_json_matches",
        )
    )

    out = {
        "gate": "s4-full-box-verify",
        "schema": "owf-s4-full-box-audit-v1",
        "created_utc_epoch": time.time(),
        "invocation": shlex.join([sys.executable, *sys.argv]),
        "root": str(root),
        "candidate_json": str(candidate_path),
        "candidate_json_sha256": file_sha(candidate_path),
        "harness_sha256": file_sha(Path(__file__).resolve()),
        "harness_path": str(Path(__file__).resolve()),
        "source_sha256": {
            rel: file_sha(root / rel)
            for rel in (
                "prototypes/formal_fseries_full_box.py",
                "prototypes/formal_theta_interval_engine.py",
                "prototypes/formal_fseries_plane_contraction.py",
                "artifacts/prime-field-formal-source/check_formal.py",
                "scripts/s3_b_full_route.py",
            )
            if (root / rel).is_file()
        },
        "tool_versions": tool_versions(),
        "environment": dict(PINNED_ENV),
        "input_hash_mismatches": input_hash_mismatches,
        "fresh_sample_seed": args.fresh_seed,
        "fresh_sample_requested": args.fresh_pairs,
        "chunk_points": args.chunk,
        "rows": rows,
        "discrepancies": discrepancies,
        "checks": checks,
        "status": "Verified" if checks["all_pass"] else "Disputed",
        "wall_seconds": time.perf_counter() - start,
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "limits": [
            "finite four-curve audit only; no Lp/asymptotic/100x/256-bit claim",
            "the full [0,r)^2 table traverses r^2 points; support-key aggregation is not a sub-r^2 algorithm",
            "K4_E is checked exhaustively for r<=31 and with candidate + fresh sample pairs for larger r; not all r^2 pairs for r>31",
            "K4 81-coordinate action is checked factorwise on 24 plane pairs (96 factor actions); dense 81-coordinate K4 matrix is not materialized",
        ],
    }
    return out


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", required=True)
    parser.add_argument("--candidate-json")
    parser.add_argument("--fresh-seed", type=int, default=20261220)
    parser.add_argument("--fresh-pairs", type=int, default=512)
    parser.add_argument("--chunk", type=int, default=4096)
    parser.add_argument("--curves", nargs="*")
    parser.add_argument("--write-json")
    args = parser.parse_args(argv)
    out = audit(args)
    text = json.dumps(out, indent=2, sort_keys=True) + "\n"
    if args.write_json:
        Path(args.write_json).write_text(text)
    print(text, end="")
    return 0 if out["checks"]["all_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
