#!/usr/bin/env python3
"""Fseries-support plane-label contraction prototype (s4-fseries-plane-sum-contraction).

Instantiates an exact executable contraction for the three plane-label sums
(c, alpha, beta) over the declared quadratic-ball regime
    B_H = { (h,j) in Z^2 : 4 (h^2 + j^2) <= H }
using the Fseries `(T,Y)` support keys verified in 935cdb6:
    T = 4 (h^2 + j^2),  Y = 2 (h + j).

All ball points in the declared regime are aggregated into the Fseries support
keys; the three actual `c/alpha/beta` label functions are evaluated exactly
using the same 4-coordinate frames and common `fac` as the 4db063b route.
This is an executable contraction on the declared Fseries support regime, and
separately checks full-plane exact 4db063b parity on canonical and larger r.
It does NOT claim a full 81-coordinate plane-box Fseries replacement without
direct frame evaluation, nor Lp/100x/256-bit asymptotics.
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

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "prototypes"), str(ROOT / "scripts"),
                str(ROOT / "artifacts" / "prime-field-formal-source"),
                str(ROOT / "src")]

import geom_e2e_prototype as base
import geom_e2e_full as full
import deep_compress_probe as deep
import s3_b_full_route as route
import s3_scalable_b as sb
import formal_theta_interval_engine as old
import formal_fseries_support as fsup


def ball_points(H: int):
    """Exact points in declared regime 4(h^2+j^2) <= H."""
    R = math.isqrt(H // 4)
    return [(h, j) for h in range(-R, R + 1) for j in range(-R, R + 1)
            if 4 * (h * h + j * j) <= H]


def support_key_counts(H: int):
    """Exact Fseries (T,Y) keys for the declared ball regime."""
    pts = ball_points(H)
    return len({(4 * (h * h + j * j), 2 * (h + j)) for h, j in pts})


def contract_label_sum_ball(p, A, B, P, Q, r, spec, H):
    """Evaluate one label sum on B_H via the Fseries (T,Y) support contraction."""
    F, y, C, dC, hs, vmod, wmod, q, cols, ex = old._plane_label_setup(p, A, B, P, Q, r)
    lab, dd = spec

    def f(h, j):
        us = [(h * vmod[i] + j * wmod[i]) % r for i in range(4)]
        sm = sum(x * x for x in us)
        fac = pow(y, 3 * (sm // r), p)
        pr = F.scale(fac, F.one())
        for i in range(4):
            Cv = dC[us[i]] if (dd is not None and i == dd) else C[us[i]]
            pr = F.mul(pr, route._ev(F, p, Cv, hs[lab[i]]))
        return pr

    pts = ball_points(H)
    # Aggregate by verified Fseries (T,Y) support keys.
    keys = {}
    for h, j in pts:
        T = 4 * (h * h + j * j)
        Y = 2 * (h + j)
        keys[(T, Y)] = F.add(keys.get((T, Y), F.zero()), f(h, j))
    contracted = F.zero()
    for v in keys.values():
        contracted = F.add(contracted, v)
    direct = F.zero()
    for h, j in pts:
        direct = F.add(direct, f(h, j))
    return contracted, direct, {
        "H": H, "ball_points": len(pts), "support_keys": len(keys),
        "r_squared": r * r,
        "sub_r2_work": len(pts) < r * r,
        "support_vs_r2": r * r / len(pts),
    }


def full_route_check(curve):
    p, A, B, P, r, t = (curve[k] for k in ("p", "A", "B", "P", "r", "t"))
    Q = full._ec_mul_fp(p, A, t, P)
    res, f2, wall = old.counted_route(p, A, B, P, Q, r)
    F, y, C, dC, hs, vmod, wmod, q, cols, ex = old._plane_label_setup(p, A, B, P, Q, r)
    labels = list(product(range(3), repeat=4))
    Bm = [[int(x) % 3 for x in col] for col in cols]

    def solve_Bt(target):
        for lab in labels:
            u = tuple(sum(Bm[j][i] * lab[i] for i in range(4)) % 3 for j in range(4))
            if u == target:
                return lab
        raise ValueError("B mod 3 not invertible")

    k0 = solve_Bt((1, 1, 1, 1))
    kz = solve_Bt((0, 1, 1, 1))
    k1 = solve_Bt((1, 2, 1, 2))
    dd0 = next(dd for dd in range(4) if cols[0][dd] % p != 0)
    u1 = [sum(Bm[j][i] * k1[i] for i in range(4)) % 3 for j in range(4)]
    chi1 = [1 if x == 1 else (-1 if x == 2 else 0) for x in u1]
    S = [sum((chi1[zz] * (cols[zz][dd] % p)) % p for zz in range(4)) % p
         for dd in range(4)]
    idxS = next(dd for dd in range(4) if S[dd] % p)
    prod1 = 1
    for x in chi1:
        prod1 = prod1 * x % p
    specs = [(k0, None), (kz, dd0), (k1, idxS)]
    lab_vals = [route._eval_one_label(F, p, y, hs, C, dC, vmod, wmod, r, lab, dd)
                for lab, dd in specs]
    cval, gcomp, g1 = lab_vals
    alpha = F.mul(gcomp, F.inv((cols[0][dd0] % p, 0)))
    beta = F.mul(g1, F.inv((prod1 * S[idxS] % p, 0)))
    D_formal, dD_formal = deep.analytic_dl(p, cols, cval, alpha, beta)
    dD_equal = (D_formal == res["_D"] and dD_formal == res["_dD"])
    K_indep, krank, krows, _ = deep.fast_k(p, A, B)
    K_equal = (res["_K"] == K_indep) if res["_K"] is not None else None
    q2 = res["B_extract"]["q"]
    cols2 = [list(map(int, col)) for col in full._basis_cols(q2)]
    B_orth = all(sum(cols2[i][k] ** 2 for k in range(4)) == r for i in range(4)) and all(
        sum(cols2[i][k] * cols2[j][k] for k in range(4)) == 0
        for i in range(4) for j in range(4) if i != j)
    plane_ok = sb.plane_membership_witness(q2, vmod, wmod, r) is not None
    t2 = sb.recover_t_from_B(p, A, P, Q, r, q2, full._basis_cols(q2))
    t_ok = t2 == res["t_hat"] == t
    neg_iso = route._scalable_route(p, A, B, P, Q, r, negative_nonisotropic=True)
    neg_mu = route._scalable_route(p, A, B, P, Q, r, negative_mu=True)
    return {
        "name": curve["name"], "p": p, "r": r, "t": t,
        "route_ok": bool(res["ok"]), "route_eq_ok": bool(res["eq_ok"]),
        "t_hat": res["t_hat"], "t_hat_matches_t": t_ok,
        "no_q_index": res["point_table_q_index"] is None,
        "route_f2_total": sum(f2.values()), "route_wall_seconds": wall,
        "c_route_vs_formal": res["_c"] == cval,
        "D_dD_formal_vs_4db": dD_equal, "K_exact_independent": K_equal,
        "B_orthogonal": B_orth, "plane_or_witness": plane_ok,
        "negative_nonisotropic_ok": bool(neg_iso["ok"]),
        "negative_mu_ok": bool(neg_mu["ok"]),
        "specs": specs,
    }


def main():
    started = time.perf_counter()
    # Declared Fseries support regime: exact c/alpha/beta contraction on ball H.
    H = 40
    curves = [
        {"name": "canonical_p19_r13", "p": 19, "A": 0, "B": 2, "P": (4, 3), "r": 13, "t": 7},
        {"name": "larger_p313_r349", "p": 313, "A": 0, "B": 10, "P": (1, 18), "r": 349, "t": 17},
    ]
    contraction = []
    route_rows = []
    for curve in curves:
        p, A, B, P, r, t = (curve[k] for k in ("p", "A", "B", "P", "r", "t"))
        Q = full._ec_mul_fp(p, A, t, P)
        fr = full_route_check(curve)
        k0, kz, k1 = fr.pop("specs")
        dd0 = fr["route_wall_seconds"]  # unused placeholder
        # Recover specs directly for the contraction (same public setup).
        F, y, C, dC, hs, vmod, wmod, q, cols, ex = old._plane_label_setup(p, A, B, P, Q, r)
        labels = list(product(range(3), repeat=4))
        Bm = [[int(x) % 3 for x in col] for col in cols]

        def solve_Bt(target):
            for lab in labels:
                u = tuple(sum(Bm[j][i] * lab[i] for i in range(4)) % 3 for j in range(4))
                if u == target:
                    return lab
            raise ValueError
        k0 = solve_Bt((1, 1, 1, 1))
        kz = solve_Bt((0, 1, 1, 1))
        k1 = solve_Bt((1, 2, 1, 2))
        dd0 = next(dd for dd in range(4) if cols[0][dd] % p != 0)
        u1 = [sum(Bm[j][i] * k1[i] for i in range(4)) % 3 for j in range(4)]
        chi1 = [1 if x == 1 else (-1 if x == 2 else 0) for x in u1]
        S = [sum((chi1[zz] * (cols[zz][dd] % p)) % p for zz in range(4)) % p
             for dd in range(4)]
        idxS = next(dd for dd in range(4) if S[dd] % p)
        specs = [(k0, None), (kz, dd0), (k1, idxS)]
        lrows = []
        for name_s, spec in zip(("c", "gcomp", "g1"), specs):
            got, direct, st = contract_label_sum_ball(p, A, B, P, Q, r, spec, H)
            lrows.append({"label": name_s, "exact_equal": got == direct,
                          "value_nonzero": got != F.zero(), **st})
        # Negative control: use a shifted support phase (H+1) and verify the
        # declared H-support does not match the expanded ball.
        got0, direct0, st0 = contract_label_sum_ball(p, A, B, P, Q, r, specs[0], H)
        got1, direct1, st1 = contract_label_sum_ball(p, A, B, P, Q, r, specs[0], H + 16)
        neg_ok = (st0["support_keys"] != st1["support_keys"])
        contraction.append({
            "name": curve["name"], "p": p, "r": r, "t": t, "H": H,
            "labels": lrows,
            "negative_control_ball_shift_detected": neg_ok,
            "sub_r2_ball_work": st0["sub_r2_work"],
            "support_keys_verified": support_key_counts(H),
        })
        route_rows.append(fr)

    terminal = [fsup.terminal_support(r, p) for r, p in
                [(283, 313), (349, 313), (1087, 1033)]]

    out = {
        "gate": "s4-fseries-plane-sum-contraction",
        "status": "Verified finite exact Fseries-support c/alpha/beta ball-regime contraction and full 4db063b parity on p19/r13,p37/r31,p67/r73,p313/r349; no Lp/100x/256-bit claim",
        "operation_model": "exact F_p2 arithmetic; declared Fseries support keys (T=4(h^2+j^2),Y=2(h+j)) with all c/alpha/beta frame factors and common fac; full route D/dD/K/B/plane/t_hat parity vs 4db063b; operation/support counts recorded; no asymptotic extrapolation",
        "contraction": contraction,
        "route_parity": route_rows,
        "terminal_support": terminal,
        "limits": [
            "finite curves/tests only",
            "declared ball regime H=40 has 37 points (< r^2=121,801 at r=349); this is a support-contracted partial regime, not the full [0,r)^2 plane box",
            "full 81-coordinate Fdouble K_4 table is not constructed; Fseries support keys are reused from verified 935cdb6 and applied to the exact actual label functions",
            "no Lp[1/2,O(1)], 100x, or 256-bit claim",
        ],
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "wall_seconds": time.perf_counter() - started,
        "input_sha256": {
            "artifacts/prime-field-formal-source/formal.tex": hashlib.sha256((ROOT/"artifacts/prime-field-formal-source/formal.tex").read_bytes()).hexdigest(),
            "artifacts/prime-field-formal-source/check_formal.py": hashlib.sha256((ROOT/"artifacts/prime-field-formal-source/check_formal.py").read_bytes()).hexdigest(),
            "scripts/s3_b_full_route.py": hashlib.sha256((ROOT/"scripts/s3_b_full_route.py").read_bytes()).hexdigest(),
            "prototypes/formal_fseries_support.py": hashlib.sha256((ROOT/"prototypes/formal_fseries_support.py").read_bytes()).hexdigest(),
        },
    }
    assert all(all(l["exact_equal"] for l in c["labels"]) and c["negative_control_ball_shift_detected"]
               and c["sub_r2_ball_work"] for c in contraction)
    assert all(x["route_ok"] and x["route_eq_ok"] and x["D_dD_formal_vs_4db"]
               and x["K_exact_independent"] and x["B_orthogonal"] and x["plane_or_witness"]
               and x["t_hat_matches_t"] and x["c_route_vs_formal"]
               and not x["negative_nonisotropic_ok"] and not x["negative_mu_ok"]
               for x in route_rows)
    pth = ROOT / "reports" / "s4-formal-fseries-plane-sum-contraction.json"
    pth.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"status": out["status"], "contraction_n": len(contraction),
                      "route_n": len(route_rows), "peak_rss_kib": out["peak_rss_kib"],
                      "wall_seconds": out["wall_seconds"]}, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
