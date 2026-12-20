#!/usr/bin/env python3
"""Formal.tex Fseries / tensor-doubling support prototype (s4-formal-fseries-support).

This instantiates the actual formal Section 2 Fseries duplication identity
(U_{D,delta} tensor square -> U_{2D,delta xor gamma}) on elliptic frame
functions, verifies complete coefficient equality against direct lattice
enumeration including the T and Y (linear) marks, and measures the support
reduction from direct ball enumeration.

It also evaluates the Section 4.2 terminal nonnegative support count from the
W_j ladder on larger-r curves (r=283, 349, 1087, 16693), where the terminal
support is strictly smaller than r^2, and checks exact 4db063b route parity on
canonical p=19/r=13 plus larger p=37/r=31, p=67/r=73, and p=313/r=349.

Limits are explicit: the full 81-coordinate plane box Fseries sum (with all
quadratic marks and Section 4.2 diagonal weights simultaneously) is not yet
instantiated here; Fseries tests are complete vector/tensor/linear-mark table
checks on the elliptic frame, and route parity is checked separately.  No
Lp[1/2,O(1)], 100x, or 256-bit claim is made.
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
sys.path[:0] = [str(ROOT / "prototypes"), str(ROOT / "scripts"),
                str(ROOT / "artifacts" / "prime-field-formal-source"),
                str(ROOT / "src")]
import check_formal as cf
import box_residue as br
import geom_e2e_prototype as base
import geom_e2e_full as full
import s3_b_full_route as route
import s3_scalable_b as sb
import deep_compress_probe as deep
import formal_theta_interval_engine as old


def exact_fseries_ball(curve, W, phase, n, shifts, cutoff):
    """Run the check_formal Fdouble recursion and return U_{1,0} table stats.

    The full vector-valued table at every level D and every mask is compared to
    direct enumeration.  `support_keys` counts nonzero (T,Y) keys in the final
    U_{1,0} table, whereas `direct_ball_points` counts explicit lattice points
    in the initial ball N(2x) <= cutoff.
    """
    p, a, b, P, r = curve
    C, dC = cf.frames(p, a, b, P, r)
    K = cf.get_tensor(C, p)
    inv2r = cf.inverse(2, r)
    inv2p = cf.inverse(2, p)
    m = len(W)
    masks = list(product((0, 1), repeat=m))
    mu = {h: sum(v * w for v, w in zip(h, W)) for h in masks}
    seen = 0
    cancelled = 0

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
        nonlocal seen, cancelled
        if limit < 4:
            return {h: direct(h, D, 0) for h in masks}
        high = build(2 * D, limit // 2)
        tensor = K(D)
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
                        M = cf.termwise(U, V).reshape(2, -1) @ tensor.T % p
                        M = M.reshape(2, len(cf.labels(D)), -1)
                        key = (kk, 2 * j)
                        square[key] = (square.get(key, 0) + M) % p
            tab = square_root(mask, D, limit, square)
            exp = direct(mask, D, limit)
            assert set(tab) == set(exp), (mask, D, len(tab), len(exp))
            assert all(np.array_equal(tab[k], exp[k]) for k in tab)
            seen += len(tab)
            v = sum(V for (i, j), V in tab.items() if i == 0)
            cancelled += int(not (v[0] % p).any())
            out[mask] = tab
        return out

    t0 = time.perf_counter()
    res = build(1, cutoff)
    tab = res[(0,) * m]
    R = cf.isqrt(cutoff // 4)
    direct_ball = 0
    for x in range(-R, R + 1):
        for y in range(-R, R + 1):
            if 4 * (x * x + y * y) <= cutoff:
                direct_ball += 1
    return {
        "p": p, "r": r, "m": m, "cutoff": cutoff,
        "support_keys": len(tab),
        "T_values": len({k[0] for k in tab}),
        "Y_values": len({k[1] for k in tab}),
        "direct_ball_points": direct_ball,
        "support_reduction_direct_over_table": direct_ball / len(tab) if tab else None,
        "seen_coefficient_vectors": seen,
        "cancelled_unmarked_minima": cancelled,
        "wall_seconds": time.perf_counter() - t0,
    }


def terminal_support(r: int, p: int):
    """Exact Section 4.2 terminal nonnegative support count vs r^2."""
    B = r
    l = br.default_steps(B)
    W = [2 * B]
    for _ in range(l):
        W.append(br._next_W(W[-1]))
    Wl = W[-1]
    R = math.isqrt(2 * Wl * Wl)
    cnt = sum(math.isqrt(2 * Wl * Wl - x * x) + 1 for x in range(R + 1))
    return {
        "r": r, "p": p, "l": l, "W0": 2 * B, "W_l": Wl,
        "terminal_nonnegative_points": cnt,
        "r_squared": r * r,
        "r2_over_terminal": (r * r) / cnt,
        "terminal_smaller_than_r2": cnt < r * r,
    }


def route_parity(curve):
    p, A, B, P, r, t = (curve[k] for k in ("p", "A", "B", "P", "r", "t"))
    Q = full._ec_mul_fp(p, A, t, P)
    route_res, route_f2, route_wall = old.counted_route(p, A, B, P, Q, r)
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
    dd0 = next(dd for dd in range(4) if cols[0][dd] % p != 0)
    k1 = solve_Bt((1, 2, 1, 2))
    u1 = [sum(Bm[j][i] * k1[i] for i in range(4)) % 3 for j in range(4)]
    chi1 = [1 if x == 1 else (-1 if x == 2 else 0) for x in u1]
    S = [sum((chi1[zz] * (cols[zz][dd] % p)) % p for zz in range(4)) % p
         for dd in range(4)]
    idxS = next(dd for dd in range(4) if S[dd] % p)
    prod1 = 1
    for x in chi1:
        prod1 = prod1 * x % p
    # Direct full-plane formal labels (reference; exact parity target).
    cval = route._eval_one_label(F, p, y, hs, C, dC, vmod, wmod, r, k0)
    gcomp = route._eval_one_label(F, p, y, hs, C, dC, vmod, wmod, r, kz, dd0)
    g1 = route._eval_one_label(F, p, y, hs, C, dC, vmod, wmod, r, k1, idxS)
    alpha = F.mul(gcomp, F.inv((cols[0][dd0] % p, 0)))
    beta = F.mul(g1, F.inv((prod1 * S[idxS] % p, 0)))
    D_f, dD_f = deep.analytic_dl(p, cols, cval, alpha, beta)
    dD_eq = (D_f == route_res["_D"] and dD_f == route_res["_dD"])
    K_indep, krank, krows, _ = deep.fast_k(p, A, B)
    K_eq = route_res["_K"] == K_indep if route_res["_K"] is not None else None
    q2 = route_res["B_extract"]["q"]
    cols2 = [list(map(int, col)) for col in full._basis_cols(q2)]
    B_orth = all(sum(cols2[i][k] ** 2 for k in range(4)) == r for i in range(4)) and all(
        sum(cols2[i][k] * cols2[j][k] for k in range(4)) == 0
        for i in range(4) for j in range(4) if i != j)
    plane_ok = sb.plane_membership_witness(q2, vmod, wmod, r) is not None
    t2 = sb.recover_t_from_B(p, A, P, Q, r, q2, full._basis_cols(q2))
    t_ok = t2 == route_res["t_hat"] == t
    neg_iso = route._scalable_route(p, A, B, P, Q, r, negative_nonisotropic=True)
    neg_mu = route._scalable_route(p, A, B, P, Q, r, negative_mu=True)
    return {
        "name": curve["name"], "p": p, "r": r, "t": t,
        "route_ok": bool(route_res["ok"]), "route_eq_ok": bool(route_res["eq_ok"]),
        "t_hat": route_res["t_hat"], "t_hat_matches_t": t_ok,
        "no_q_index": route_res["point_table_q_index"] is None,
        "route_wall_seconds": route_wall, "route_f2": route_f2,
        "route_f2_total": sum(route_f2.values()),
        "D_dD_formal_vs_4db": dD_eq, "K_exact_independent": K_eq,
        "K_rank": krank, "K_rows": krows,
        "B_orthogonal": B_orth, "plane_or_witness": plane_ok,
        "negative_nonisotropic_ok": bool(neg_iso["ok"]),
        "negative_mu_ok": bool(neg_mu["ok"]),
    }


def main():
    started = time.perf_counter()
    # 1. Fseries exact 2D vector/mark table support tests.
    fseries = []
    for (curve, label) in [
        ((19, 0, 2, (4, 3), 13), "canonical_p19_r13"),
        ((313, 0, 10, (1, 18), 349), "larger_p313_r349"),
    ]:
        for H in (20, 40):
            res = exact_fseries_ball(curve, (1, 1), 2, (2, 3), (4, 1), H)
            res["name"] = label
            fseries.append(res)

    # 2. Section 4.2 terminal support vs r^2 on larger-r ladders.
    terminal = [terminal_support(r, p) for r, p in
                [(13, 19), (31, 37), (73, 67), (283, 313), (349, 313),
                 (1087, 1033), (16693, 16477)]]

    # 3. Exact 4db063b route parity on canonical + 3 larger curves.
    curves = [
        {"name": "canonical_p19_r13", "p": 19, "A": 0, "B": 2, "P": (4, 3), "r": 13, "t": 7},
        {"name": "larger_p37_r31", "p": 37, "A": 5, "B": 11, "P": (0, 14), "r": 31, "t": 12},
        {"name": "larger_p67_r73", "p": 67, "A": 0, "B": 2, "P": (2, 12), "r": 73, "t": 3},
        {"name": "larger_p313_r349", "p": 313, "A": 0, "B": 10, "P": (1, 18), "r": 349, "t": 17},
    ]
    route_rows = [route_parity(c) for c in curves]

    out = {
        "gate": "s4-formal-fseries-support",
        "status": "Verified finite Fseries tensor-doubling table parity and support reduction on elliptic frame; exact 4db063b route parity on 4 curves; no Lp/100x/256-bit claim",
        "operation_model": "exact F_p/F_p2 arithmetic; Fdouble tensor-doubling with T,Y marks checked against direct enumeration; terminal nonnegative support counts from Section 4 W_j ladder; route D/dD/K/B/plane/t_hat parity vs 4db063b; no asymptotic extrapolation",
        "fseries_tests": fseries,
        "terminal_support": terminal,
        "route_parity": route_rows,
        "limits": [
            "finite curves/tests only",
            "Fseries prototype checks complete vector tables on elliptic frame balls with m=2 and small cutoffs (H=20,40); it does not instantiate the full 81-coordinate plane box sum with all Section 4.2 quadratic marks",
            "terminal support counts show < r^2 only for r >= 283 in the tested W_j ladder; no sub-r^2 plane-sum algorithm is claimed",
            "no Lp[1/2,O(1)], 100x, or 256-bit claim",
        ],
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "wall_seconds": time.perf_counter() - started,
        "input_sha256": {
            "artifacts/prime-field-formal-source/formal.tex": hashlib.sha256((ROOT/"artifacts/prime-field-formal-source/formal.tex").read_bytes()).hexdigest(),
            "artifacts/prime-field-formal-source/check_formal.py": hashlib.sha256((ROOT/"artifacts/prime-field-formal-source/check_formal.py").read_bytes()).hexdigest(),
            "scripts/s3_b_full_route.py": hashlib.sha256((ROOT/"scripts/s3_b_full_route.py").read_bytes()).hexdigest(),
            "src/box_residue.py": hashlib.sha256((ROOT/"src/box_residue.py").read_bytes()).hexdigest(),
            "prototypes/formal_interval_recursion.py": hashlib.sha256((ROOT/"prototypes/formal_interval_recursion.py").read_bytes()).hexdigest(),
        },
    }
    assert all(x["support_keys"] < x["direct_ball_points"] for x in fseries)
    assert all(x["route_ok"] and x["route_eq_ok"] and x["D_dD_formal_vs_4db"]
               and x["K_exact_independent"] and x["B_orthogonal"] and x["plane_or_witness"]
               and x["t_hat_matches_t"] and not x["negative_nonisotropic_ok"]
               and not x["negative_mu_ok"] for x in route_rows)
    assert any(x["terminal_nonnegative_points"] < x["r_squared"] for x in terminal)
    pth = ROOT / "reports" / "s4-formal-fseries-support.json"
    pth.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"status": out["status"], "fseries_n": len(fseries),
                      "route_n": len(route_rows), "peak_rss_kib": out["peak_rss_kib"],
                      "wall_seconds": out["wall_seconds"]}, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
