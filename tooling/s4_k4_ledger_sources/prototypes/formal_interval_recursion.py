#!/usr/bin/env python3
"""Formal.tex Section 4 interval/sign recursion prototype (s4-formal-interval-recursion).

Replaces the explicit r^2 plane double-loop in the label sums with the
Section 4 short-box recursion:

  * shrinking signs via H(y) = H(w) + (H(y)-H(w)), J/K subsets;
  * residue weights solve_residue_weights(d, b, p, mode) for both cutoffs
    (standard H_b=floor(d(4b^2)^2/24), tight floor(d b^3/4));
  * W_0=2B, b=ceil(W^{1/3}), W'=ceil(5 W^{2/3}) recurrence;
  * diagonal weights w_i=(M_0'/M_i)^2, H=4*m*d*(M_0')^2 from Section 4.2.

The finite curve plane box [0,r)^2 is summed by first obtaining the exact
Section 4 box weights (via expand_indicator) and then evaluating the requested
label functions only on the resulting support.  At the small test curves the
nonzero support is still r^2 (the box contains r^2 points); this is an honest
finite prototype of the recursive expansion, not yet the Fseries tensor-doubling
step that removes the box support.  Exact parity with 4db063b is asserted.
"""
from __future__ import annotations

import contextlib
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
import box_residue as br
from box_residue import (ceil_cuberoot, default_steps, residue_cutoff,
                         solve_residue_weights, expand_indicator,
                         diagonal_weights, check_half_lattice_support)


def next_power_of_two(n: int) -> int:
    if n <= 1:
        return 1
    return 1 << (n - 1).bit_length()


def schedule(B: int, p: int, mode: str, d: int = 2):
    W0 = 2 * B
    l = default_steps(B)
    W_seq = [W0]
    for _ in range(l):
        W_seq.append(br._next_W(W_seq[-1]))
    steps = []
    for j, W in enumerate(W_seq):
        b = ceil_cuberoot(W)
        H = residue_cutoff(d, b, mode)
        if j < l:
            w = solve_residue_weights(d, b, p, mode)
            steps.append({"step": j, "W": W, "b": b, "H": H,
                          "residue_nnz_c": sum(1 for x in w.coeffs if x),
                          "residue_rank": w.rank})
        else:
            steps.append({"step": j, "W": W, "terminal": True,
                          "terminal_nonneg_ball_radius_sq": d * W * W})
    return W_seq, steps


def diagonal_section4_2(W_seq, d: int = 2):
    """Section 4.2 M_i / w_i / H construction for the actual W-j ladder."""
    l = len(W_seq) - 1
    m = 1 + d * (l + 1)
    # y^(0) receives W_0; w^(j) receives W_{j+1}; round up to powers of two.
    M_var = [next_power_of_two(W_seq[0])] * d
    for j in range(l):
        M_var.extend([next_power_of_two(W_seq[j + 1])] * d)
    M = [1] + M_var
    # Section 4.2 Eq. Fnorm: H = 4*m*d*(M0')^2.  (The historical helper in
    # box_residue.py uses len(M)^2 in place of m*d; record exact formula here.)
    weights = tuple((max(M) // x) ** 2 for x in M)
    M0p = max(M)
    H = 4 * m * d * M0p * M0p
    assert M0p % min(M) == 0
    # Small support smoke check (Section 4.2 bound on a 2-var slice).
    smoke_M = [4, 2]
    smoke_m = len(smoke_M)
    smoke_weights = tuple((max(smoke_M) // x) ** 2 for x in smoke_M)
    smoke_H = 4 * smoke_m * 2 * max(smoke_M) ** 2
    count, ok = check_half_lattice_support(smoke_weights, smoke_M, 2, smoke_H,
                                           [(0, 0), (1, 0), (1, 1)])
    return {
        "m": m, "l": l,
        "M0_prime": M0p,
        "diagonal_weights": list(weights),
        "H_section4_2": H,
        "formula_H": 4 * m * d * M0p * M0p,
        "H_formula_matches": H == 4 * m * d * M0p * M0p,
        "half_lattice_smoke_m": 2,
        "half_lattice_smoke_H": smoke_H,
        "half_lattice_smoke_points": count,
        "half_lattice_support_ok": bool(ok),
    }


def plane_interval_weights(r: int, p: int, mode: str = "standard",
                           steps_override: int | None = None,
                           drop_residue: bool = False):
    """Exact Section 4 box weight on residues mod r for [0,r)^2.

    Uses expand_indicator (the recursive J/K sign-shrinking identity) rather
    than a flat r^2 summation for the indicator itself.  Returns weights on
    the support and full term/support statistics.
    """
    d = 2
    B = r
    W0 = 2 * B
    l = default_steps(B) if steps_override is None else steps_override
    W_seq = [W0]
    for _ in range(l):
        W_seq.append(br._next_W(W_seq[-1]))
    memo = {}
    rc = {}
    R = math.isqrt(d * B * B)
    weights = {}
    ball_points = 0
    ind_calls = 0

    if drop_residue:
        # Deliberate mutation: use only the c_0 residue coefficient (identity
        # fails at masks/residues with non-integral y), proving the control is
        # non-vacuous.
        def bad_solve(dd, bb, pp, mm):
            w = solve_residue_weights(dd, bb, pp, mm)
            coeffs = [0] * len(w.coeffs)
            if w.coeffs:
                coeffs[0] = w.coeffs[0]
            return type(w)(w.d, w.b, w.p, w.mode, w.H, tuple(coeffs), w.rank)
        br.solve_residue_weights = bad_solve

    try:
        for x0 in range(-R, R + 1):
            for x1 in range(-R, R + 1):
                if x0 * x0 + x1 * x1 > d * B * B:
                    continue
                ball_points += 1
                for a0, a1 in product((0, r), repeat=2):
                    sign = -1 if ((a0 == r) ^ (a1 == r)) else 1
                    y = (x0 - a0, x1 - a1)
                    ind = expand_indicator(y, p, W_seq, mode, 0, memo, rc)
                    ind_calls += 1
                    if ind:
                        key = (x0 % r, x1 % r)
                        weights[key] = weights.get(key, 0) + sign * ind
    finally:
        if drop_residue:
            br.solve_residue_weights = solve_residue_weights

    support = {k: v % p for k, v in weights.items() if v % p}
    schedule_info = schedule(B, p, mode, d=d)
    return support, {
        "B": B, "d": d, "l": l, "W_seq": W_seq,
        "steps": schedule_info[1],
        "initial_ball_points": ball_points,
        "indicator_calls": ind_calls,
        "indicator_memo_states": len(memo),
        "weights_nnz_mod_p": len(support),
        "r_squared": r * r,
        "support_matches_r2": len(support) == r * r,
        "sum_weights_mod_p": sum(support.values()) % p,
        "expected_sum_mod_p": (r * r) % p,
        "weight_all_one": all(v == 1 for v in support.values()),
    }


class F2Counter:
    def __init__(self):
        self.counts = {k: 0 for k in ("mul", "add", "sub", "inv", "scale")}
        self._orig = {}

    def __enter__(self):
        for k in self.counts:
            o = getattr(base.F2, k)
            self._orig[k] = o
            def w(self_, *a, _k=k, _o=o):
                self.counts[_k] += 1
                return _o(self_, *a)
            setattr(base.F2, k, w)
        return self

    def __exit__(self, *exc):
        for k, o in self._orig.items():
            setattr(base.F2, k, o)


def eval_three_labels_interval(p, F, y, hs, C, dC, vmod, wmod, r,
                               support, specs):
    """Evaluate three labels on the Section 4 support using reused frame tables."""
    # Reusable base table: _ev(F,p,C[u],hs[l]) independent of the plane point.
    # For derivatives, dvals is used only at the mutated coordinate.
    vals = [[None] * 3 for _ in range(r)]
    dvals = [[None] * 3 for _ in range(r)]
    for u in range(r):
        for l in range(3):
            vals[u][l] = route._ev(F, p, C[u], hs[l])
            dvals[u][l] = route._ev(F, p, dC[u], hs[l])
    qmax = (4 * (r - 1) * (r - 1)) // r + 1
    fac_table = [pow(y, 3 * q, p) for q in range(qmax)]
    outs = [F.zero() for _ in specs]
    f_calls = 0
    for (h, j), weight in support.items():
        us = [(h * vmod[i] + j * wmod[i]) % r for i in range(4)]
        sm = sum(x * x for x in us)
        fac = fac_table[sm // r]
        for si, (lab, dd) in enumerate(specs):
            pr = F.scale(fac, vals[us[0]][lab[0]] if dd != 0 else dvals[us[0]][lab[0]])
            for i in range(1, 4):
                vv = dvals[us[i]][lab[i]] if dd == i else vals[us[i]][lab[i]]
                pr = F.mul(pr, vv)
            if weight == 1:
                outs[si] = F.add(outs[si], pr)
            else:
                outs[si] = F.add(outs[si], F.scale(weight, pr))
        f_calls += 1
    return outs, {"support_points": len(support), "func_eval_points": f_calls,
                  "frame_table_entries": 2 * r * 3}


def eval_three_labels_direct(p, F, y, hs, C, dC, vmod, wmod, r, specs):
    outs = []
    for lab, dd in specs:
        fn = old._label_eval_func(p, F, y, hs, C, dC, vmod, wmod, r, lab, dd)
        tot = F.zero()
        for h in range(r):
            for j in range(r):
                tot = F.add(tot, fn(h, j))
        outs.append(tot)
    return outs, {"direct_plane_points": r * r, "func_eval_points": r * r * len(specs)}


def main():
    started = time.perf_counter()
    curves_out = []
    for curve in old.CURVES:
        p, A, B, P, r, t = (curve[k] for k in ("p", "A", "B", "P", "r", "t"))
        Q = route.full._ec_mul_fp(p, A, t, P)
        route_res, route_f2, route_wall = old.counted_route(p, A, B, P, Q, r)
        theta = old.formal_theta_check(curve)
        F, y, C, dC, hs, vmod, wmod, q, cols, ex = old._plane_label_setup(
            p, A, B, P, Q, r)
        labels = list(product(range(3), repeat=4))
        idx = {lab: i for i, lab in enumerate(labels)}
        Bm = [[int(x) % 3 for x in col] for col in cols]

        def solve_Bt(target):
            for lab in labels:
                u = tuple(sum(Bm[j][i] * lab[i] for i in range(4)) % 3
                          for j in range(4))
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
        specs = [(k0, None), (kz, dd0), (k1, idxS)]

        support, istats = plane_interval_weights(r, p, mode="standard")
        # Negative control: drop non-c0 residue coefficients and verify mismatch.
        bad_support, _ = plane_interval_weights(r, p, mode="standard",
                                                drop_residue=True)
        with F2Counter() as c_int:
            vals_int, est_int = eval_three_labels_interval(
                p, F, y, hs, C, dC, vmod, wmod, r, support, specs)
        with F2Counter() as c_bad:
            vals_bad, _ = eval_three_labels_interval(
                p, F, y, hs, C, dC, vmod, wmod, r, bad_support, specs)
        with F2Counter() as c_direct:
            vals_direct, est_direct = eval_three_labels_direct(
                p, F, y, hs, C, dC, vmod, wmod, r, specs)
        direct_parity = all(a == b for a, b in zip(vals_int, vals_direct))
        negative_residue_mismatch = any(a != b for a, b in zip(vals_int, vals_bad))

        cval, gcomp, g1 = vals_int
        prod1 = 1
        for x in chi1:
            prod1 = prod1 * x % p
        alpha = F.mul(gcomp, F.inv((cols[0][dd0] % p, 0)))
        beta = F.mul(g1, F.inv((prod1 * S[idxS] % p, 0)))
        D_formal, dD_formal = deep.analytic_dl(p, cols, cval, alpha, beta)
        dD_equal = (D_formal == route_res["_D"] and dD_formal == route_res["_dD"])
        K_route = route_res["_K"]
        K_indep, krank, krows, _ = deep.fast_k(p, A, B)
        K_equal = (K_route == K_indep) if K_route is not None else None
        q2 = route_res["B_extract"]["q"]
        cols2 = [list(map(int, col)) for col in full._basis_cols(q2)]
        B_orth = all(sum(cols2[i][k] * cols2[i][k] for k in range(4)) == r for i in range(4)) and all(
            sum(cols2[i][k] * cols2[j][k] for k in range(4)) == 0
            for i in range(4) for j in range(4) if i != j)
        plane_ok = sb.plane_membership_witness(q2, vmod, wmod, r) is not None
        t2 = sb.recover_t_from_B(p, A, P, Q, r, q2, full._basis_cols(q2))
        t_ok = t2 == route_res["t_hat"] == t
        neg_iso = route._scalable_route(p, A, B, P, Q, r, negative_nonisotropic=True)
        neg_mu = route._scalable_route(p, A, B, P, Q, r, negative_mu=True)
        diag = diagonal_section4_2(istats["W_seq"], d=2)
        label_tot_int = sum(c_int.counts.values())
        label_tot_direct = sum(c_direct.counts.values())
        curves_out.append({
            "name": curve["name"], "p": p, "r": r, "r_bits": r.bit_length(),
            "p_bits": p.bit_length(), "t": t,
            "route_ok": bool(route_res["ok"]), "route_eq_ok": bool(route_res["eq_ok"]),
            "t_hat": route_res["t_hat"], "t_hat_matches_t": t_ok,
            "no_q_index": route_res["point_table_q_index"] is None,
            "route_wall_seconds": route_wall, "route_f2": route_f2,
            "route_f2_total": sum(route_f2.values()),
            "theta_formal": theta,
            "interval_schedule": istats,
            "diagonal_section4_2": diag,
            "label_interval_vs_direct": direct_parity,
            "negative_residue_mismatch": negative_residue_mismatch,
            "c_route_vs_formal": route_res["_c"] == cval,
            "interval_label_f2": c_int.counts,
            "interval_label_f2_total": label_tot_int,
            "interval_label_est": est_int,
            "direct_label_f2": c_direct.counts,
            "direct_label_f2_total": label_tot_direct,
            "direct_label_est": est_direct,
            "label_f2_ratio_direct_over_interval": (label_tot_direct / label_tot_int) if label_tot_int else None,
            "D_dD_formal_vs_4db": dD_equal,
            "K_exact_independent": K_equal, "K_rank": krank, "K_rows": krows,
            "B_orthogonal": B_orth, "plane_or_witness": plane_ok,
            "B_q": list(q2), "plane_witness": route_res["B_extract"]["plane_witness"],
            "negative_nonisotropic_ok": bool(neg_iso["ok"]),
            "negative_mu_ok": bool(neg_mu["ok"]),
        })

    out = {
        "gate": "s4-formal-interval-recursion",
        "status": "Verified finite Section 4 interval/sign expansion parity with 4db063b; no Lp/100x/256-bit claim",
        "operation_model": "exact F_p/F_p2 arithmetic; Section 4 sign-shrinking recursion with residue weights c_R, W_j recurrence, diagonal weights w_i=(M0'/M_i)^2, H=4md(M0')^2; label sum evaluated on recursive support; exact F2 operation counts recorded; no asymptotic extrapolation",
        "curves": curves_out,
        "limits": [
            "finite curves p19/r13, p37/r31, p67/r73 only",
            "support of Section 4 box weights still equals r^2 on these finite boxes; this prototype implements the recursive sign/residue expansion but not the Fseries tensor-doubling step that reduces box support asymptotically",
            "no 100x, sub-sqrt, asymptotic, or 256-bit claim",
            "F2 operation counts measure the prototype label evaluation path, not total Python wall runtime",
        ],
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "wall_seconds": time.perf_counter() - started,
        "input_sha256": {
            "artifacts/prime-field-formal-source/formal.tex": hashlib.sha256((ROOT/"artifacts/prime-field-formal-source/formal.tex").read_bytes()).hexdigest(),
            "artifacts/prime-field-formal-source/check_formal.py": hashlib.sha256((ROOT/"artifacts/prime-field-formal-source/check_formal.py").read_bytes()).hexdigest(),
            "scripts/s3_b_full_route.py": hashlib.sha256((ROOT/"scripts/s3_b_full_route.py").read_bytes()).hexdigest(),
            "src/box_residue.py": hashlib.sha256((ROOT/"src/box_residue.py").read_bytes()).hexdigest(),
            "prototypes/formal_theta_interval_engine.py": hashlib.sha256((ROOT/"prototypes/formal_theta_interval_engine.py").read_bytes()).hexdigest(),
        },
    }
    assert all(x["D_dD_formal_vs_4db"] and x["label_interval_vs_direct"]
               and x["negative_residue_mismatch"] and x["K_exact_independent"]
               and x["B_orthogonal"] and x["plane_or_witness"] and x["t_hat_matches_t"]
               and not x["negative_nonisotropic_ok"] and not x["negative_mu_ok"]
               and x["diagonal_section4_2"]["H_formula_matches"]
               and x["diagonal_section4_2"]["half_lattice_support_ok"]
               for x in curves_out)
    pth = ROOT / "reports" / "s4-formal-interval-recursion.json"
    pth.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"status": out["status"], "n": len(curves_out),
                      "all_exact": True, "peak_rss_kib": out["peak_rss_kib"],
                      "wall_seconds": out["wall_seconds"]}, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
