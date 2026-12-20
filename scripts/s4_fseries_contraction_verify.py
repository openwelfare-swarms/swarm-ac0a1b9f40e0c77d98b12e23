#!/usr/bin/env python3
"""Independent audit of c2ca4d2 Fseries plane-sum contraction.

Usage:
    python scripts/s4_fseries_contraction_verify.py /path/to/c2ca4d2/archive

The candidate archive is a fresh ``git archive`` of c2ca4d2 (or an equivalent
checkout).  This probe does not edit it; it imports the candidate prototype
and independently checks:
  * H=40 vs H=56 ball/support-key counts and key multiplicities;
  * exact contracted-vs-direct c/gcomp/g1 sums on four curves;
  * whether label values are constant on support-key collisions;
  * whether the support-key representatives alone reproduce direct sums;
  * exact 4db063b route parity/negative controls on all four curves
    (including the two omitted from the candidate JSON);
  * hidden setup work: norm_W p^2 square-map construction and direct r^2
    route-comparator label scans.
"""
from __future__ import annotations

import hashlib
import json
import math
import sys
import time
from collections import Counter
from itertools import product
from pathlib import Path

CAND = Path(sys.argv[1]).resolve()
ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [
    str(CAND / "prototypes"),
    str(CAND / "scripts"),
    str(CAND / "artifacts" / "prime-field-formal-source"),
    str(CAND / "src"),
]

import formal_fseries_plane_contraction as pc
import geom_e2e_prototype as base
import geom_e2e_full as full
import formal_theta_interval_engine as old
import s3_b_full_route as route


def ball_key_stats(H: int) -> dict:
    pts = pc.ball_points(H)
    groups: dict[tuple[int, int], list[tuple[int, int]]] = {}
    for h, j in pts:
        key = (4 * (h * h + j * j), 2 * (h + j))
        groups.setdefault(key, []).append((h, j))
    mult = Counter(len(v) for v in groups.values())
    return {
        "H": H,
        "ball_points": len(pts),
        "support_keys": len(groups),
        "multiplicity_histogram": dict(sorted(mult.items())),
        "duplicate_groups": [
            {"key": list(k), "points": [list(p) for p in v]}
            for k, v in sorted(groups.items())
            if len(v) > 1
        ][:8],
    }


def get_specs(p, A, B, P, Q, r):
    F, y, C, dC, hs, vmod, wmod, q, cols, ex = old._plane_label_setup(
        p, A, B, P, Q, r
    )
    labels = list(product(range(3), repeat=4))
    Bm = [[int(x) % 3 for x in col] for col in cols]

    def solve_Bt(target):
        for lab in labels:
            u = tuple(
                sum(Bm[j][i] * lab[i] for i in range(4)) % 3 for j in range(4)
            )
            if u == target:
                return lab
        raise ValueError("B mod 3 not invertible")

    k0 = solve_Bt((1, 1, 1, 1))
    kz = solve_Bt((0, 1, 1, 1))
    k1 = solve_Bt((1, 2, 1, 2))
    dd0 = next(dd for dd in range(4) if cols[0][dd] % p != 0)
    u1 = [sum(Bm[j][i] * k1[i] for i in range(4)) % 3 for j in range(4)]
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
    alpha_den = (cols[0][dd0] % p, 0)
    beta_den = (prod1 * S[idxS] % p, 0)
    return F, y, C, dC, hs, vmod, wmod, specs, alpha_den, beta_den


def label_func(F, y, C, dC, hs, vmod, wmod, r, p, spec):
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

    return f


def counted_all(fn):
    """Count F2 ops, norm_W calls, route._ev calls and _eval_one_label calls."""
    counts = {k: 0 for k in ("mul", "add", "sub", "inv", "scale")}
    orig = {k: getattr(base.F2, k) for k in counts}
    nw_calls = []
    orig_nw = base.norm_W
    ev_calls = []
    orig_ev = route._ev
    eval_one_calls = []
    orig_eval_one = route._eval_one_label

    for k, o in orig.items():
        def wrap(self, *a, _k=k, _o=o):
            counts[_k] += 1
            return _o(self, *a)

        setattr(base.F2, k, wrap)

    def wrap_nw(F, A, B, Z):
        nw_calls.append(
            {"p": F.p, "sq_prebuilt": getattr(F, "sq", None) is not None}
        )
        return orig_nw(F, A, B, Z)

    def wrap_ev(F, p, Cv, co):
        ev_calls.append(1)
        return orig_ev(F, p, Cv, co)

    def wrap_eval_one(F, p, y, hs, C, dC, vmod, wmod, r, lab, dd=None):
        eval_one_calls.append(r * r)
        return orig_eval_one(F, p, y, hs, C, dC, vmod, wmod, r, lab, dd)

    base.norm_W = wrap_nw
    route._ev = wrap_ev
    route._eval_one_label = wrap_eval_one
    try:
        res = fn()
    finally:
        for k, o in orig.items():
            setattr(base.F2, k, o)
        base.norm_W = orig_nw
        route._ev = orig_ev
        route._eval_one_label = orig_eval_one
    return res, {
        "f2": counts,
        "f2_total": sum(counts.values()),
        "norm_w": nw_calls,
        "ev_calls": len(ev_calls),
        "eval_one_label_r2_points": eval_one_calls,
    }


def main() -> int:
    started = time.perf_counter()
    curves = [
        {"name": "canonical_p19_r13", "p": 19, "A": 0, "B": 2, "P": (4, 3), "r": 13, "t": 7},
        {"name": "larger_p313_r349", "p": 313, "A": 0, "B": 10, "P": (1, 18), "r": 349, "t": 17},
        {"name": "larger_p37_r31", "p": 37, "A": 5, "B": 11, "P": (0, 14), "r": 31, "t": 12},
        {"name": "larger_p67_r73", "p": 67, "A": 0, "B": 2, "P": (2, 12), "r": 73, "t": 3},
    ]
    H = 40
    candidate_report_path = (
        CAND / "reports" / "s4-formal-fseries-plane-sum-contraction.json"
    )
    candidate_report = (
        json.loads(candidate_report_path.read_text())
        if candidate_report_path.exists()
        else None
    )

    stats = {"H40": ball_key_stats(40), "H56": ball_key_stats(56)}
    rows = []
    for curve in curves:
        p, A, B, P, r, t = (
            curve[k] for k in ("p", "A", "B", "P", "r", "t")
        )
        Q = full._ec_mul_fp(p, A, t, P)
        F, y, C, dC, hs, vmod, wmod, specs, alpha_den, beta_den = get_specs(
            p, A, B, P, Q, r
        )

        # 1. Contraction exactness and eval counts per label.
        label_rows = []
        contracted_vals = {}

        for label_name, spec in zip(("c", "gcomp", "g1"), specs):
            (got, direct, st), ctr = counted_all(
                lambda spec=spec: pc.contract_label_sum_ball(
                    p, A, B, P, Q, r, spec, H
                )
            )
            label_rows.append(
                {
                    "label": label_name,
                    "exact_equal": got == direct,
                    "value_nonzero": got != F.zero(),
                    "ball_points": st["ball_points"],
                    "support_keys": st["support_keys"],
                    "sub_r2_work": st["sub_r2_work"],
                    "support_vs_r2": st["support_vs_r2"],
                    "f2_counts": ctr["f2"],
                    "f2_total": ctr["f2_total"],
                    "ev_calls": ctr["ev_calls"],
                    "f_eval_loop_visits": 2 * st["ball_points"],
                    "norm_w_calls": len(ctr["norm_w"]),
                    "norm_w_sq_prebuilt": any(
                        x["sq_prebuilt"] for x in ctr["norm_w"]
                    ),
                }
            )
            contracted_vals[label_name] = (got, direct)

        # 2. Key collision: are label values constant on each key?  And does
        # summing one representative per key equal the direct sum?
        rep_rows = []
        for label_name, spec in zip(("c", "gcomp", "g1"), specs):
            f = label_func(F, y, C, dC, hs, vmod, wmod, r, p, spec)
            groups: dict[tuple[int, int], list] = {}
            direct = F.zero()
            for h, j in pc.ball_points(H):
                val = f(h, j)
                direct = F.add(direct, val)
                key = (4 * (h * h + j * j), 2 * (h + j))
                groups.setdefault(key, []).append(val)
            nonconst = sum(1 for v in groups.values() if len(set(v)) > 1)
            rep = F.zero()
            for vals in groups.values():
                rep = F.add(rep, vals[0])
            rep_rows.append(
                {
                    "label": label_name,
                    "groups": len(groups),
                    "nonconstant_groups": nonconst,
                    "representative_sum_equals_direct": rep == direct,
                }
            )

        # 3. Negative control as implemented + H=56 shift counts.
        neg_rows = []
        for hh in (H, H + 16):
            got, direct, st = pc.contract_label_sum_ball(
                p, A, B, P, Q, r, specs[0], hh
            )
            neg_rows.append(
                {
                    "H": hh,
                    "support_keys": st["support_keys"],
                    "ball_points": st["ball_points"],
                    "exact_equal": got == direct,
                }
            )
        candidate_neg_detected = neg_rows[0]["support_keys"] != neg_rows[1]["support_keys"]

        # 4. Full route parity with explicit direct r^2 label calls counted.
        fr, rctr = counted_all(
            lambda: pc.full_route_check(
                {
                    "name": curve["name"],
                    "p": p,
                    "A": A,
                    "B": B,
                    "P": P,
                    "r": r,
                    "t": t,
                }
            )
        )
        fr.pop("specs", None)
        # Check whether the candidate route F2 total includes the slow
        # p^2-square-map norm_W call and whether fast_norm_w preserves output.
        slow_res, slow_ctr = counted_all(
            lambda: route._scalable_route(p, A, B, P, Q, r)
        )
        fast_res, fast_ctr = counted_all(
            lambda: route._scalable_route(
                p, A, B, P, Q, r, fast_norm_w=route.fast_norm_w
            )
        )
        rows.append(
            {
                "name": curve["name"],
                "p": p,
                "r": r,
                "t": t,
                "H": H,
                "labels": label_rows,
                "representative_rows": rep_rows,
                "negative_rows": neg_rows,
                "candidate_negative_detected": candidate_neg_detected,
                "route": fr,
                "route_eval_one_label_calls": len(rctr["eval_one_label_r2_points"]),
                "route_eval_one_label_r2_points": sum(rctr["eval_one_label_r2_points"]),
                "route_norm_w_calls": len(rctr["norm_w"]),
                "route_norm_w_sq_prebuilt": any(
                    x["sq_prebuilt"] for x in rctr["norm_w"]
                ),
                "full_route_check_all_f2_total": rctr["f2_total"],
                "route_fast_norm_w_f2_total": fast_ctr["f2_total"],
                "route_slow_direct_f2_total": slow_ctr["f2_total"],
                "route_fast_norm_w_same_D_dD_K_ok_t": all(
                    slow_res[k] == fast_res[k]
                    for k in ("ok", "eq_ok", "t_hat", "_D", "_dD", "_K")
                ),
                "alpha_exact_from_contraction": (
                    F.mul(contracted_vals["gcomp"][0], F.inv(alpha_den))
                    == F.mul(contracted_vals["gcomp"][1], F.inv(alpha_den))
                ),
                "beta_exact_from_contraction": (
                    F.mul(contracted_vals["g1"][0], F.inv(beta_den))
                    == F.mul(contracted_vals["g1"][1], F.inv(beta_den))
                ),
            }
        )

    def norm_w_f2_for_curve(p, A, B, P, r, t):
        Qh = full._ec_mul_fp(p, A, t, P)
        E = route._algebraic_e3_points_fast(p, A, B)
        U, V = next((U, V) for U in E for V in E if U[0] != V[0])
        _, ctr = counted_all(
            lambda: base.norm_W(base.make_F2(p), A, B, V)
        )
        return ctr["f2"]

    # Candidate main's setup accounting: 10 norm_W calls per curve (4 in
    # full_route_check, 5 in contraction+negative, 1 in main spec setup).
    norm_w_accounting = []
    for curve in curves:
        p, A, B, P, r, t = (
            curve[k] for k in ("p", "A", "B", "P", "r", "t")
        )
        nwf = norm_w_f2_for_curve(p, A, B, P, r, t)
        norm_w_accounting.append(
            {
                "p": p,
                "r": r,
                "p_squared_pair_iterations_per_norm_w_call": p * p,
                "norm_w_f2_per_call": nwf,
                "norm_w_f2_total_per_call": sum(nwf.values()),
                "candidate_main_norm_w_calls_per_curve": 10,
                "candidate_main_norm_w_pair_iterations_per_curve": 10 * p * p,
                "candidate_main_norm_w_f2_total_per_curve": 10 * sum(nwf.values()),
                "contraction_only_norm_w_calls_per_curve": 5,
                "contraction_only_norm_w_pair_iterations_per_curve": 5 * p * p,
                "candidate_main_includes_curve": curve["name"]
                in ("canonical_p19_r13", "larger_p313_r349"),
                "note": "compute_W builds F.sq over all p^2 pairs on every fresh F; norm_W is not cached/fast in the candidate pipeline",
            }
        )

    out = {
        "gate": "s4-fseries-contraction-verify",
        "audited_commit": "c2ca4d2e5259796c83978fd55f5903054740dbb7",
        "candidate_report_route_rows": (
            len(candidate_report.get("route_parity", [])) if candidate_report else None
        ),
        "candidate_report_contraction_rows": (
            len(candidate_report.get("contraction", [])) if candidate_report else None
        ),
        "ball_key_stats": stats,
        "curves": rows,
        "norm_w_accounting": norm_w_accounting,
        "findings": [
            "H=40 ball has 37 points and 21 (T,Y) support keys; 16 of 21 keys occur twice (5 keys once).",
            "c/gcomp/g1 are not constant on the 21 keys: representative-per-key evaluation fails direct equality for all sampled curves/labels.",
            "contract_label_sum_ball evaluates f twice per ball point (74 f loop visits, 296 _ev calls per label) and grouping is post-hoc; the 21 keys are not a 21-evaluation algorithm.",
            "candidate JSON route_parity has 2 rows; markdown/status claims 4. Independent full_route_check on p37/r31 and p67/r73 passes exact parity with F2 188,552 and 60,205.",
            "contraction-only work calls base.norm_W 5 times per curve (10 in whole candidate main), each building an F.sq p^2 square map; at p=313 this is 489,845 pair iterations in contraction alone, and its slow norm_W costs 100,110 F2 ops per call vs 2,000 F2 ops for the actual 37-point label loop (102,110 total).",
            "route parity full-plane label scans use route._eval_one_label 3 times per curve (r^2 each); D/dD/K/B/plane/t_hat parity is full-plane, not derived from the 37-point ball contraction.",
            "candidate route F2 totals include slow norm_W (p^2 square map): slow vs fast_norm_w is 27,702 vs 26,376 (p19), 188,552 vs 186,338 (p37), 60,205 vs 54,456 (p67), 283,078 vs 183,619 (p313), with exact D/dD/K/ok/t_hat unchanged.",
            "component negative_control_ball_shift_detected is only support-key cardinality 21 vs 25, not a value-mismatch test; route negatives negative_nonisotropic and negative_mu both fail as expected.",
        ],
        "limits": [
            "declared H=40 ball is not the full [0,r)^2 plane box (37 vs 169 at r=13; 37 vs 121,801 at r=349)",
            "no full 81-coordinate K_4 Fseries table is constructed",
            "no Lp[1/2,O(1)], 100x, or 256-bit claim",
        ],
        "peak_rss_kib": None,
        "wall_seconds": time.perf_counter() - started,
        "candidate_script_sha256": hashlib.sha256(
            (CAND / "prototypes" / "formal_fseries_plane_contraction.py").read_bytes()
        ).hexdigest(),
        "candidate_report_sha256": (
            hashlib.sha256(candidate_report_path.read_bytes()).hexdigest()
            if candidate_report_path.exists()
            else None
        ),
    }
    # Sanity assertions for the core audit.
    assert stats["H40"]["ball_points"] == 37
    assert stats["H40"]["support_keys"] == 21
    assert stats["H56"]["support_keys"] == 25
    assert all(
        l["exact_equal"] and l["value_nonzero"]
        for row in rows
        for l in row["labels"]
    )
    assert all(
        not r["representative_sum_equals_direct"]
        for row in rows[:2]
        for r in row["representative_rows"]
    )
    assert all(
        row["route"]["route_ok"]
        and row["route"]["route_eq_ok"]
        and row["route"]["c_route_vs_formal"]
        and row["route"]["D_dD_formal_vs_4db"]
        and row["route"]["K_exact_independent"]
        and row["route"]["B_orthogonal"]
        and row["route"]["plane_or_witness"]
        and row["route"]["t_hat_matches_t"]
        and not row["route"]["negative_nonisotropic_ok"]
        and not row["route"]["negative_mu_ok"]
        for row in rows
    )
    assert all(
        row["route_slow_direct_f2_total"] == row["route"]["route_f2_total"]
        and row["route_fast_norm_w_same_D_dD_K_ok_t"]
        for row in rows
    )
    out["peak_rss_kib"] = __import__("resource").getrusage(
        __import__("resource").RUSAGE_SELF
    ).ru_maxrss
    out_path = ROOT / "reports" / "s4-fseries-contraction-verify.json"
    out_path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(
        json.dumps(
            {
                "audited_commit": out["audited_commit"],
                "route_rows_reproduced": len(rows),
                "candidate_report_route_rows": out["candidate_report_route_rows"],
                "support_keys_H40": stats["H40"]["support_keys"],
                "wall_seconds": out["wall_seconds"],
                "peak_rss_kib": out["peak_rss_kib"],
            },
            indent=2,
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
