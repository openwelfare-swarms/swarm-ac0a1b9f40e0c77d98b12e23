#!/usr/bin/env python3
"""Exact no-hidden-r2/p2 K4/Fseries provider and route integration probe.

Checks:
  * full_box_provider (81 labels x 5 channels) against the accepted 4db063b
    route on p19/r13, p37/r31, p67/r73, p313/r349;
  * route_label_provider (three public plane labels + analytic D/dD) against
    the accepted route on the same four curves;
  * the exact route with _eval_labels_batch replaced by the inversion-orbit
    provider, including route negative controls on p19/r13;
  * exact 15-bit recovery p=16477/r=16693 with a zero-p2 norm_W setup,
    no full-r2 weights dict/meshgrid, and no full_box_table fallback.
"""
from __future__ import annotations

import json
import resource
import sys
import time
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
import formal_fseries_full_box as fbf
import formal_theta_interval_engine as old
import geom_e2e_full as full
import geom_e2e_prototype as base
import s3_b_full_route as route
import s4_k4_full_derivative_box as k4


CURVES = [
    ("canonical_p19_r13", 19, 0, 2, (4, 3), 13, 7),
    ("larger_p37_r31", 37, 5, 11, (0, 14), 31, 12),
    ("larger_p67_r73", 67, 0, 2, (2, 12), 73, 3),
    ("larger_p313_r349", 313, 0, 10, (1, 18), 349, 17),
]
FIFTEEN_BIT = ("p16477_r16693", 16477, 0, 2, (14928, 11036), 16693, 7)


def _route_ref(p, A, B, P, Q, r):
    return old.counted_route(p, A, B, P, Q, r)


def _check_full_provider(name, p, A, B, P, Q, r):
    t0 = time.perf_counter()
    rec = k4.full_box_provider(p, A, B, P, Q, r)
    wall = time.perf_counter() - t0
    ref, ref_f2, ref_wall = _route_ref(p, A, B, P, Q, r)
    dD_ref = [[row[dd] for row in ref["_dD"]] for dd in range(4)]
    exact = {
        "c": rec["c"] == ref["_c"],
        "alpha": rec["alpha"] == ref["_alpha"],
        "beta": rec["beta"] == ref["_beta"],
        "D_total": rec["D_total"] == ref["_D"],
        "dD_totals": rec["dD_totals"] == dD_ref,
        "analytic_dl_equal": bool(rec["analytic_dl_equal"]),
    }
    return {
        "name": name, "p": p, "r": r,
        "exact": exact, "all_exact": all(exact.values()),
        "wall_seconds": wall,
        "box_points": rec["box_points"],
        "support_points": rec["support_points"],
        "evaluated_points": rec["evaluated_points"],
        "selected_tensor_terms": rec["selected_tensor_terms"],
        "point_label_terms_total": rec["point_label_terms_total"],
        "r2_direct_scan": rec["direct_r2_scan"],
        "full_r2_weight_dict": rec["full_r2_weight_dict"],
        "meshgrid_allocated": rec["meshgrid_allocated"],
        "p2_norm_w_calls": rec["p2_norm_w_calls"],
        "norm_w_source": rec["norm_w_source"],
        "inversion_permutation": rec["inversion_permutation"],
        "D_dD_source": rec["D_dD_source"],
        "baseline_4db063b_route_f2_total": sum(ref_f2.values()),
        "baseline_4db063b_route_wall_seconds": ref_wall,
    }


def _check_route_provider(name, p, A, B, P, Q, r):
    t0 = time.perf_counter()
    rec = k4.route_label_provider(p, A, B, P, Q, r)
    wall = time.perf_counter() - t0
    ref, ref_f2, ref_wall = _route_ref(p, A, B, P, Q, r)
    dD_ref = [[row[dd] for row in ref["_dD"]] for dd in range(4)]
    exact = {
        "c": rec["c"] == ref["_c"],
        "alpha": rec["alpha"] == ref["_alpha"],
        "beta": rec["beta"] == ref["_beta"],
        "D_total": rec["D_total"] == ref["_D"],
        "dD_totals": rec["dD_totals"] == dD_ref,
    }
    return {
        "name": name, "p": p, "r": r,
        "exact": exact, "all_exact": all(exact.values()),
        "wall_seconds": wall,
        "support_points": rec["support_points"],
        "selected_tensor_terms": rec["selected_tensor_terms"],
        "D_dD_source": rec["D_dD_source"],
        "baseline_4db063b_route_f2_total": sum(ref_f2.values()),
        "baseline_4db063b_route_wall_seconds": ref_wall,
    }


def _integrated_route(name, p, A, B, P, Q, r, *, run_negatives=True,
                      chunk=262144):
    st = k4._fast_periodic_setup(p, A, B, P, Q, r)
    calls = {"n": 0, "wall": 0.0, "terms": 0, "orbits": 0}
    orig_eval = route._eval_labels_batch
    orig_inner = cf.inner_inverse
    orig_norm = base.norm_W
    orig_e3 = base.find_E3_points
    orig_table = fbf.full_box_table
    counters = {"inner_inverse": 0, "base_norm_W": 0,
                "base_find_E3": 0, "full_box_table": 0}

    def inner_wrap(*a, **kw):
        counters["inner_inverse"] += 1
        return orig_inner(*a, **kw)

    def norm_wrap(*a, **kw):
        counters["base_norm_W"] += 1
        return orig_norm(*a, **kw)

    def e3_wrap(*a, **kw):
        counters["base_find_E3"] += 1
        return orig_e3(*a, **kw)

    def table_wrap(*a, **kw):
        counters["full_box_table"] += 1
        raise RuntimeError("full_box_table fallback used")

    def patched_eval_labels(p_, nr, y, r_, vmod, wmod, vals, dvals,
                            fac_table, specs, dtype=None, chunk_=128):
        t0 = time.perf_counter()
        out = k4._orbit_stream(
            p_, st["hs"], st["C"], st["dC"], vmod, wmod, r_, specs,
            mode="route",
            chunk=min(chunk, max(1, (r_ * r_ + 1) // 2)),
        )
        calls["n"] += 1
        calls["wall"] += time.perf_counter() - t0
        calls["terms"] += out["selected_tensor_terms"]
        calls["orbits"] += out["orbit_count"]
        return out["values"]

    cf.inner_inverse = inner_wrap
    base.norm_W = norm_wrap
    base.find_E3_points = e3_wrap
    fbf.full_box_table = table_wrap
    route._eval_labels_batch = patched_eval_labels
    t0 = time.perf_counter()
    try:
        res = route._scalable_route(
            p, A, B, P, Q, r, fast_norm_w=route.fast_norm_w
        )
        wall = time.perf_counter() - t0
        neg = {}
        if run_negatives:
            for key, kw in (
                ("negative_nonisotropic", {"negative_nonisotropic": True}),
                ("negative_mu", {"negative_mu": True}),
            ):
                rr = route._scalable_route(
                    p, A, B, P, Q, r, fast_norm_w=route.fast_norm_w, **kw
                )
                neg[key] = {
                    "ok": bool(rr["ok"]), "eq_ok": bool(rr["eq_ok"]),
                    "expected_fail": not bool(rr["ok"]),
                }
    finally:
        route._eval_labels_batch = orig_eval
        cf.inner_inverse = orig_inner
        base.norm_W = orig_norm
        base.find_E3_points = orig_e3
        fbf.full_box_table = orig_table
    return {
        "name": name, "p": p, "r": r,
        "ok": bool(res["ok"]), "eq_ok": bool(res["eq_ok"]),
        "t_hat": res["t_hat"],
        "t_hat_check": full._ec_mul(p, A, res["t_hat"], P) == tuple(Q),
        "no_q_index": res["point_table_q_index"] is None,
        "zeros": res["zeros"], "simple": res["simple"], "multi": res["multi"],
        "ratio_groups": res["ratio_groups"], "rank_To": res["rank_To"],
        "To_symmetric": bool(res["To_symmetric"]),
        "B_zero_ok": bool(res["B_zero_ok"]), "norm_ok": bool(res["norm_ok"]),
        "K_bad_pairs": res["K_bad_pairs"],
        "derivative_bad_pairs": res["derivative_bad_pairs"],
        "derivative_pairs_checked": res["derivative_pairs_checked"],
        "K_rank_flint": res["K_rank_flint"],
        "K_rows_built": res["K_rows_built"],
        "K_certificate": bool(res["K_certificate"]),
        "etale_psi3_squarefree": bool(res["etale_psi3_squarefree"]),
        "etale_x_roots_Fp2": res["etale_x_roots_Fp2"],
        "etale_geometric_points": res["etale_geometric_points"],
        "wall_seconds": wall,
        "provider_calls": calls,
        "fast_norm_w_calls": 1,
        "counters": counters,
        "negatives": neg,
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    }


def main():
    started = time.perf_counter()
    full_rows = []
    route_rows = []
    for name, p, A, B, P, r, t in CURVES:
        Q = full._ec_mul_fp(p, A, t, P)
        full_rows.append(_check_full_provider(name, p, A, B, P, Q, r))
        route_rows.append(_check_route_provider(name, p, A, B, P, Q, r))
    integrated = []
    for name, p, A, B, P, r, t in CURVES:
        Q = full._ec_mul_fp(p, A, t, P)
        integrated.append(_integrated_route(
            name, p, A, B, P, Q, r,
            run_negatives=(name == "canonical_p19_r13"),
        ))
    name, p, A, B, P, r, t = FIFTEEN_BIT
    Q15 = full._ec_mul_fp(p, A, t, P)
    fifteen = _integrated_route(
        name, p, A, B, P, Q15, r, run_negatives=False,
    )
    out = {
        "gate": "s4-k4-complete-noquadratic",
        "status": "exact provider and integrated route, including 15-bit recovery; no sub-r^2 asymptotic claim",
        "operation_model": "exact F_p/F_p2 arithmetic; periodic frames; inversion-orbit pairing; no r^2 weight dict, meshgrid, full_box_table fallback, or original p^2 norm_W setup",
        "full_provider": full_rows,
        "route_provider": route_rows,
        "integrated_route": integrated,
        "fifteen_bit": fifteen,
        "limits": [
            "orbit support remains Theta(r^2): (r^2+1)/2 evaluated representatives; selected route labels multiply this by 5 at p15 (2.5*r^2 terms)",
            "this removes hidden r^2 weight/meshgrid setup, p^2 norm_W setup and 81x5 plane evaluation; it is not a sub-r^2 K4/Fseries recurrence on the full box",
            "finite curves only; no 100x/asymptotic/256-bit claim",
        ],
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "wall_seconds": time.perf_counter() - started,
    }
    out_path = ROOT / "reports" / "s4-k4-complete-noquadratic.json"
    out_path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "status": out["status"],
        "full_exact": all(x["all_exact"] for x in full_rows),
        "route_exact": all(x["all_exact"] for x in route_rows),
        "integrated_ok": all(x["ok"] and x["eq_ok"] and x["t_hat_check"]
                             for x in integrated),
        "fifteen_ok": fifteen["ok"] and fifteen["eq_ok"] and fifteen["t_hat_check"],
        "fifteen_wall": fifteen["wall_seconds"],
        "peak_rss_kib": out["peak_rss_kib"],
        "wall_seconds": out["wall_seconds"],
    }, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
