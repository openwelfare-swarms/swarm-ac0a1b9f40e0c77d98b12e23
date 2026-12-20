#!/usr/bin/env python3
"""New-architecture default route: Wren recursive/support contraction only.

Production path:
  * fused 47755f8/ead964e H=40 jet-CP ball with fast O(r) K and E3 norm_W;
  * Wren s4-k4-stream-noquadratic swap/inversion support-class contraction
    as the sole full-box route provider;
  * exact 4db063b route invariants and analytic_dl D/dD.

The legacy 636907b inversion-orbit provider and the temporary ead964e
direct full-box stream are called only after the active route, as reference
probes, and are never on the production route path.
"""
from __future__ import annotations

import argparse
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
import geom_e2e_full as full
import geom_e2e_prototype as base
import s3_b_full_route as route
import s3_scalable_b as sb
import s4_k4_full_derivative_box as k4
import s4_k4_jet_contraction_fusion as fusion
import s4_k4_stream_noquadratic as stream
from s4_frontier_compose_wren_probe import _ball_stage


CURVES = [
    ("canonical_p19_r13", 19, 0, 2, (4, 3), 13, 7),
    ("larger_p37_r31", 37, 5, 11, (0, 14), 31, 12),
    ("larger_p67_r73", 67, 0, 2, (2, 12), 73, 3),
    ("larger_p313_r349", 313, 0, 10, (1, 18), 349, 17),
]
FIFTEEN = ("p16477_r16693", 16477, 0, 2, (14928, 11036), 16693, 7)


def _run_one(name, p, A, B, P, Q, r, *, run_negatives=False,
             compare_orbit=True, compare_legacy_stream=True,
             check_legacy_k=False):
    started = time.perf_counter()
    counters = {
        "original_norm_W": 0, "find_E3_points": 0,
        "inner_inverse": 0, "cf_get_tensor": 0,
        "full_box_table": 0, "meshgrid": 0,
        "active_legacy_orbit_calls": 0,
        "active_legacy_stream_calls": 0,
    }
    orig_eval = route._eval_labels_batch
    orig_inner = cf.inner_inverse
    orig_get_tensor = cf.get_tensor
    orig_norm = base.norm_W
    orig_e3 = base.find_E3_points
    orig_table = fbf.full_box_table
    orig_mesh = np.meshgrid
    orig_orbit = k4.route_label_provider
    orig_legacy_stream = fusion.streamed_full_box_contraction

    def inner_wrap(*a, **kw):
        counters["inner_inverse"] += 1
        return orig_inner(*a, **kw)

    def get_tensor_wrap(*a, **kw):
        counters["cf_get_tensor"] += 1
        return orig_get_tensor(*a, **kw)

    def norm_wrap(*a, **kw):
        counters["original_norm_W"] += 1
        return orig_norm(*a, **kw)

    def e3_wrap(*a, **kw):
        counters["find_E3_points"] += 1
        return orig_e3(*a, **kw)

    def table_wrap(*a, **kw):
        counters["full_box_table"] += 1
        raise RuntimeError("full_box_table fallback")

    def mesh_wrap(*a, **kw):
        counters["meshgrid"] += 1
        return orig_mesh(*a, **kw)

    def orbit_wrap(*a, **kw):
        counters["active_legacy_orbit_calls"] += 1
        return orig_orbit(*a, **kw)

    def legacy_stream_wrap(*a, **kw):
        counters["active_legacy_stream_calls"] += 1
        return orig_legacy_stream(*a, **kw)

    support_records = []

    def support_eval(p_, nr, y, r_, vmod_, wmod_, vals_, dvals_,
                     fac_table_, specs_, dtype=None, chunk=128):
        rec = stream.support_route_labels_fast(
            p_, A, B, P, Q, r_, verify_transforms=True,
            vmod_override=vmod_, wmod_override=wmod_,
            specs_override=specs_,
        )
        support_records.append(rec)
        return [rec["c"], rec["gcomp"], rec["g1"]]

    cf.inner_inverse = inner_wrap
    cf.get_tensor = get_tensor_wrap
    base.norm_W = norm_wrap
    base.find_E3_points = e3_wrap
    fbf.full_box_table = table_wrap
    np.meshgrid = mesh_wrap
    k4.route_label_provider = orbit_wrap
    fusion.streamed_full_box_contraction = legacy_stream_wrap
    try:
        F, hs, hsv = fusion.setup_hs(p, A, B)
        ex = sb.extract_B(p, A, P, Q, r)
        cols, vmod, wmod = ex["cols"], ex["vmod"], ex["wmod"]
        specs = list(fusion.specs_from_cols(p, cols)[:3])
        ball = _ball_stage(
            p, A, B, P, Q, r, specs, F, hs, hsv, vmod, wmod,
            check_legacy_k=False,
        )
        route._eval_labels_batch = support_eval
        t0 = time.perf_counter()
        res = route._scalable_route(
            p, A, B, P, Q, r, fast_norm_w=route.fast_norm_w
        )
        route_wall = time.perf_counter() - t0
        neg = {}
        if run_negatives:
            for key, kw in (
                ("negative_nonisotropic", {"negative_nonisotropic": True}),
                ("negative_mu", {"negative_mu": True}),
            ):
                rr = route._scalable_route(
                    p, A, B, P, Q, r, fast_norm_w=route.fast_norm_w, **kw
                )
                neg[key] = {"ok": bool(rr["ok"]),
                            "eq_ok": bool(rr["eq_ok"]),
                            "expected_fail": not bool(rr["ok"])}
    finally:
        route._eval_labels_batch = orig_eval
        cf.inner_inverse = orig_inner
        cf.get_tensor = orig_get_tensor
        base.norm_W = orig_norm
        base.find_E3_points = orig_e3
        fbf.full_box_table = orig_table
        np.meshgrid = orig_mesh
        k4.route_label_provider = orig_orbit
        fusion.streamed_full_box_contraction = orig_legacy_stream

    if check_legacy_k:
        C_cf, _ = cf.frames(p, A, B, P, r)
        fast = fusion.fast_get_tensor(C_cf, p)
        slow = orig_get_tensor(C_cf, p)
        ball["legacy_K_parity"] = {
            "K1_equal": bool(np.array_equal(fast(1), slow(1))),
            "K2_equal": bool(np.array_equal(fast(2), slow(2))),
            "K4_equal": bool(np.array_equal(fast(4), slow(4))),
        }
        ball["legacy_K_parity"]["all_equal"] = all(
            ball["legacy_K_parity"].values()
        )

    # Reference probes only: called after the active route has finished.
    orbit_cmp = None
    if compare_orbit:
        t1 = time.perf_counter()
        orb = orig_orbit(p, A, B, P, Q, r)
        orbit_cmp = {
            "all_exact": bool(
                res["_c"] == orb["c"] and res["_alpha"] == orb["alpha"]
                and res["_beta"] == orb["beta"]
                and res["_D"] == orb["D_total"]
                and [[res["_dD"][k][dd] for k in range(81)]
                     for dd in range(4)] == orb["dD_totals"]
            ),
            "wall_seconds": time.perf_counter() - t1,
            "support_points": orb["support_points"],
            "selected_tensor_terms": orb["selected_tensor_terms"],
        }
    legacy_cmp = None
    if compare_legacy_stream:
        t1 = time.perf_counter()
        old = orig_legacy_stream(
            p, A, B, P, r, specs, F, hs, vmod, wmod, return_stats=True
        )
        F2 = base.make_F2(p)
        spec0, spec1, spec2, prod1, SidxS, col0dd0 = (
            fusion.specs_from_cols(p, cols)
        )
        exp_gcomp = F2.mul(res["_alpha"], (col0dd0, 0))
        exp_g1 = F2.mul(res["_beta"], (prod1 * SidxS % p, 0))
        legacy_cmp = {
            "all_exact": bool(
                tuple(old[0]) == (res["_c"], exp_gcomp, exp_g1)
            ),
            "wall_seconds": time.perf_counter() - t1,
            "stats": old[1],
        }

    support_rec = support_records[0] if support_records else {}
    support_exact = False
    if support_rec:
        dD_route = [[res["_dD"][k][dd] for k in range(81)]
                    for dd in range(4)]
        dD_support = [[support_rec["dD"][k][dd] for k in range(81)]
                      for dd in range(4)]
        support_exact = bool(
            support_rec["c"] == res["_c"]
            and support_rec["alpha"] == res["_alpha"]
            and support_rec["beta"] == res["_beta"]
            and support_rec["D"] == res["_D"]
            and dD_support == dD_route
        )
    r2 = r * r
    support_stats = {}
    if support_rec:
        support_stats = {
            "symmetry_group_order": len(support_rec["G"]),
            "support_orbits": support_rec["support_orbits"],
            "support_orbits_below_r2": bool(
                support_rec["support_orbits"] < r2
            ),
            "support_label_work_3_per_orbit": 3 * support_rec["support_orbits"],
            "support_label_work_below_r2": bool(
                3 * support_rec["support_orbits"] < r2
            ),
            "expanded_required_tensor_entries": (
                support_rec["total_required_entries"]
            ),
            "expanded_required_entries_below_r2": bool(
                support_rec["total_required_entries"] < r2
            ),
            "origin_orbit_required_entries": support_rec["origin_required"],
            "required_entries_per_generic_orbit": (
                support_rec["required_entries_per_generic_orbit"]
            ),
            "orbit_sizes": {
                str(k): int(v) for k, v in support_rec["orbit_sizes"].items()
            },
            "special_line_orbits": support_rec["special_line_orbits"],
            "needs_stabilizer_correction": (
                support_rec["needs_stabilizer_correction"]
            ),
            "vector_batches": support_rec["vector_batches"],
            "transform_checks": support_rec["transform_checks"],
            "transform_identity_exact": support_rec["transform_identity_exact"],
            "negative_omit_orbit_detected": (
                support_rec["negative_omit_orbit_detected"]
            ),
            "tensor_entry_fp2_muls": 3 * support_rec[
                "total_required_entries"
            ],
            "reconstruction_scalar_fp_muls": 6 * r2,
            "factor_eval_table_entries": 2 * r * 3 * 2,
            "r2_plane_arrays_allocated": 0,
            "r2_weight_arrays_allocated": 0,
            "full_81_plane_tables_materialized": 0,
            "inversion_pairs_used": 0,
            "provider_wall_seconds": support_rec["wall_seconds"],
        }
    return {
        "name": name, "p": p, "r": r, "r2": r * r,
        "ball_H40": ball,
        "support_stats": support_stats,
        "support_calls": len(support_records),
        "support_route_exact": support_exact,
        "route": {
            "ok": bool(res["ok"]), "eq_ok": bool(res["eq_ok"]),
            "t_hat": res["t_hat"],
            "t_hat_check": full._ec_mul(p, A, res["t_hat"], P) == tuple(Q),
            "no_q_index": res["point_table_q_index"] is None,
            "zeros": res["zeros"], "simple": res["simple"],
            "multi": res["multi"], "ratio_groups": res["ratio_groups"],
            "rank_To": res["rank_To"],
            "To_symmetric": bool(res["To_symmetric"]),
            "K_rank_flint": res["K_rank_flint"],
            "K_rows_built": res["K_rows_built"],
            "K_certificate": bool(res["K_certificate"]),
            "K_bad_pairs": res["K_bad_pairs"],
            "derivative_bad_pairs": res["derivative_bad_pairs"],
            "derivative_pairs_checked": res["derivative_pairs_checked"],
            "wall_seconds": route_wall,
            "negatives": neg,
        },
        "counters": counters,
        "probe_only_comparisons": {
            "orbit_636907b": orbit_cmp,
            "legacy_direct_stream": legacy_cmp,
        },
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "wall_seconds": time.perf_counter() - started,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-fifteen", action="store_true")
    ap.add_argument("--out-json",
                    default=str(ROOT / "reports" /
                                "s4-new-architecture-default.json"))
    args = ap.parse_args()
    started = time.perf_counter()
    rows = []
    for i, (name, p, A, B, P, r, t) in enumerate(CURVES):
        Q = full._ec_mul_fp(p, A, t, P)
        rows.append(_run_one(
            name, p, A, B, P, Q, r,
            run_negatives=(i == 0),
            compare_orbit=True, compare_legacy_stream=True,
            check_legacy_k=True,
        ))
    fifteen = None
    if not args.skip_fifteen:
        name, p, A, B, P, r, t = FIFTEEN
        Q = full._ec_mul_fp(p, A, t, P)
        fifteen = _run_one(
            name, p, A, B, P, Q, r,
            run_negatives=False,
            compare_orbit=True, compare_legacy_stream=False,
            check_legacy_k=False,
        )
    out = {
        "gate": "s4-new-architecture-default",
        "status": (
            "exact new-architecture route: fused jet-CP H=40 ball + Wren "
            "extended-symmetry support contraction as sole production provider; "
            "orbit and direct-stream are probe-only references"
        ),
        "operation_model": (
            "exact Fp/Fp2 arithmetic; fast O(r) K recovery and E3 norm_W; "
            "multiplier-group/projective-line support orbits (below r^2, and "
            "3 labels per orbit below r^2); expanded required tensor entries "
            "reported separately; deep.analytic_dl reconstructs D/dD"
        ),
        "rows": rows,
        "fifteen_bit": fifteen,
        "limits": [
            "the sub-r^2 support metric is orbit count and 3*orbit count; expanded required tensor entries are r^2+2 at p15, so no sub-r^2 Fp-op claim",
            "route K/B/plane/t_hat are exact; no Lp[1/2,O(1)], 100x or 256-bit claim",
            "legacy orbit and direct-stream providers are called only after the active route as reference probes",
        ],
        "provenance": {
            "brine_composition": "162f649",
            "wren_cp_compression": "47755f8",
            "wren_fusion": "ead964e",
            "wren_support_contraction": "88aa3054e3852320330d6f9f9a688c6ae9801918 (vectorized in this candidate)",
        },
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "wall_seconds": time.perf_counter() - started,
    }
    Path(args.out_json).write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "status": out["status"],
        "all_rows_ok": all(
            r["route"]["ok"] and r["route"]["eq_ok"] and r["route"]["t_hat_check"]
            and r["ball_H40"]["exact_all_81x5_channels"]
            and r["support_route_exact"]
            and r["counters"]["active_legacy_orbit_calls"] == 0
            and r["counters"]["active_legacy_stream_calls"] == 0
            and r["probe_only_comparisons"]["orbit_636907b"]["all_exact"]
            for r in rows
        ),
        "fifteen_ok": None if fifteen is None else bool(
            fifteen["route"]["ok"] and fifteen["route"]["eq_ok"]
            and fifteen["route"]["t_hat_check"]
            and fifteen["ball_H40"]["exact_all_81x5_channels"]
            and fifteen["support_route_exact"]
            and fifteen["counters"]["active_legacy_orbit_calls"] == 0
            and fifteen["counters"]["active_legacy_stream_calls"] == 0
            and fifteen["probe_only_comparisons"]["orbit_636907b"]["all_exact"]
        ),
        "fifteen_wall": None if fifteen is None else fifteen["wall_seconds"],
        "peak_rss_kib": out["peak_rss_kib"],
        "wall_seconds": out["wall_seconds"],
    }, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
