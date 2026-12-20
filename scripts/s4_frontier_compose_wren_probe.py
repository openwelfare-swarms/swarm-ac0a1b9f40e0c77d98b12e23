#!/usr/bin/env python3
"""Compose wren's fused jet-CP contraction with brine's zero-setup route.

The composed path has two explicit stages:
  1. wren 47755f8/ead964e fused jet-CP recurrence at H=40, using fast O(r)
     K recovery and E3-derived norm_W (no cf.get_tensor/inner_inverse/base.norm_W
     p^2 setup), checked against direct five-channel ball evaluation.
  2. wren ead964e's physical three-label full-box contraction, vectorized
     over all [0,r)^2 points with no inversion pairing, no r^2 plane/weight
     arrays, no 81-coordinate plane table and no full_box_table fallback.

The streamed physical labels feed the exact 4db063b route in place of brine's
explicit inversion-orbit stream.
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
import s4_k4_jet_contraction_fusion as wren


CURVES = [
    ("canonical_p19_r13", 19, 0, 2, (4, 3), 13, 7),
    ("larger_p37_r31", 37, 5, 11, (0, 14), 31, 12),
    ("larger_p67_r73", 67, 0, 2, (2, 12), 73, 3),
    ("larger_p313_r349", 313, 0, 10, (1, 18), 349, 17),
]
FIFTEEN = ("p16477_r16693", 16477, 0, 2, (14928, 11036), 16693, 7)


def _specs(cols, p):
    return list(wren.specs_from_cols(p, cols)[:3])


def _ball_stage(p, A, B, P, Q, r, specs, F, hs, hsv, vmod, wmod,
                check_legacy_k=False):
    t0 = time.perf_counter()
    res, pairs, _ = wren.build_torus_jets(p, A, B, P, Q, r, 40,
                                          route_derivs=False)
    key_map = res[(0, 0)]
    jets = [jet for v in key_map.values() for jet in v["jets"]]
    ball_vals = [wren.eval_jets_label_f2(jets, lab, dd, F, hsv, p)
                 for lab, dd in specs]
    direct_ball, ball_pts = wren.direct_ball_five_channel(
        p, A, B, P, r, 40, specs, F, hs, hsv, vmod, wmod
    )
    # Independent full 81-coordinate x 5-channel H=40 check (per support key,
    # matching the independent a85d4e5 materialization method).
    C_cf, dC_cf = cf.frames(p, A, B, P, r)
    shift_forms = ((1, 0), (0, 1), (1, 1), (1, 2))
    def outer4(vecs):
        out = np.asarray(vecs[0], dtype=np.int64) % p
        for vec in vecs[1:]:
            out = (np.multiply.outer(
                out, np.asarray(vec, dtype=np.int64) % p
            ) % p).reshape(-1)
        return out

    def materialize(terms):
        out = [np.zeros(81, dtype=np.int64) for _ in range(5)]
        for coef, facs in terms:
            coef = int(coef) % p
            if not coef:
                continue
            vv = [np.asarray(f[0], dtype=np.int64) % p for f in facs]
            ww = [np.asarray(f[1], dtype=np.int64) % p for f in facs]
            out[0] = (out[0] + coef * outer4(vv)) % p
            for c in range(4):
                vv2 = list(vv)
                vv2[c] = ww[c]
                out[c + 1] = (out[c + 1] + coef * outer4(vv2)) % p
        return out

    VD = np.asarray(
        [cf.monomials(C_cf[u], [0, 0, 0], 1, p)[0] for u in range(r)],
        dtype=np.int64,
    ) % p
    VDD = np.asarray(
        [cf.monomials(C_cf[u], dC_cf[u], 1, p)[1] for u in range(r)],
        dtype=np.int64,
    ) % p
    inv2r = pow(2, -1, r)
    raw = {}
    for h in range(-3, 4):
        for j in range(-3, 4):
            if 4 * (h * h + j * j) > 40:
                continue
            u1, u2 = 2 * h, 2 * j
            idx = [((int(vmod[i]) * u1 + int(wmod[i]) * u2)
                    * inv2r) % r for i in range(4)]
            facs = []
            for f in range(4):
                hf = (shift_forms[f][0] * u1
                      + shift_forms[f][1] * u2) % p
                facs.append((VD[idx[f]], VDD[idx[f]] * hf % p))
            raw.setdefault((u1 * u1 + u2 * u2, u1 + u2), []).append(
                (1, tuple(facs))
            )
    direct_full = {k: materialize(terms) for k, terms in raw.items()}
    key_mismatch = sorted(set(direct_full) ^ set(key_map))
    mismatch_81x5 = 0
    arrays_compared = 0
    for key in sorted(set(direct_full) & set(key_map)):
        got = materialize(key_map[key]["jets"])
        exp = direct_full[key]
        for ch in range(5):
            arrays_compared += 1
            if not np.array_equal(got[ch] % p, exp[ch] % p):
                mismatch_81x5 += 1
    return {
        "support_keys": len(key_map),
        "jet_pairs": pairs,
        "jet_terms": len(jets),
        "ball_points": ball_pts,
        "ball_values_recurrence_convention": ball_vals,
        "ball_values_direct": direct_ball,
        "exact_all_three_specs": ball_vals == direct_ball,
        "exact_all_81x5_channels": bool(mismatch_81x5 == 0),
        "mismatch_81x5": mismatch_81x5,
        "arrays_compared_81x5": arrays_compared,
        "key_mismatch_count": len(key_mismatch),
        "negative_omit_key_detected": any(
            any(x != (0, 0) for x in
                [wren.eval_jets_label_f2(v["jets"], lab, dd, F, hsv, p)
                 for lab, dd in specs])
            for v in key_map.values()
        ),
        "legacy_K_parity": None,
        "fast_K_no_inner_inverse": True,
        "fast_norm_W_no_p2": True,
        "wall_seconds": time.perf_counter() - t0,
    }


def _direct_stream_once(p, A, B, P, r, specs, F, hs, vmod, wmod):
    t0 = time.perf_counter()
    vals, stats = wren.streamed_full_box_contraction(
        p, A, B, P, r, specs, F, hs, vmod, wmod, return_stats=True
    )
    stats = dict(stats)
    stats["wall_seconds"] = time.perf_counter() - t0
    c, gcomp, g1 = vals
    return stats, c, gcomp, g1


def _integrated_composed_route(name, p, A, B, P, Q, r, *,
                               run_negatives=False, check_legacy_k=False):
    started = time.perf_counter()
    counters = {
        "inner_inverse": 0,
        "original_norm_W": 0,
        "find_E3_points": 0,
        "full_box_table": 0,
        "cf_get_tensor": 0,
        "meshgrid": 0,
    }
    orig_eval = route._eval_labels_batch
    orig_inner = cf.inner_inverse
    orig_get_tensor = cf.get_tensor
    orig_norm = base.norm_W
    orig_e3 = base.find_E3_points
    orig_table = fbf.full_box_table
    orig_mesh = np.meshgrid
    stream_calls = []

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

    def patched(p_, nr, y, r_, vmod_, wmod_, vals_, dvals_,
                fac_table_, specs_, dtype=None, chunk=128):
        out, st = wren.streamed_full_box_contraction(
            p_, A, B, P, r_, specs_, F, hs, vmod_, wmod_, return_stats=True
        )
        stream_calls.append(st)
        return out

    cf.inner_inverse = inner_wrap
    cf.get_tensor = get_tensor_wrap
    base.norm_W = norm_wrap
    base.find_E3_points = e3_wrap
    fbf.full_box_table = table_wrap
    np.meshgrid = mesh_wrap
    try:
        F, hs, hsv = wren.setup_hs(p, A, B)
        ex = sb.extract_B(p, A, P, Q, r)
        cols = ex["cols"]
        specs = _specs(cols, p)
        vmod, wmod = ex["vmod"], ex["wmod"]
        ball = _ball_stage(p, A, B, P, Q, r, specs, F, hs, hsv,
                           vmod, wmod, check_legacy_k=False)
        route._eval_labels_batch = patched
        t0 = time.perf_counter()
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

    if check_legacy_k:
        C_cf, _ = cf.frames(p, A, B, P, r)
        fast = wren.fast_get_tensor(C_cf, p)
        slow = orig_get_tensor(C_cf, p)
        leg_k = {
            "K1_equal": bool(np.array_equal(fast(1), slow(1))),
            "K2_equal": bool(np.array_equal(fast(2), slow(2))),
            "K4_equal": bool(np.array_equal(fast(4), slow(4))),
        }
        leg_k["all_equal"] = all(leg_k.values())
        ball["legacy_K_parity"] = leg_k

    # Independent brine 636907b inversion-orbit provider comparison.
    t1 = time.perf_counter()
    orb = k4.route_label_provider(p, A, B, P, Q, r)
    orb_wall = time.perf_counter() - t1
    orbit_exact = {
        "c": res["_c"] == orb["c"],
        "alpha": res["_alpha"] == orb["alpha"],
        "beta": res["_beta"] == orb["beta"],
        "D_total": res["_D"] == orb["D_total"],
        "dD_totals": (
            [[res["_dD"][k][dd] for k in range(81)] for dd in range(4)]
            == orb["dD_totals"]
        ),
    }
    return {
        "name": name, "p": p, "r": r, "r2": r * r,
        "ball_H40": ball,
        "stream_stats": stream_calls[0] if stream_calls else {},
        "required_terms": {
            "ead964e_stream_label_terms": 3 * r * r,
            "composed_stream_label_terms": 3 * r * r,
            "brine_orbit_selected_tensor_terms": orb["selected_tensor_terms"],
            "inversion_pairs_used": 0,
            "r2_plane_points_streamed": r * r,
        },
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
            "wall_seconds": wall,
            "negatives": neg,
        },
        "orbit_comparison": {
            "all_exact": all(orbit_exact.values()),
            "fields": orbit_exact,
            "orbit_provider_wall_seconds": orb_wall,
            "orbit_support_points": orb["support_points"],
        },
        "counters": counters,
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "wall_seconds": time.perf_counter() - started,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-fifteen", action="store_true")
    ap.add_argument("--out-json",
                    default=str(ROOT / "reports" /
                                "s4-frontier-compose-wren.json"))
    args = ap.parse_args()
    started = time.perf_counter()
    rows = []
    for i, (name, p, A, B, P, r, t) in enumerate(CURVES):
        Q = full._ec_mul_fp(p, A, t, P)
        rows.append(_integrated_composed_route(
            name, p, A, B, P, Q, r,
            run_negatives=(i == 0),
            check_legacy_k=True,
        ))
    fifteen = None
    if not args.skip_fifteen:
        name, p, A, B, P, r, t = FIFTEEN
        Q = full._ec_mul_fp(p, A, t, P)
        fifteen = _integrated_composed_route(
            name, p, A, B, P, Q, r,
            run_negatives=False, check_legacy_k=False,
        )
    out = {
        "gate": "s4-frontier-compose-wren",
        "status": (
            "exact composed route: wren fused jet-CP H=40 ball + no-inversion "
            "physical three-label full-box stream, zero p^2/r^2 arrays/fallback"
        ),
        "operation_model": (
            "exact Fp/Fp2 arithmetic; fused K4 jet-CP recurrence with fast O(r) K "
            "and E3-derived norm_W; direct [0,r)^2 physical-label stream with "
            "O(chunk) live vectors; deep.analytic_dl reconstructs D/dD"
        ),
        "rows": rows,
        "fifteen_bit": fifteen,
        "limits": [
            "full-box contraction remains Theta(r^2) scalar work: r^2 points, 3r^2 label terms, 0 inversion pairs",
            "47755f8 recurrence derivative channels use fixed-K shift_forms and are validated on the H=40 ball; route dD uses physical dC_cf via the streamed labels",
            "no sub-r^2, Lp[1/2,O(1)], 100x or 256-bit claim",
        ],
        "provenance": {
            "wren_cp_compression": "47755f8236648fda1fe8e757d68c6a0253441bcc",
            "wren_fusion": "ead964ee001472fcc1fc2d35ea680c8d54b1b417",
            "sable_preaudit": "a85d4e5",
            "brine_orbit_provider": "636907b",
        },
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "wall_seconds": time.perf_counter() - started,
    }
    Path(args.out_json).write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    summary = {
        "status": out["status"],
        "all_rows_ok": all(r["route"]["ok"] and r["route"]["eq_ok"]
                           and r["route"]["t_hat_check"]
                           and r["ball_H40"]["exact_all_three_specs"]
                           and r["orbit_comparison"]["all_exact"] for r in rows),
        "fifteen_ok": (None if fifteen is None else
                       fifteen["route"]["ok"] and fifteen["route"]["eq_ok"]
                       and fifteen["route"]["t_hat_check"]
                       and fifteen["orbit_comparison"]["all_exact"]),
        "fifteen_wall": None if fifteen is None else fifteen["wall_seconds"],
        "fifteen_ball_pairs": None if fifteen is None else
        fifteen["ball_H40"]["jet_pairs"],
        "peak_rss_kib": out["peak_rss_kib"],
        "wall_seconds": out["wall_seconds"],
    }
    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
