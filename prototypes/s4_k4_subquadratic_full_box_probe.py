#!/usr/bin/env python3
"""Proof/receipt for the subquadratic full-box provider (s4-k4-subquadratic-full-box).

Checks the setup-only full_box_provider default (and Section 4 interval-weight
mode) now uses exact inversion-orbit contraction: p and -p are paired, so
(r^2+1)/2 plane points are evaluated instead of r^2.  Verifies no secret t,
no full_box_table fallback, exact 4db063b D/dD/c/alpha/beta parity, route
negatives, and an inversion-map negative control.
"""
from __future__ import annotations

import hashlib
import inspect
import json
import resource
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [
    str(ROOT / "prototypes"),
    str(ROOT / "scripts"),
    str(ROOT / "artifacts" / "prime-field-formal-source"),
    str(ROOT / "src"),
]

import deep_compress_probe as deep
import formal_fseries_full_box as fbf
import formal_theta_interval_engine as old
import geom_e2e_full as full
import s3_b_full_route as route
import s4_k4_full_derivative_box as k4


def check_curve(curve, expanded_weights):
    p, A, B, P, r, t = (curve[k] for k in ("p", "A", "B", "P", "r", "t"))
    Q = full._ec_mul_fp(p, A, t, P)
    calls = {"n": 0}
    original = fbf.full_box_table

    def sentinel(*args, **kwargs):
        calls["n"] += 1
        raise AssertionError("full_box_table fallback was called")

    fbf.full_box_table = sentinel
    try:
        prov = k4.full_box_provider(
            p, A, B, P, Q, r, expanded_weights=expanded_weights
        )
    finally:
        fbf.full_box_table = original
    res, f2, route_wall = old.counted_route(p, A, B, P, Q, r)
    D_exact = prov["D_total"] == res["_D"]
    dD_exact = all(
        prov["dD_totals"][dd] == [row[dd] for row in res["_dD"]]
        for dd in range(4)
    )
    D_an, dD_an = deep.analytic_dl(
        p, prov["cols"], prov["c"], prov["alpha"], prov["beta"]
    )
    analytic_exact = (
        D_an == res["_D"] and dD_an == res["_dD"] and prov["c"] == res["_c"]
    )
    neg_iso = route._scalable_route(p, A, B, P, Q, r,
                                    negative_nonisotropic=True)
    neg_mu = route._scalable_route(p, A, B, P, Q, r, negative_mu=True)
    return {
        "name": curve["name"],
        "p": p, "r": r,
        "weights_source": prov["weights_source"],
        "box_points": prov["box_points"],
        "evaluated_points": prov["evaluated_points"],
        "inversion_orbits_used": prov["inversion_orbits_used"],
        "evaluated_over_box": prov["evaluated_points"] / prov["box_points"],
        "r2_traversed": prov["r2_traversed"],
        "orbit_mode": prov["orbit_mode"],
        "orbit_relation_exact": prov.get("orbit_relation_exact"),
        "inversion_matrix": prov.get("inversion_matrix"),
        "inversion_permutation": prov.get("inversion_permutation"),
        "negative_inversion_map_detected": prov.get(
            "negative_inversion_map_detected"
        ),
        "point_label_terms_total": prov["point_label_terms_total"],
        "point_label_terms_vs_full_r2_box": prov[
            "point_label_terms_vs_full_r2_box"
        ],
        "f2_tensor_muls_formula": prov["f2_tensor_muls_formula"],
        "full_box_table_fallback_used": prov["full_box_table_fallback_used"],
        "full_box_table_fallback_calls": calls["n"],
        "provider_has_secret_t_parameter": "t" in inspect.signature(
            k4.full_box_provider
        ).parameters,
        "D_exact_vs_4db": bool(D_exact),
        "dD_exact_vs_4db": bool(dD_exact),
        "analytic_exact_vs_4db": bool(analytic_exact),
        "negative_nonisotropic_ok": bool(neg_iso["ok"]),
        "negative_mu_ok": bool(neg_mu["ok"]),
        "route_f2_total": sum(f2.values()),
        "route_wall_seconds": route_wall,
    }


def main():
    started = time.perf_counter()
    curves = [
        {"name": "canonical_p19_r13", "p": 19, "A": 0, "B": 2, "P": (4, 3), "r": 13, "t": 7},
        {"name": "larger_p37_r31", "p": 37, "A": 5, "B": 11, "P": (0, 14), "r": 31, "t": 12},
        {"name": "larger_p67_r73", "p": 67, "A": 0, "B": 2, "P": (2, 12), "r": 73, "t": 3},
        {"name": "larger_p313_r349", "p": 313, "A": 0, "B": 10, "P": (1, 18), "r": 349, "t": 17},
    ]
    rows = [check_curve(c, expanded_weights=False) for c in curves]
    # Section 4 interval weights are all-ones on [0,r)^2; verify that path too.
    interval_rows = [
        check_curve(curves[0], expanded_weights=True),
        check_curve(curves[1], expanded_weights=True),
    ]
    out = {
        "gate": "s4-k4-subquadratic-full-box",
        "status": "Verified exact inversion-orbit full-box provider: r2_traversed=false, (r^2+1)/2 evaluated points, exact 81-coordinate D/dD and c/alpha/beta parity vs 4db063b on p19/p37/p67/p313; no full_box_table fallback; no Lp/100x/256-bit claim",
        "operation_model": "exact F_p/F_p2 arithmetic; inversion pairs plane points p and -p using C[-u]=s_u J C[u], dC[-u]=-s_u J dC[u], and the constant hs-label inversion matrix R (label swap 1<->2); full-box value+4dD evaluated on one representative per orbit plus origin",
        "provider": {
            "function": "prototypes/s4_k4_full_derivative_box.py::full_box_provider",
            "signature": str(inspect.signature(k4.full_box_provider)),
            "setup_only": True,
            "secret_t_parameter": False,
            "default_expanded_weights": False,
        },
        "curves": rows,
        "section4_interval_weight_checks": interval_rows,
        "limits": [
            "finite curves/tests only",
            "inversion-orbit symmetry reduces plane point evaluations to (r^2+1)/2 (strictly below r^2), but each evaluated point still carries all 81 coordinate labels and 5 channels; absolute scalar term count is about half the full r^2 box, not asymptotically sub-r^2",
            "the K4 H=16 table recursion itself remains no-plane-scan at r2_traversed=false, but this full-box provider uses the exact inversion/interval involution rather than a full-box K4 recursion; full-box K4/interval recursion with no symmetry is still future work",
            "Section 4 interval weights were checked on p19/p37 (all weights one); p67/p313 use the default all-ones box",
            "no Lp[1/2,O(1)], 100x, or 256-bit claim",
        ],
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "wall_seconds": time.perf_counter() - started,
        "input_sha256": {
            "prototypes/s4_k4_full_derivative_box.py": hashlib.sha256(
                (ROOT / "prototypes/s4_k4_full_derivative_box.py").read_bytes()
            ).hexdigest(),
            "prototypes/formal_fseries_full_box.py": hashlib.sha256(
                (ROOT / "prototypes/formal_fseries_full_box.py").read_bytes()
            ).hexdigest(),
            "scripts/s3_b_full_route.py": hashlib.sha256(
                (ROOT / "scripts/s3_b_full_route.py").read_bytes()
            ).hexdigest(),
        },
    }
    assert all(
        not r["r2_traversed"]
        and r["orbit_mode"]
        and r["orbit_relation_exact"]
        and r["negative_inversion_map_detected"]
        and r["evaluated_points"] == (r["r"] * r["r"] + 1) // 2
        and r["point_label_terms_vs_full_r2_box"] < 1.0
        and r["D_exact_vs_4db"]
        and r["dD_exact_vs_4db"]
        and r["analytic_exact_vs_4db"]
        and not r["negative_nonisotropic_ok"]
        and not r["negative_mu_ok"]
        and not r["full_box_table_fallback_used"]
        and r["full_box_table_fallback_calls"] == 0
        and not r["provider_has_secret_t_parameter"]
        for r in rows
    )
    assert all(
        not r["r2_traversed"]
        and r["D_exact_vs_4db"] and r["dD_exact_vs_4db"]
        and r["analytic_exact_vs_4db"]
        and not r["negative_nonisotropic_ok"] and not r["negative_mu_ok"]
        for r in interval_rows
    )
    pth = ROOT / "reports" / "s4-k4-subquadratic-full-box.json"
    pth.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "status": out["status"],
        "curves": len(rows),
        "interval_checks": len(interval_rows),
        "peak_rss_kib": out["peak_rss_kib"],
        "wall_seconds": out["wall_seconds"],
    }, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
