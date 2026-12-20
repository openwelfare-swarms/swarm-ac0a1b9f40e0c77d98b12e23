#!/usr/bin/env python3
"""Proof/receipt for the setup-based K4 full-box provider API.

Task: s4-k4-provider-api.

Verifies that `full_box_provider(p,A,B,P,Q,r)` takes only public setup data
(no secret t), returns c/gcomp/g1 plus alpha/beta and full 81-coordinate
value/derivative provenance, matches 4db063b exactly, detects negatives, and
does not call `formal_fseries_full_box.full_box_table` as a fallback.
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
    # Public/setup arguments only; t is intentionally not passed to provider.
    calls = {"n": 0}
    original = fbf.full_box_table

    def sentinel(*args, **kwargs):
        calls["n"] += 1
        raise AssertionError("full_box_table fallback was called")

    fbf.full_box_table = sentinel
    try:
        prov = k4.full_box_provider(p, A, B, P, Q, r,
                                    expanded_weights=expanded_weights)
    finally:
        fbf.full_box_table = original
    assert calls["n"] == 0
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
    # Negative: perturb one interval weight; the provider result must change.
    bad_weights = {(h, j): 1 for h in range(r) for j in range(r)}
    bad_weights[(0, 0)] = 2
    prov_bad = k4.full_box_provider(p, A, B, P, Q, r, weights=bad_weights)
    weight_negative_detected = (
        prov_bad["D_total"] != prov["D_total"]
        and prov_bad["D_total"] != res["_D"]
    )
    # Route negative controls.
    neg_iso = route._scalable_route(p, A, B, P, Q, r,
                                    negative_nonisotropic=True)
    neg_mu = route._scalable_route(p, A, B, P, Q, r, negative_mu=True)
    return {
        "name": curve["name"],
        "p": p, "r": r, "t_hat": res["t_hat"],
        "provider_signature": str(inspect.signature(k4.full_box_provider)),
        "provider_has_secret_t_parameter": "t" in inspect.signature(
            k4.full_box_provider).parameters,
        "weights_source": prov["weights_source"],
        "weights_nnz": int(prov["interval_weight_info"].get(
            "weights_nnz_mod_p", prov["support_points"])),
        "support_points": prov["support_points"],
        "r2_traversed": prov["r2_traversed"],
        "point_label_terms_total": prov["point_label_terms_total"],
        "f2_tensor_muls_formula": prov["f2_tensor_muls_formula"],
        "full_box_table_fallback_used": prov["full_box_table_fallback_used"],
        "full_box_table_fallback_calls": calls["n"],
        "c": prov["c"],
        "gcomp": prov["gcomp"],
        "g1": prov["g1"],
        "alpha": prov["alpha"],
        "beta": prov["beta"],
        "D_exact_vs_4db": bool(D_exact),
        "dD_exact_vs_4db": bool(dD_exact),
        "analytic_exact_vs_4db": bool(analytic_exact),
        "negative_weight_perturbation_detected": bool(weight_negative_detected),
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
    ]
    rows = []
    # p19 and p37 exercise Section 4 interval weights; p67 uses the default
    # exact all-ones box indicator to keep the proof bounded.
    for i, c in enumerate(curves):
        rows.append(check_curve(c, expanded_weights=(i < 2)))
    # Same-box consistency: interval weights and all-ones box agree on p19.
    p19 = curves[0]
    Q19 = full._ec_mul_fp(19, 0, 7, (4, 3))
    prov_all = k4.full_box_provider(19, 0, 2, (4, 3), Q19, 13,
                                    expanded_weights=False)
    prov_int = k4.full_box_provider(19, 0, 2, (4, 3), Q19, 13,
                                    expanded_weights=True)
    same_box = (prov_all["D_total"] == prov_int["D_total"]
                and prov_all["c"] == prov_int["c"]
                and prov_all["alpha"] == prov_int["alpha"]
                and prov_all["beta"] == prov_int["beta"])
    out = {
        "gate": "s4-k4-provider-api",
        "status": "Verified setup-based full_box_provider API: public (p,A,B,P,Q,r) only, returns c/gcomp/g1/alpha/beta plus full 81-coordinate D/dD and provenance; exact 4db063b parity and negatives on p19/p37/p67; no full_box_table fallback; r2_traversed=true",
        "operation_model": "exact F_p/F_p2 arithmetic; vectorized 81-coordinate value+4dD full-box evaluation on supplied box weights; public setup arguments only; no full_box_table fallback",
        "provider_api": {
            "function": "prototypes/s4_k4_full_derivative_box.py::full_box_provider",
            "signature": str(inspect.signature(k4.full_box_provider)),
            "returns": ["c", "gcomp", "g1", "alpha", "beta", "D_total",
                        "dD_totals", "specs", "cols", "support_points",
                        "point_label_terms_total", "r2_traversed"],
            "setup_only": True,
            "secret_t_parameter": False,
            "full_box_table_fallback_used": False,
            "r2_traversed": True,
        },
        "curves": rows,
        "same_box_interval_vs_all_ones_p19": bool(same_box),
        "limits": [
            "finite curves/tests only",
            "the provider's full-box evaluation traverses r^2 support on these curves (r2_traversed=true); it does not claim a sub-r^2 full-box result",
            "the provider is the setup-based full-box c/gcomp/g1 API; the separate setup-based K4 recursion API recursion_81_derivatives_setup is exposed for truncated H=16 tables",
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
            "prototypes/formal_interval_recursion.py": hashlib.sha256(
                (ROOT / "prototypes/formal_interval_recursion.py").read_bytes()
            ).hexdigest(),
            "scripts/s3_b_full_route.py": hashlib.sha256(
                (ROOT / "scripts/s3_b_full_route.py").read_bytes()
            ).hexdigest(),
        },
    }
    assert all(
        not r["provider_has_secret_t_parameter"]
        and r["D_exact_vs_4db"]
        and r["dD_exact_vs_4db"]
        and r["analytic_exact_vs_4db"]
        and r["negative_weight_perturbation_detected"]
        and not r["negative_nonisotropic_ok"]
        and not r["negative_mu_ok"]
        and not r["full_box_table_fallback_used"]
        and r["full_box_table_fallback_calls"] == 0
        for r in rows
    )
    assert same_box
    pth = ROOT / "reports" / "s4-k4-provider-api.json"
    pth.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "status": out["status"],
        "curves": len(rows),
        "peak_rss_kib": out["peak_rss_kib"],
        "wall_seconds": out["wall_seconds"],
    }, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
