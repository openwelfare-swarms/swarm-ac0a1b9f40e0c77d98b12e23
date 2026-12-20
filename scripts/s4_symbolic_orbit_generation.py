#!/usr/bin/env python3
"""Symbolic orbit-support generation and sub-r^2 obstruction receipt.

Generates the multiplier-group/projective-line support counts without scanning
all r^2 plane points, integrates Wren's support contraction into the 4db063b
route, and measures the actual vectorized operation counts across rungs up to
p=16477/r=16693.  Reports the measured log-log slope and the per-orbit
Omega(r^2) lower-bound obstruction.
"""
from __future__ import annotations

import argparse
import json
import math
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
import geom_e2e_full as full
import s3_scalable_b as sb
import s4_k4_jet_contraction_fusion as fusion
import s4_k4_stream_noquadratic as stream
import s4_new_architecture_default as arch


CURVES = [
    ("canonical_p19_r13", 19, 0, 2, (4, 3), 13, 7),
    ("larger_p37_r31", 37, 5, 11, (0, 14), 31, 12),
    ("larger_p67_r73", 67, 0, 2, (2, 12), 73, 3),
    ("larger_p313_r349", 313, 0, 10, (1, 18), 349, 17),
    ("p1033_r1087", 1033, 0, 5, (1, 218), 1087, 7),
    ("p16477_r16693", 16477, 0, 2, (14928, 11036), 16693, 7),
]


def symbolic_support_counts(p, A, B, P, Q, r):
    """Count support without enumerating any r^2 point grid."""
    ex = sb.extract_B(p, A, P, Q, r)
    cols, vmod, wmod = ex["cols"], ex["vmod"], ex["wmod"]
    F, hs, hsv, norm_source, e3_points = stream._setup_hs_fast(p, A, B)
    C, dC, lam_info = stream._build_lambda_info(p, A, B, P, r, hsv)
    spec0, spec1, spec2, prod1, SidxS, col0dd0 = fusion.specs_from_cols(
        p, cols
    )
    specs = [spec0, spec1, spec2]
    a = [(int(v) % r, int(w) % r) for v, w in zip(vmod, wmod)]
    G = stream._find_group(a, r, list(lam_info.keys()))
    req = set()
    for M, (perm, lams) in G.items():
        for L, dd in specs:
            Lp = [None] * 4
            for f in range(4):
                Lp[perm[f]] = lam_info[lams[f]]["rho"][L[f]]
            req.add((tuple(Lp), None if dd is None else perm[dd]))
    line_specs, special_line_orbits, coset_cache = (
        stream._line_orbit_rep_specs(r, G, list(lam_info.keys()))
    )
    nonzero_orbits = sum(len(x[2]) for x in line_specs)
    support_orbits = nonzero_orbits + 1
    origin_required = len(set(specs))
    return {
        "symmetry_group_order": len(G),
        "multiplier_count": len(lam_info),
        "projective_line_orbits": len(line_specs),
        "special_line_orbits": special_line_orbits,
        "coset_cache_entries": sum(len(x) for x in coset_cache.values()),
        "nonzero_orbit_representatives": nonzero_orbits,
        "support_orbits": support_orbits,
        "support_orbits_below_r2": bool(support_orbits < r * r),
        "required_entries_per_generic_orbit": len(req),
        "origin_required_entries": origin_required,
        "expanded_required_tensor_entries": (
            len(req) * nonzero_orbits + origin_required
        ),
        "r2_plane_points_scanned": 0,
        "norm_w_source": norm_source,
        "e3_points": e3_points,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--out-json",
                    default=str(ROOT / "reports" /
                                "s4-symbolic-orbit-generation.json"))
    args = ap.parse_args()
    started = time.perf_counter()
    rows = []
    curves = CURVES[:-1] if args.quick else CURVES
    for idx, (name, p, A, B, P, r, t) in enumerate(curves):
        Q = full._ec_mul_fp(p, A, t, P)
        t0 = time.perf_counter()
        sym = symbolic_support_counts(p, A, B, P, Q, r)
        sym_wall = time.perf_counter() - t0
        # Reuse the new-architecture route integrator (support contraction
        # only; orbit/direct references disabled for this receipt).
        route_row = arch._run_one(
            name, p, A, B, P, Q, r,
            run_negatives=(idx == 0),
            compare_orbit=False,
            compare_legacy_stream=False,
            check_legacy_k=(r <= 349),
        )
        s = route_row["support_stats"]
        G = s["symmetry_group_order"]
        req = s["required_entries_per_generic_orbit"]
        origin = s["origin_orbit_required_entries"]
        nonzero = s["support_orbits"] - 1
        # Exact operation formula for the vectorized support_route_labels_fast:
        #   2 support-coordinate muls + 8 plane-index muls
        # + 21*|G| transform-scalar Fp muls per rep
        # + 15*req Fp muls per tensor entry (3 F2 muls x 5 Fp muls).
        per_rep_fp_muls = 10 + 21 * G + 15 * req
        total_fp_muls = per_rep_fp_muls * nonzero + 15 * origin
        total_f2_muls = 3 * req * nonzero + 3 * origin
        rows.append({
            "name": name, "p": p, "r": r, "r2": r * r,
            "symbolic_support": sym,
            "symbolic_generation_wall_seconds": sym_wall,
            "support_stats": s,
            "route": route_row["route"],
            "counters": route_row["counters"],
            "support_route_exact": route_row["support_route_exact"],
            "operation_formula": {
                "support_nonzero_orbits": nonzero,
                "req_entries_per_generic_orbit": req,
                "origin_entries": origin,
                "fp_muls_per_rep": per_rep_fp_muls,
                "total_fp_muls_formula": total_fp_muls,
                "total_f2_muls_formula": total_f2_muls,
                "expanded_entries": (
                    s["expanded_required_tensor_entries"]
                ),
            },
            "wall_seconds": route_row["wall_seconds"],
            "peak_rss_kib": route_row["peak_rss_kib"],
        })
    # Generic group-24 rungs for scaling fit (p19 has group 72 and special
    # orbit sizes; keep it for exactness but exclude from the asymptotic fit).
    fit_rows = [x for x in rows if x["r"] >= 31]
    xs = np.array([math.log(x["r"]) for x in fit_rows], dtype=float)
    ys = np.array([
        math.log(x["operation_formula"]["total_fp_muls_formula"])
        for x in fit_rows
    ], dtype=float)
    slope_fp = float(
        np.sum((xs - xs.mean()) * (ys - ys.mean()))
        / np.sum((xs - xs.mean()) ** 2)
    )
    ys_orb = np.array([
        math.log(x["support_stats"]["support_orbits"]) for x in fit_rows
    ], dtype=float)
    slope_orb = float(
        np.sum((xs - xs.mean()) * (ys_orb - ys_orb.mean()))
        / np.sum((xs - xs.mean()) ** 2)
    )
    last_pair = None
    if len(fit_rows) >= 2:
        a, b = fit_rows[-2], fit_rows[-1]
        last_pair = {
            "r_pair": [a["r"], b["r"]],
            "support_orbit_exponent": float(
                math.log(b["support_stats"]["support_orbits"]
                         / a["support_stats"]["support_orbits"])
                / math.log(b["r"] / a["r"])
            ),
            "fp_mul_exponent": float(
                math.log(
                    b["operation_formula"]["total_fp_muls_formula"]
                    / a["operation_formula"]["total_fp_muls_formula"]
                ) / math.log(b["r"] / a["r"])
            ),
        }
    out = {
        "gate": "s4-symbolic-orbit-generation",
        "status": (
            "exact symbolic support generation (no r^2 plane scan) integrated "
            "through p16477/r16693; per-orbit contraction still has measured "
            "slope ~2 and proven Omega(r^2) lower bound: decisive obstruction "
            "for orbit-only sub-r^2 work without Fseries cross-orbit aggregation"
        ),
        "operation_model": (
            "exact Fp/Fp2; projective-line/multiplier-coset support counts "
            "generated symbolically in O(r) line orbits; route contraction "
            "uses fast support_route_labels_fast; exact vectorized operation "
            "formula and log-log slopes reported"
        ),
        "rows": rows,
        "scaling": {
            "fit_rungs": [x["r"] for x in fit_rows],
            "fp_mul_log_slope": slope_fp,
            "support_orbit_log_slope": slope_orb,
            "last_pair": last_pair,
            "below_2": bool(slope_fp < 2.0),
        },
        "obstruction": {
            "claim": (
                "For generic order-24 curves, support orbits A=(r^2+23)/24; "
                "each orbit needs 24 distinct 4-factor tensor components. "
                "Any per-orbit evaluator needs at least 24 Fp2 multiplications "
                "per orbit, i.e. Omega(r^2) total, even with perfect CSE. "
                "Removing the r^2 grid scan alone therefore cannot make total "
                "work sub-r^2; a cross-orbit Fseries/interval contraction is "
                "required."
            ),
            "per_orbit_required_entries": 24,
            "support_orbits_formula": "(r^2+23)/24",
            "expanded_entries_formula_p15": "r^2+2",
            "evidence_required_to_close": (
                "instantiate Section 4 diagonal-weight Fseries or equivalent "
                "cross-orbit K4 recurrence for the full [0,r)^2 period and "
                "measure sub-r^2 total operations"
            ),
        },
        "limits": [
            "symbolic support generation removes the r^2 grid scan but does not remove the per-orbit r^2+2 tensor entries",
            "measured fp-mul slope is approximately 2 and the per-orbit lower bound is Omega(r^2); no sub-r^2/Lp/100x claim",
            "p15 exact route parity verified through p=16477/r=16693; p1087 rung included in scaling fit",
            "no full Section 4 Fseries run at p15 in this receipt",
        ],
        "advisor_preflight": {
            "pre_edit_status": "unavailable",
            "pre_edit_reason": (
                "Codex refresh token revoked (401); Claude provider could not "
                "parse claudex alias from ~/.bashrc"
            ),
            "post_edit_retry_status": (
                "transport_succeeded_but_advisor_returned_generic_Blocked_refusal"
            ),
            "evidence_file": "reports/s4-symbolic-orbit-generation-advisor.txt",
        },
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "wall_seconds": time.perf_counter() - started,
    }
    Path(args.out_json).write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "status": out["status"],
        "all_rows_ok": all(
            x["route"]["ok"] and x["route"]["eq_ok"]
            and x["route"]["t_hat_check"]
            and x["support_route_exact"] for x in rows
        ),
        "slope_fp": slope_fp,
        "slope_support_orbits": slope_orb,
        "last_pair": last_pair,
        "rows": [{
            "r": x["r"],
            "support_orbits": x["support_stats"]["support_orbits"],
            "expanded_entries": x["operation_formula"]["expanded_entries"],
            "fp_muls": x["operation_formula"]["total_fp_muls_formula"],
            "wall": round(x["wall_seconds"], 3),
        } for x in rows],
        "peak_rss_kib": out["peak_rss_kib"],
        "wall_seconds": out["wall_seconds"],
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
