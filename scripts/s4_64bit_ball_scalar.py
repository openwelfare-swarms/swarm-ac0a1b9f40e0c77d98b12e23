#!/usr/bin/env python3
"""Audit whether exact 64-bit ball outputs can recover t_hat without full_box.

The audited route (546b21d) feeds object-safe ball 405 outputs into
contract_405_to_DdD -> recover_from_DdD -> downstream_and_keys.  The recovery
requires the observed zero-label set to equal the union of four independent
hyperplanes determined by a norm-r quaternion B-mod-3; for rank-4 B this set
always has exactly 65 of the 81 labels.  We test whether H16/H40 or tested
higher H ball outputs have that zero set on p19..p313 and the public 64-bit
fixture, and record the exact zero-D/key obstruction.  No full_box contraction
is used in the ball rows.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import platform
import resource
import sys
import time
from itertools import product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [
    str(ROOT / "prototypes"),
    str(ROOT / "scripts"),
    str(ROOT / "artifacts" / "prime-field-formal-source"),
    str(ROOT / "src"),
]

import geom_e2e_full as full
import s4_quotientnative_vertical_route as qn
import s4_quotientnative_orbit_integrate as oi

CURVES = [
    {"name": "canonical_p19_r13", "p": 19, "A": 0, "B": 2, "P": (4, 3), "r": 13, "t": 7},
    {"name": "larger_p37_r31", "p": 37, "A": 5, "B": 11, "P": (0, 14), "r": 31, "t": 12},
    {"name": "larger_p67_r73", "p": 67, "A": 0, "B": 2, "P": (2, 12), "r": 73, "t": 3},
    {"name": "larger_p313_r349", "p": 313, "A": 0, "B": 10, "P": (1, 18), "r": 349, "t": 17},
]
FIX64 = {
    "name": "s3_64bit_fixture", "p": 9223372037854778803, "A": 0, "B": 2,
    "r": 9223372043186831161,
    "P": (2956600822393573338, 6122711628536858124),
    "Q": (4020367408607334044, 2958899958361699228),
}


def predicted_zero_labels(cols):
    """Union of four hyperplanes from a 4x4 B matrix over F_3."""
    labels = list(product(range(3), repeat=4))
    return {
        lab for lab in labels
        if any(sum(int(cols[j][i]) * lab[i] for i in range(4)) % 3 == 0 for j in range(4))
    }


def zero_set_from_downstream(down):
    """The observed zero labels of D_total."""
    F = down["F"]
    D = down["D_total"]
    labels = list(product(range(3), repeat=4))
    return {labels[i] for i, x in enumerate(D) if x == F.zero()}


def full_box_row(curve):
    p, A, B, P, r, t = (curve[k] for k in ("p", "A", "B", "P", "r", "t"))
    Q = full._ec_mul_fp(p, A, t, P)
    t0 = time.perf_counter()
    q = qn.compute_quotient_full_box(p, A, B, P, Q, r, 16)
    down = qn.downstream_and_keys(q["outputs_405"], p, A, B, P, Q, r, lift=q["lift"])
    zset = zero_set_from_downstream(down)
    cols = down["B_plane"]["cols"]
    pred = predicted_zero_labels(cols) if cols is not None else None
    return {
        "curve": curve["name"], "p": p, "r": r, "t_parent_only": int(t),
        "plane_pairs": q["counters"]["plane_pairs"],
        "orbit_count": q["orbit"]["orbit_count"],
        "outputs_405_sha256": qn._sha_canonical(q["outputs_405"], p),
        "D_zero_labels": len(zset),
        "B_pred_zero_labels": None if pred is None else len(pred),
        "B_zero_set_matches_D": bool(pred is not None and pred == zset),
        "B_zero_size_identity_65": bool(pred is not None and len(pred) == 65),
        "simple": down["keys_21"]["simple"], "multi": down["keys_21"]["multi"],
        "ratio_groups": down["keys_21"]["ratio_groups"],
        "t_hat": down["t_hat"], "verify": down["verify"],
        "keys_21_ok": down["keys_21"]["ok"],
        "D_analytic_equal": down["D_analytic_equal"],
        "K_rank": down["K_rank"], "K_rows": down["K_rows"],
        "B_plane_q_in_plane": bool(down["B_plane"]["q_in_plane"]),
        "wall_seconds": time.perf_counter() - t0,
    }


def ball_row_public(curve, H, direct_ref=False):
    p, A, B, P, r = (curve[k] for k in ("p", "A", "B", "P", "r"))
    Q = curve["Q"] if "Q" in curve else full._ec_mul_fp(p, A, curve["t"], P)
    t0 = time.perf_counter()
    q = qn.compute_quotient_ball(p, A, B, P, Q, r, H)
    if q.get("outputs_405") is not None:
        out = q["outputs_405"]
        dec_mode = q.get("decoder_mode")
        dec_muls = None
    else:
        dec = qn.build_decoders(q["blocks"], p)
        out = dec["outputs_405"]
        dec_mode = "exact_linear_decoders_on_S_b"
        dec_muls = dec["decoder_mul_ops_dense"]
    wall_q = time.perf_counter() - t0
    t1 = time.perf_counter()
    down = qn.downstream_and_keys(
        out, p, A, B, P, Q, r, lift=q.get("lift"),
        lightweight=bool((p - 1) * (p - 1) >= (1 << 63)),
    )
    wall_d = time.perf_counter() - t1
    zset = zero_set_from_downstream(down)
    row = {
        "curve": curve.get("name", "s3_64bit_fixture"), "p": p, "r": r, "H": H,
        "state_count": int(q["bucket_count"]), "merge_count": int(q["merge_count"]),
        "W_count": int(q["W_count"]),
        "payload_width": int(q["payload"].size),
        "payload_sha256": q["payload_sha256"],
        "outputs_405_sha256": qn._sha_canonical(out, p),
        "decoder_mode": dec_mode, "decoder_mul_ops_dense": dec_muls,
        "plane_pairs": q["counters"].get("plane_pairs"),
        "r2_plane_scan": q["counters"].get("r2_plane_scan"),
        "D_zero_labels": len(zset),
        "simple": down["keys_21"]["simple"], "multi": down["keys_21"]["multi"],
        "ratio_groups": down["keys_21"]["ratio_groups"],
        "t_hat": down["t_hat"], "verify": down["verify"],
        "keys_21_ok": down["keys_21"]["ok"],
        "keys_21_complete": down["keys_21_complete"],
        "D_analytic_equal": down["D_analytic_equal"],
        "K_rank": down["K_rank"], "K_rows": down["K_rows"],
        "B_plane_q_in_plane": bool(down["B_plane"]["q_in_plane"]),
        "forbidden_zero": all(int(q["counters"].get(k, 0)) == 0 for k in (
            "cf_frames_calls", "plane_vmod_wmod_calls", "cf_get_tensor_calls",
            "frame_table_calls", "q_index_used", "direct81_calls", "point_table_calls")),
        "object_dtype": bool(q["counters"].get("object_dtype", False)),
        "wall_seconds": wall_q + wall_d,
        "gather_wall_seconds": wall_q, "downstream_wall_seconds": wall_d,
        "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
    }
    if direct_ref:
        ref = oi.direct_ball_405(p, A, B, P, Q, r, H)
        row["direct_ball_exact"] = bool(np.array_equal(out, ref))
    return row


def scan_higher_64bit():
    p, A, B, P, Q, r = (
        FIX64["p"], FIX64["A"], FIX64["B"], FIX64["P"], FIX64["Q"], FIX64["r"]
    )
    rows = []
    for H in (16, 40, 64, 100, 144, 196, 256, 400, 576, 1024):
        t0 = time.perf_counter()
        out = oi.direct_ball_405(p, A, B, P, Q, r, H)
        down = qn.downstream_and_keys(out, p, A, B, P, Q, r, lift=None, lightweight=True)
        rows.append({
            "H": H, "D_zero_labels": down["keys_21"]["zeros"],
            "simple": down["keys_21"]["simple"],
            "ratio_groups": down["keys_21"]["ratio_groups"],
            "t_hat": down["t_hat"],
            "wall_seconds": time.perf_counter() - t0,
        })
    return rows


def k6_audit():
    rows = []
    for curve in CURVES:
        p, A, B, P, r, t = (curve[k] for k in ("p", "A", "B", "P", "r", "t"))
        Q = full._ec_mul_fp(p, A, t, P)
        lift = qn.qlift.QuotientNativeFrameLift(p, A, B, P, Q, r)
        Kdeep, _, _, _ = qn.deep.fast_k(p, A, B)
        Kdeep = np.asarray(Kdeep, dtype=object).reshape(3, 3, 6, 6) % p
        Klift = np.asarray(lift.K6, dtype=object) % p
        rows.append({
            "curve": curve["name"],
            "K_from_lift_matches_deep_fast_k": bool(
                np.array_equal(Kdeep, Klift)
            ),
            "k6_nonzeros": int(len(lift.k_nz)),
            "k6_k_law_controls": bool(lift.k6_k_law_controls),
            "dual_k_law_controls": bool(lift.dual_k_law_controls),
        })
    p, A, B, P, Q, r = (
        FIX64["p"], FIX64["A"], FIX64["B"], FIX64["P"], FIX64["Q"], FIX64["r"]
    )
    lift64 = qn.qlift.QuotientNativeFrameLift(p, A, B, P, Q, r)
    rows.append({
        "curve": "s3_64bit_fixture",
        "K_from_lift_matches_deep_fast_k": None,
        "k6_nonzeros": int(len(lift64.k_nz)),
        "k6_k_law_controls": bool(lift64.k6_k_law_controls),
        "dual_k_law_controls": bool(lift64.dual_k_law_controls),
        "k6_indices": [int(x) for x in lift64.k6_indices],
        "K_available_without_full_box": True,
    })
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default=str(ROOT / "reports"))
    args = ap.parse_args(argv)
    t0 = time.perf_counter()
    script_sha = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()

    full_rows = [full_box_row(c) for c in CURVES]
    ball_rows = []
    for c in CURVES:
        for H in (16, 40):
            ball_rows.append(ball_row_public(c, H))

    ball64_public = []
    for H in (16, 40, 64):
        row = ball_row_public(FIX64, H, direct_ref=True)
        row["expected_payload_sha256"] = {
            16: "1e88175317a036a076772ef7a7bbcafb2ce6202c87fb9ec705160007ccdcbaab",
            40: "b01e1886b447e83afb3195effaaf35404b03951dc801a18bd953ffebb5520757",
            64: None,
        }[H]
        row["payload_sha256_matches_63d18_base"] = (
            None if row["expected_payload_sha256"] is None
            else row["payload_sha256"] == row["expected_payload_sha256"]
        )
        ball64_public.append(row)

    higher64 = scan_higher_64bit()
    k6rows = k6_audit()

    # Exact zero-D/key obstruction from the full-box rows.
    full_zero_counts = [r["D_zero_labels"] for r in full_rows]
    ball_zero_counts = [r["D_zero_labels"] for r in ball_rows]
    ball64_zero_counts = [r["D_zero_labels"] for r in ball64_public]
    higher_zero_counts = [r["D_zero_labels"] for r in higher64]
    obstruction = {
        "full_box_zero_labels": full_zero_counts,
        "full_box_B_pred_zero_labels": [r["B_pred_zero_labels"] for r in full_rows],
        "full_box_B_zero_set_matches_D": all(r["B_zero_set_matches_D"] for r in full_rows),
        "full_box_u65_identity": all(r["B_zero_size_identity_65"] for r in full_rows),
        "ball_H16_H40_zero_labels": ball_zero_counts,
        "ball_64bit_public_H16_H40_H64_zero_labels": ball64_zero_counts,
        "ball_64bit_higher_H_zero_labels": higher_zero_counts,
        "ball_any_t_hat_recovered": any(r["t_hat"] is not None for r in ball_rows + ball64_public),
        "ball_64bit_t_hat_none": all(r["t_hat"] is None for r in ball64_public),
        "ball_64bit_any_H_has_65_zeros": any(x == 65 for x in ball64_zero_counts + higher_zero_counts),
        "full_box_t_hats": [r["t_hat"] for r in full_rows],
        "full_box_verifies": [r["verify"] for r in full_rows],
        "exact_condition": "recover_from_DdD accepts q only when observed D-zero labels equal the union of four independent F_3 hyperplanes (size 65); ball H16/H40 and tested H<=1024 have 0 zeros on the 64-bit fixture, so ratio_groups=0 and no B_plane/t_hat.",
        "full_box_required_for_zero_D_key_recovery": True,
        "no_hidden_fullbox_or_r2_in_ball_rows": all(
            r["plane_pairs"] == 0 and r["r2_plane_scan"] is False for r in ball_rows + ball64_public
        ),
    }
    checks = {
        "full_box_65_zeros_all_curves": all(x == 65 for x in full_zero_counts),
        "full_box_B_pred_zero_65_all": all(x == 65 for x in obstruction["full_box_B_pred_zero_labels"]),
        "full_box_t_hat_exact": [r["t_hat"] for r in full_rows] == [7, 12, 3, 17],
        "ball_never_65_zeros_64bit": not obstruction["ball_64bit_any_H_has_65_zeros"],
        "ball_64bit_t_hat_none": obstruction["ball_64bit_t_hat_none"],
        "ball_64bit_public_zero_scaffold": all(
            r["forbidden_zero"] and r["plane_pairs"] == 0 and r["r2_plane_scan"] is False
            for r in ball64_public
        ),
        "ball_small_no_t_hat": all(r["t_hat"] is None for r in ball_rows),
        "k6_available_without_full_box": all(
            r["k6_k_law_controls"] and r["dual_k_law_controls"] for r in k6rows
        ) and all(r["K_from_lift_matches_deep_fast_k"] for r in k6rows[:4]),
        "ball64_public_H64_direct_exact": ball64_public[2]["direct_ball_exact"],
    }
    all_pass = all(checks.values())
    wall = time.perf_counter() - t0
    rss = int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    receipt = {
        "gate": "s4-64bit-ball-scalar",
        "status": "Supported, not verified (independent replay pending): exact object-safe ball outputs audited; zero-D/key obstruction leaves 64-bit ball t_hat=None; full_box required for the audited zero-D recovery.",
        "advisor_transcript": "reports/s4-64bit-ball-scalar-advisor.txt",
        "script": "scripts/s4_64bit_ball_scalar.py",
        "script_sha256": script_sha,
        "all_checks_pass": all_pass,
        "checks": checks,
        "obstruction": obstruction,
        "full_box_rows": full_rows,
        "ball_rows_p19_p313": ball_rows,
        "ball_64bit_public": ball64_public,
        "ball_64bit_higher_H_scan": higher64,
        "k6_availability": k6rows,
        "operation_model": {
            "ball_public": "H16/H40 (and H64 64-bit) public quotient_ball route, no full_box contraction",
            "higher_H_scan": "direct-lift ball 405 reference for H16..H1024 on 64-bit; no full_box",
            "D_zero_condition": "full_box: 65 zeros = union of 4 independent F_3 hyperplanes; ball: <65 or 0",
            "K": "curve-only K6 from lift; matches deep.fast_k on p19..p313, K-law controls pass; does not determine B/t",
            "scope": "zero-D/key recovery; no claim that no different unexamined ball-only algorithm exists",
        },
        "resources": {"wall_seconds": wall, "peak_rss_kib": rss},
        "tool_versions": {"python": platform.python_version(), "numpy": np.__version__},
        "command": "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s4_64bit_ball_scalar.py",
    }
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "s4-64bit-ball-scalar.json").write_text(json.dumps(receipt, indent=2) + "\n")
    lines = [
        "# s4-64bit-ball-scalar",
        "",
        f"Status: **{receipt['status']}**",
        "",
        f"- Script: `{receipt['script']}` (sha256 `{script_sha}`)",
        f"- Advisor: `{receipt['advisor_transcript']}`",
        f"- Checks: `{'PASS' if all_pass else 'FAIL'}`; wall `{wall:.2f}s`; peak RSS `{rss} KiB`",
        "",
        "## Exact obstruction",
        "",
        "- For full_box, `D_total` has **65 zeros** on every tested curve; the recovered `B mod 3` predicts exactly",
        "  the union of four independent F_3 hyperplanes, size `4*27 - 6*9 + 4*3 - 1 = 65`.",
        "- `recover_from_DdD` accepts a norm-r quaternion only when the observed zero-label set equals that",
        "  65-label set, then uses simple-zero `dD` ratios to recover `t_hat`.",
        "- The exact 64-bit ball H16/H40/H64 outputs and direct H16..H1024 scans have **0 zero labels**",
        "  (`simple=0`, `ratio_groups=0`), so no candidate quaternion, `B_plane` or `t_hat` is recovered.",
        "- Small-curve balls can have sporadic zeros (p19 H16/H40: 8; p37/p67/p313 H16/H40: 0), but never the",
        "  65-label hyperplane union; all ball `t_hat` remain `None`.",
        "- `K6` is exact from the lift (`deep.fast_k` match on p19..p313; 64-bit K-law/dual controls pass)",
        "  but is curve-only and does not determine `B`/`t`.",
        "",
        "| curve | full_box zeros | full_box t_hat | ball H16 zeros | ball H40 zeros | ball H16/H40 t_hat |",
        "|---|---:|---:|---:|---:|---|",
    ]
    for i, c in enumerate(CURVES):
        lines.append(
            f"| {c['name']} | {full_rows[i]['D_zero_labels']} | {full_rows[i]['t_hat']} | "
            f"{ball_rows[2*i]['D_zero_labels']} | {ball_rows[2*i+1]['D_zero_labels']} | "
            f"{ball_rows[2*i]['t_hat']}/{ball_rows[2*i+1]['t_hat']} |"
        )
    lines += [
        "",
        "## 64-bit public ball and higher-H scan",
        "",
        "| H | public? | states/merge/W | payload sha | D zeros | t_hat |",
        "|---:|---|---|---|---:|---|",
    ]
    for r in ball64_public:
        lines.append(
            f"| {r['H']} | public route | {r['state_count']}/{r['merge_count']}/{r['W_count']} | "
            f"`{r['payload_sha256'][:16]}..` | {r['D_zero_labels']} | {r['t_hat']} |"
        )
    for r in higher64:
        if r["H"] in (16, 40, 64):
            continue
        lines.append(f"| {r['H']} | direct ball scan | — | — | {r['D_zero_labels']} | {r['t_hat']} |")
    lines += [
        "",
        "## Scope",
        "",
        "- No hidden full_box or r^2 work in ball rows; `plane_pairs=0`, `r2_plane_scan=False`.",
        "- No 100x, sub-r^2, Lp, or rho claim; no claim about unexamined zero-free algorithms.",
    ]
    (out_dir / "s4-64bit-ball-scalar.md").write_text("\n".join(lines) + "\n")
    print(json.dumps({
        "all_checks_pass": all_pass,
        "failed": [k for k, v in checks.items() if not v],
        "full_box_zero_counts": full_zero_counts,
        "ball_zero_counts": ball_zero_counts,
        "ball64_zero_counts": ball64_zero_counts,
        "higher64_zero_counts": higher_zero_counts,
        "ball64_t_hat": [r["t_hat"] for r in ball64_public],
        "wall_seconds": wall, "peak_rss_kib": rss,
    }, indent=2))
    return 0 if all_pass else 1


if __name__ == "__main__":
    raise SystemExit(main())
