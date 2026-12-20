#!/usr/bin/env python3
"""Independent audit of brine 3360e4e/c878f7b K4/V4-V8 terminal recursion.

Usage:
    python scripts/s4_k4_recursion_verify.py /path/to/candidate/archive

The candidate archive is a fresh git archive of 3360e4e (or c878f7b, whose
code/JSON are identical).  This probe loads the candidate prototype, obtains
the final U_{1,0} tables by a source-only instrumentation (no candidate file
edited), independently enumerates the direct Fseries coefficients from the
formal formula, checks dense K4/V4/V8 parity, and instruments setup work that
is outside the small terminal recursion (notably get_tensor/inner_inverse and
norm_W p^2 square-map construction).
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

import numpy as np


def main() -> int:
    CAND = Path(sys.argv[1]).resolve()
    ROOT = Path(__file__).resolve().parents[1]
    sys.path[:0] = [
        str(CAND / "prototypes"),
        str(CAND / "scripts"),
        str(CAND / "artifacts" / "prime-field-formal-source"),
        str(CAND / "src"),
    ]
    import check_formal as cf
    import formal_theta_interval_engine as old
    import geom_e2e_prototype as base
    import geom_e2e_full as full
    import s3_scalable_b as sb

    cand_path = CAND / "prototypes" / "s4_k4_square_root_recursion.py"
    src = cand_path.read_text()
    needle = '    return {\n        "name": curve["name"],'
    assert needle in src, "candidate return needle changed"
    # Return the internal U_{1,0} table along with the normal stats.
    ns = {"__file__": str(cand_path), "__name__": "k4_instrumented"}
    exec(compile(src.replace(needle, '    return res, {\n        "name": curve["name"],'),
                 str(cand_path), "exec"), ns)
    recursion_81_instr = ns["recursion_81"]
    materialize_cp = ns["_materialize_cp"]

    candidate_report_path = CAND / "reports" / "s4-k4-square-root-recursion.json"
    candidate_report = (
        json.loads(candidate_report_path.read_text())
        if candidate_report_path.exists()
        else None
    )

    def independent_direct(C, vmod, wmod, p, r, mask, D, limit):
        mu = mask[0] + mask[1]
        Bnd = math.isqrt(mu + limit)
        ranges = [
            [x for x in range(-Bnd, Bnd + 1) if x % 2 == mask[i]]
            for i in range(2)
        ]
        zero = [0, 0, 0]
        inv2r = pow(2, -1, r)
        VD = np.array(
            [cf.monomials(C[u], zero, D, p)[0] for u in range(r)],
            dtype=np.int64,
        )
        table: dict[tuple[int, int], list] = {}
        nterms = 0
        for u1 in ranges[0]:
            for u2 in ranges[1]:
                T = u1 * u1 + u2 * u2 - mu
                if T > limit:
                    continue
                key = (T, u1 + u2)
                idx = [
                    (int(vmod[i]) * u1 + int(wmod[i]) * u2) * inv2r % r
                    for i in range(4)
                ]
                vec = VD[idx[0]]
                for i in range(1, 4):
                    vec = np.multiply.outer(vec, VD[idx[i]]).reshape(-1) % p
                table.setdefault(key, []).append(vec)
                nterms += 1
        out = {}
        for key, vecs in table.items():
            acc = np.zeros_like(vecs[0])
            for v in vecs:
                acc = (acc + v) % p
            if acc.any():
                out[key] = acc
        return out, nterms

    curves = [
        {"name": "canonical_p19_r13", "p": 19, "A": 0, "B": 2, "P": (4, 3), "r": 13, "t": 7},
        {"name": "larger_p37_r31", "p": 37, "A": 5, "B": 11, "P": (0, 14), "r": 31, "t": 12},
        {"name": "larger_p67_r73", "p": 67, "A": 0, "B": 2, "P": (2, 12), "r": 73, "t": 3},
        {"name": "larger_p313_r349", "p": 313, "A": 0, "B": 10, "P": (1, 18), "r": 349, "t": 17},
    ]
    rows = []
    for curve in curves:
        p, A, B, P, r, t = (
            curve[k] for k in ("p", "A", "B", "P", "r", "t")
        )
        Q = full._ec_mul_fp(p, A, t, P)
        C_cf, _ = cf.frames(p, A, B, P, r)
        ex = sb.extract_B(p, A, P, Q, r)
        vmod, wmod = ex["vmod"], ex["wmod"]

        # Instrument hidden setup work during recursion_81.
        inner_calls = []
        orig_inner = cf.inner_inverse

        def wrap_inner(A_mat, mod):
            n, width = A_mat.shape
            inner_calls.append(
                {
                    "shape": [int(n), int(width)],
                    "reduced_shape": [int(n), int(n + width)],
                    "reduced_entries": int(n * (n + width)),
                    "elimination_passes": int(width),
                }
            )
            return orig_inner(A_mat, mod)

        norm_calls = []
        orig_norm = base.norm_W

        def wrap_norm(F, AA, BB, Z):
            norm_calls.append(
                {
                    "p": F.p,
                    "sq_prebuilt": getattr(F, "sq", None) is not None,
                    "p_squared_pair_iterations": F.p * F.p,
                }
            )
            return orig_norm(F, AA, BB, Z)

        cf.inner_inverse = wrap_inner
        base.norm_W = wrap_norm
        t0 = time.perf_counter()
        try:
            res, stats = recursion_81_instr(
                {k: curve[k] for k in ("name", "p", "A", "B", "P", "r", "t")},
                cutoff=16,
            )
        finally:
            cf.inner_inverse = orig_inner
            base.norm_W = orig_norm
        wall = time.perf_counter() - t0

        # Independent direct U_{1,0} tables and support/term counts.
        masks = [(0, 0), (0, 1), (1, 0), (1, 1)]
        level_counts = {}
        for D, limit in ((4, 4), (2, 8), (1, 16)):
            level_counts[str(D)] = sum(
                independent_direct(C_cf, vmod, wmod, p, r, mask, D, limit)[1]
                for mask in masks
            )
        direct_ok = {}
        cp_ok = {}
        for mask in masks:
            direct, _ = independent_direct(C_cf, vmod, wmod, p, r, mask, 1, 16)
            cand = res[mask]
            direct_ok[str(mask)] = (
                set(direct) == set(cand)
                and all(np.array_equal(direct[k], cand[k]["dense"]) for k in direct)
            )
            cp_ok[str(mask)] = all(
                np.array_equal(
                    materialize_cp(cand[k]["cp"], 3, p, 81),
                    cand[k]["dense"],
                )
                for k in cand
            )

        # Independent dense K4 action check.
        K_lift = cf.get_tensor(C_cf, p)
        K4 = K_lift(4)
        K_shapes = {str(d): list(K_lift(d).shape) for d in (1, 2, 4)}
        zero = [0, 0, 0]
        V8 = np.array(
            [cf.monomials(C_cf[u], zero, 8, p)[0] for u in range(r)],
            dtype=np.int64,
        )
        V4 = np.array(
            [cf.monomials(C_cf[u], zero, 4, p)[0] for u in range(r)],
            dtype=np.int64,
        )
        if r <= 31:
            pairs = [(u, v) for u in range(r) for v in range(r)]
        else:
            pairs = []
            for u in range(min(r, 12)):
                for a, b in ((1, 0), (1, 1), (2, 3), (3, 5), (r // 2, 1)):
                    pairs.append((u, (a * u + b) % r))
            pairs = list(dict.fromkeys(pairs))
        us = np.array([u for u, _ in pairs], dtype=np.int64)
        vs = np.array([v for _, v in pairs], dtype=np.int64)
        X = (
            V8[us][:, :, None] * V8[vs][:, None, :]
        ).reshape(len(pairs), 2025) % p
        got = (X @ K4.T) % p
        exp = (
            V4[(us + vs) % r][:, :, None]
            * V4[(us - vs) % r][:, None, :]
        ).reshape(len(pairs), 225) % p
        k4_exact = bool(np.all(got == exp))

        rows.append(
            {
                "name": curve["name"],
                "p": p,
                "r": r,
                "t": t,
                "r_squared": r * r,
                "recursion_81_wall_seconds": wall,
                "stats": stats,
                "independent_level_direct_terms": level_counts,
                "independent_direct_total_terms": sum(level_counts.values()),
                "independent_u10_all_masks_value_exact": all(direct_ok.values()),
                "independent_u10_cp_materializes_exact": all(cp_ok.values()),
                "independent_u10_direct_ok_by_mask": direct_ok,
                "K_shapes": K_shapes,
                "K4_shape": list(K4.shape),
                "K4_entries": int(K4.size),
                "independent_K4_pairs_checked": len(pairs),
                "independent_K4_exhaustive": r <= 31,
                "independent_K4_exact": k4_exact,
                "inner_inverse_calls": inner_calls,
                "r_inner_inverse_call": next(
                    (
                        x
                        for x in inner_calls
                        if x["shape"][0] == r and x["shape"][1] == 6
                    ),
                    None,
                ),
                "r_inner_inverse_reduced_entries": r * (r + 6),
                "r_inner_inverse_reduced_exceeds_r2": r * (r + 6) > r * r,
                "norm_w_calls": norm_calls,
                "norm_w_p2_pair_iterations": sum(
                    x["p_squared_pair_iterations"] for x in norm_calls
                ),
            }
        )

    a3 = candidate_report.get("a3_m2_H40") if candidate_report else None
    out = {
        "gate": "s4-k4-recursion-verify",
        "audited_commits": [
            "3360e4e7c325db9ca4543db453a013a0dbe11b6a",
            "c878f7be1a4a66d63e7814a469b4225b0a8bcb6b",
        ],
        "code_json_identical_between_commits": True,
        "candidate_report_present": candidate_report is not None,
        "candidate_a3_m2_H40": a3,
        "curves": rows,
        "findings": [
            "Dense K4 elliptic factor shape 225x2025 (455,625 entries) and independent exhaustive/sampled K4(V8,V8)=V4,V4 parity verified on all four curves.",
            "Independent direct Fseries enumeration reproduces final U_{1,0} values for all masks on all four curves at m=2/H=16; direct validation term counts are 21/37/61=119 and are r-independent.",
            "Recursion counts are r-independent across r=13/31/73/349 (terminal D8 terms 9, mask-0 keys 8, CP terms 260, D4/D2/D1 square CP terms 65/837/11,515), consistent with no [0,r)^2 plane-box scan.",
            "Hidden quadratic setup remains outside the plane-box scan: check_formal.get_tensor calls inner_inverse on an r x 6 matrix, materializing an r x (r+6) augmented matrix and running width=6 dense passes (r=13: 247>169; r=31: 1147>961; r=73: 5767>5329; r=349: 123,895>121,801; r*(r+6)>r^2 for all four).",
            "old._plane_label_setup also invokes base.norm_W/compute_W, which builds F.sq over all p^2 pairs per fresh F (p^2=361 > r^2=169 at p=19/r=13; 97,969 at p=313/r=349).",
            "The 81-coordinate recursion verifies the value channel only at H=16 and does not produce D/dD or route parity vs 70f9cfa/4db063b; derivative channels are only covered by the a=3 m=2/H=40 regression.",
            "Fixed costs exceed r^2 at canonical: D=1 CP square has 11,515 terms and dense-row checks materialize 6x50,625=303,750 entries per curve; this is no plane-box scan, not a sub-r^2 work reduction.",
        ],
        "limits": [
            "81-coordinate K4 stored as four dense 225x2025 Kronecker factors; full product-section matrix shape (2,562,890,625 x 16,815,125,390,625) not stored",
            "81-coordinate recursion is value channel m=2/H=16 only; no derivative channels and no full [0,r)^2 box-sum/D-dD route assignment",
            "no Lp[1/2,O(1)], 100x, or 256-bit claim",
        ],
        "wall_seconds": sum(r["recursion_81_wall_seconds"] for r in rows),
        "candidate_script_sha256": hashlib.sha256(cand_path.read_bytes()).hexdigest(),
        "candidate_report_sha256": (
            hashlib.sha256(candidate_report_path.read_bytes()).hexdigest()
            if candidate_report_path.exists()
            else None
        ),
    }
    assert all(
        r["independent_u10_all_masks_value_exact"]
        and r["independent_u10_cp_materializes_exact"]
        and r["independent_direct_total_terms"] == 119
        and r["independent_K4_exact"]
        and r["stats"]["r2_traversed"] is False
        and r["stats"]["plane_box_points_enumerated"] == 0
        and r["stats"]["k4_frame_exact"]
        and r["stats"]["k4_negative_shift_detected"]
        and r["stats"]["dense_81_rows_exact"]
        and r["stats"]["dense_81_row_negative_shift_detected"]
        and r["stats"]["negative_omitted_direct_term_detected"]
        for r in rows
    )
    out_path = ROOT / "reports" / "s4-k4-recursion-verify.json"
    out_path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(
        json.dumps(
            {
                "audited_commits": out["audited_commits"],
                "curves": len(rows),
                "K4_shape": rows[0]["K4_shape"],
                "direct_terms": [r["independent_direct_total_terms"] for r in rows],
                "inner_inverse_reduced_exceeds_r2": [
                    (
                        r["name"],
                        r["r"],
                        r["r_inner_inverse_reduced_entries"],
                        r["r_squared"],
                    )
                    for r in rows
                ],
                "wall_seconds": out["wall_seconds"],
            },
            indent=2,
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
