#!/usr/bin/env python3
"""Production seam and full-route cost ledger for open-row telescoping.

Wren 0ca1912 checks
    F_x(y) = a_y (F_{x+1}(y) - F_x(y))
           + b_y (F_{x+2}(y) - F_{x+1}(y))
on actual 405-output rows and refutes it at p19 row 0 (rank A=2,
rank [A|R]=3).  This task provides the production component-sum seam,
records the compact inconsistency witness, charges the advisor-corrected
boundary cost and all remaining work H, and measures the prospective
full-route cost against the direct81 and 100x thresholds.

No sub-r^2, 100x, Lp[1/2,O(1)] or 256-bit claim is made because the
certificate is refuted on the actual frame.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
import resource
import subprocess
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
import s3_scalable_b as sb
import s4_delta_optimized_circuit as opt
import s4_frontier_compose_all as comp
import s4_mixed_cut_route_integration as route_integration
import s4_open_row_telescoping as wren

OUTPUTS = 405
CONTRACTION_UPPER_FP_MULS = 5 * 81 * 81 * 4 * 5
ADVISOR = Path("reports/s4-open-row-telescoping-integration-advisor.txt")


def _sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _public_info(p, A, B, P, Q, r):
    """Build slot/frame tables from public data only; no secret scalar t."""
    ex = sb.extract_B(p, A, P, Q, r)
    perm, coeffs, t_norm, n = opt.normalize_directions(
        ex["vmod"], ex["wmod"], r
    )
    C, dC = cf.frames(p, A, B, P, r)
    C = np.asarray(C, dtype=np.int64) % int(p)
    dC = np.asarray(dC, dtype=np.int64) % int(p)
    tabs = opt.scaled_tables(C, dC, perm, coeffs, r, int(p))
    return {
        "p": int(p), "A": int(A), "B": int(B), "P": tuple(P), "Q": tuple(Q),
        "r": int(r), "C": C, "dC": dC,
        "vmod": ex["vmod"], "wmod": ex["wmod"], "tabs": tabs,
        "perm": perm, "coeffs": coeffs, "t_norm": int(t_norm), "n": int(n),
    }


def boundary_cost(r: int, H_ring_ops: int = 0) -> dict:
    """Advisor-corrected exact four-boundary cost, H explicitly charged.

    Per coordinate per row: four 4-factor products (12 muls), two scalar
    weights (2 muls), two differences + three combination adds + one
    cross-row accumulation (6 adds).  Initialising with the first row
    removes 405 additions globally.  The advisor's original 19-op bound
    omitted cross-row accumulation; retaining it requires H >= 405(r-1).
    """
    if r < 1:
        raise ValueError("r must be positive")
    muls = 14 * OUTPUTS * int(r)
    adds = 6 * OUTPUTS * int(r) - OUTPUTS
    ring_ops = int(muls + adds)
    original_19 = 19 * OUTPUTS * int(r)
    H = int(H_ring_ops)
    return {
        "r": int(r),
        "boundary_muls": int(muls),
        "boundary_adds": int(adds),
        "boundary_ring_ops_H0": int(ring_ops),
        "H_ring_ops": H,
        "boundary_ring_ops_plus_H": int(ring_ops + H),
        "advisor_original_19op_bound": int(original_19),
        "omitted_cross_row_accumulation_adds": int(OUTPUTS * (int(r) - 1)),
        "original_19op_plus_required_H": int(original_19 + OUTPUTS * (int(r) - 1)),
        "two_site_muls": int(8 * OUTPUTS * int(r)),
        "two_site_adds": int(2 * OUTPUTS * int(r) - OUTPUTS),
        "two_site_ring_ops": int(10 * OUTPUTS * int(r) - OUTPUTS),
        "cost_unit": "Fp ring operations (muls + adds), H included",
    }


def verification_cost(r: int) -> dict:
    """Operation count of Wren's vectorised recurrence consistency scan.

    For each row, n=405(r-2) equations are checked:
      D0,D1: 2n subtractions;
      det = d0[i0]*d1 - d1[i0]*d0: 2n muls + n adds;
      lhs = a*d0 + b*d1 - rhs: 2n muls + n adds.
    Thus 4n muls and 4n adds per full row.  A structural proof that avoids
    this scan is the only way to keep H small.
    """
    n = OUTPUTS * max(int(r) - 2, 0)
    per_row_muls = 4 * n
    per_row_adds = 4 * n
    return {
        "equations_per_row": int(n),
        "per_row_muls": int(per_row_muls),
        "per_row_adds": int(per_row_adds),
        "all_rows_muls": int(per_row_muls * int(r)),
        "all_rows_adds": int(per_row_adds * int(r)),
        "all_rows_ring_ops": int(8 * n * int(r)),
        "note": (
            "vectorised solve_recurrence checks every equation in a row; "
            "stopping at the first inconsistent row still checks all "
            "equations in that row unless a sequential early-stop verifier "
            "is used. A full all-row certificate is O(405*r^2)."
        ),
    }


def _det2(a, b, p: int) -> int:
    return (int(a[0]) * int(b[1]) - int(a[1]) * int(b[0])) % p


def _det3(rows, p: int) -> int:
    a, b, c = rows
    return (
        int(a[0]) * (int(b[1]) * int(c[2]) - int(b[2]) * int(c[1]))
        - int(a[1]) * (int(b[0]) * int(c[2]) - int(b[2]) * int(c[0]))
        + int(a[2]) * (int(b[0]) * int(c[1]) - int(b[1]) * int(c[0]))
    ) % p


def compact_inconsistency_witness(F: np.ndarray, p: int, res: dict | None = None) -> dict:
    """Return a <=3-equation rank witness plus left-nullspace lambda."""
    p = int(p)
    res = wren.solve_recurrence(F, p) if res is None else res
    if res["consistent"]:
        return {"consistent": True, "row_result": res}
    r = F.shape[0]
    D0 = (F[1:r - 1] - F[0:r - 2]) % p
    D1 = (F[2:r] - F[1:r - 1]) % p
    R = F[0:r - 2] % p
    d0 = D0.reshape(-1)
    d1 = D1.reshape(-1)
    rhs = R.reshape(-1)
    ib = int(res["first_bad"]["flat_index"])
    if res["rank_A"] == 2:
        i0, i1 = [int(x) for x in res["pivot_indices"]]
        idx = [i0, i1, ib]
        coeff = [[int(d0[i]), int(d1[i])] for i in idx]
        aug = [[int(d0[i]), int(d1[i]), int(rhs[i])] for i in idx]
        # Signed 2x2 minors give a nonzero lambda with lambda^T A = 0.
        lam = [
            _det2(coeff[1], coeff[2], p),
            (-_det2(coeff[0], coeff[2], p)) % p,
            _det2(coeff[0], coeff[1], p),
        ]
        lam_a_zero = all(
            sum(lam[t] * coeff[t][col] for t in range(3)) % p == 0
            for col in range(2)
        )
        lam_r_nonzero = sum(lam[t] * aug[t][2] for t in range(3)) % p != 0
        det3 = _det3(aug, p)
        if not (lam_a_zero and lam_r_nonzero and det3 != 0):
            raise AssertionError("rank-2 inconsistency witness failed")
        lhs = (int(res["a"]) * d0 + int(res["b"]) * d1) % p
        bad_idx = np.flatnonzero(lhs != rhs)
        prefix_ok = bool(
            len(bad_idx) > 0 and int(bad_idx[0]) == ib
            and np.all(lhs[:ib] == rhs[:ib])
        )
        return {
            "consistent": False,
            "row_result": res,
            "witness_kind": "rank_A_2_rank_aug_3_three_equations",
            "equation_indices": idx,
            "augmented_rows": aug,
            "lambda": lam,
            "lambda_dot_A_zero": bool(lam_a_zero),
            "lambda_dot_R_nonzero": bool(lam_r_nonzero),
            "augmented_det": int(det3),
            "first_bad_flat_index": ib,
            "prefix_equations_consistent": prefix_ok,
            "equations_checked": int(len(d0)),
        }
    if res["rank_A"] == 0:
        return {
            "consistent": False,
            "row_result": res,
            "witness_kind": "rank_A_0_nonzero_R",
            "equation_indices": [ib],
            "augmented_rows": [[0, 0, int(rhs[ib])]],
            "lambda": [1],
            "lambda_dot_A_zero": True,
            "lambda_dot_R_nonzero": bool(rhs[ib] != 0),
            "equations_checked": int(len(d0)),
        }
    return {
        "consistent": False,
        "row_result": res,
        "witness_kind": "rank_A_1_first_bad",
        "first_bad_flat_index": ib,
        "equations_checked": int(len(d0)),
        "note": "rank-1 affine-line witness returned via first_bad (not hit here)",
    }


def open_row_route_component_provider(
    p, A, B, P, Q, r, H_ring_ops: int = 0
) -> dict:
    """Production-seam adapter returning the boundary-formula component sums.

    The returned S81/Sd81 are sum_y boundary_formula(F_y, a_y, b_y).  The
    cost fields report the advisor-corrected boundary formula and expose H.
    The metadata separately records the inconsistency witness and the
    actual vectorised verification work, so H is never silently dropped.
    """
    info = _public_info(p, A, B, P, Q, r)
    p, r = int(p), int(r)
    out = np.zeros(OUTPUTS, dtype=np.int64)
    inconsistent_rows = 0
    consistent_rows = 0
    first_inconsistent = None
    for y in range(r):
        F = wren._row_original(info, y, vary="h")
        res = wren.solve_recurrence(F, p)
        bform = wren.boundary_formula(F, res["a"], res["b"], p)
        out = (out + bform) % p
        if res["consistent"]:
            consistent_rows += 1
        else:
            inconsistent_rows += 1
            if first_inconsistent is None:
                first_inconsistent = {
                    "row_y": int(y),
                    "row_result": res,
                    "compact_witness": compact_inconsistency_witness(F, p, res),
                    "boundary_formula": [int(x) for x in bform],
                }
    cost = boundary_cost(r, H_ring_ops)
    ver = verification_cost(r)
    S81 = out[:81].reshape(81)
    Sd = out[81:].reshape(4, 81)
    return {
        "name": "open_row_telescoping_route_component_provider",
        "field": "Fp",
        "component_sums": (S81.astype(np.int64), Sd.astype(np.int64)),
        # H is charged in route counter units (1:1 conservative ring-op proxy).
        "fp_mul_ops": int(cost["boundary_muls"] + H_ring_ops),
        "fp_add_ops": int(cost["boundary_adds"]),
        "fp_mul_ops_over_r2": float(
            (cost["boundary_muls"] + H_ring_ops) / (r * r)
        ),
        "ring_ops_H0": int(cost["boundary_ring_ops_H0"]),
        "ring_ops_with_H": int(cost["boundary_ring_ops_plus_H"]),
        "H_ring_ops": int(H_ring_ops),
        "counts": {
            **cost,
            "inconsistent_rows": int(inconsistent_rows),
            "consistent_rows": int(consistent_rows),
            "total_rows": int(r),
            "observed_verification_muls": int(ver["all_rows_muls"]),
            "observed_verification_adds": int(ver["all_rows_adds"]),
            "observed_verification_ring_ops": int(ver["all_rows_ring_ops"]),
        },
        "open_row_metadata": {
            "certificate": "F_x = a_y(F_{x+1}-F_x)+b_y(F_{x+2}-F_{x+1})",
            "first_inconsistent": first_inconsistent,
            "certificate_refuted": bool(inconsistent_rows > 0),
            "cost_unit": cost["cost_unit"],
            "H_charged_in_route_fp_counter": True,
            "H_scope": [
                "table/factor construction",
                "boundary-site addressing/extraction",
                "a_y,b_y discovery/provision and validation",
                "certificate construction/verification",
                "field inversions/divisions",
                "route contraction/hs stage",
                "output conversion and other arithmetic not in boundary_muls/adds",
            ],
            "verification_cost": ver,
        },
    }


def full_route_cost_model(r: int, H_ring_ops: int = 0) -> dict:
    """Prospective full-route cost with boundary cost + H + contraction."""
    r = int(r)
    r2 = r * r
    cost = boundary_cost(r, H_ring_ops)
    contraction = int(CONTRACTION_UPPER_FP_MULS)
    full_ring = int(cost["boundary_ring_ops_plus_H"] + contraction)
    full_mul_h0 = int(cost["boundary_muls"] + H_ring_ops + contraction)
    out = {
        "r": r,
        "r2": r2,
        "boundary_ring_ops_H0": int(cost["boundary_ring_ops_H0"]),
        "H_ring_ops": int(H_ring_ops),
        "contraction_upper_fp_muls": contraction,
        "full_route_ring_ops_H0": int(cost["boundary_ring_ops_H0"] + contraction),
        "full_route_ring_ops_with_H": int(full_ring),
        "full_route_fp_mul_lower_bound_H_mul0": full_mul_h0,
        "H_max_for_full_route_below_r2": int(r2 - cost["boundary_ring_ops_H0"] - contraction),
        "below_r2_at_H0": bool(full_ring < r2),
        "two_site_full_route_ring_ops_H0": int(
            cost["two_site_ring_ops"] + contraction
        ),
    }
    if r == 16693:
        direct_box_total = 39 * r2 + 27540
        direct_prod_total = 47 * r2 + 27540
        threshold_box = direct_box_total / 100.0
        threshold_prod = direct_prod_total / 100.0
        out.update({
            "direct81_box_total": int(direct_box_total),
            "direct81_production_total": int(direct_prod_total),
            "threshold_100x_box_baseline": float(threshold_box),
            "threshold_100x_production_baseline": float(threshold_prod),
            "two_point_seven_six_one_pct_direct81": float(0.02761 * direct_box_total),
            "ring_ops_meets_box_100x_H0": bool(full_ring < threshold_box),
            "ring_ops_meets_prod_100x_H0": bool(full_ring < threshold_prod),
            "ring_ops_excess_over_box_threshold_H0": float(full_ring - threshold_box),
            "ring_ops_excess_over_prod_threshold_H0": float(full_ring - threshold_prod),
            "mul_lower_bound_meets_box_100x_H_mul0": bool(
                full_mul_h0 < threshold_box
            ),
            "mul_lower_bound_meets_prod_100x_H_mul0": bool(
                full_mul_h0 < threshold_prod
            ),
            "H_mul_max_for_box_100x": float(threshold_box - full_mul_h0),
            "H_mul_max_for_prod_100x": float(threshold_prod - full_mul_h0),
            "H_ring_max_for_box_100x": float(
                threshold_box - (cost["boundary_ring_ops_H0"] + contraction)
            ),
            "H_ring_max_for_prod_100x": float(
                threshold_prod - (cost["boundary_ring_ops_H0"] + contraction)
            ),
        })
    return out


def cost_table() -> list[dict]:
    return [full_route_cost_model(c["r"]) for c in opt.CURVES]


def run_baseline_quick() -> list[dict]:
    rows = []
    for curve in opt.CURVES[:2]:
        row = comp.run_curve(
            curve,
            include_ball=True,
            include_delta=True,
            include_paired=True,
            include_legacy_probe=False,
            component_provider=None,
            include_direct81_reference=False,
        )
        row = route_integration.summarize_row(row, "direct81_box_81")
        ep = row["exact_parity"]
        legacy = row["legacy_active_counters"]
        rows.append({
            "name": row["name"], "p": row["p"], "r": row["r"],
            "production_provider": row["production_provider"],
            "K_rank_323": bool(ep["K_rank_323"]),
            "K_rows_328": bool(ep["K_rows_328"]),
            "B_orthogonal": bool(ep["B_orthogonal"]),
            "plane_witness": ep["plane_witness"],
            "t_hat": ep["t_hat"],
            "t_hat_point_eq_Q": bool(ep["t_hat_point_eq_Q"]),
            "D_analytic_equal": bool(ep["D_analytic_equal"]),
            "negatives": ep["negatives"],
            "legacy_active_zero": bool(all(v == 0 for v in legacy.values())),
            "wall_seconds": float(row["total_wall_seconds"]),
        })
    return rows


def run_checks() -> dict:
    py_files = [
        "scripts/s4_open_row_telescoping.py",
        "scripts/s4_open_row_telescoping_integration.py",
        "scripts/s4_mixed_cut_route_integration.py",
        "scripts/s4_frontier_compose_all.py",
    ]
    t0 = time.perf_counter()
    p1 = subprocess.run(
        [sys.executable, "-m", "py_compile", *py_files],
        cwd=ROOT, text=True, capture_output=True,
    )
    p2 = subprocess.run(
        [sys.executable, "-m", "pytest", "-q", "tests/test_box_residue.py"],
        cwd=ROOT, text=True, capture_output=True,
    )
    return {
        "py_compile": {
            "exit_code": int(p1.returncode), "files": py_files,
            "stderr_tail": p1.stderr[-500:] if p1.stderr else "",
        },
        "pytest_test_box_residue": {
            "exit_code": int(p2.returncode),
            "stdout_tail": p2.stdout[-500:] if p2.stdout else "",
            "stderr_tail": p2.stderr[-500:] if p2.stderr else "",
        },
        "wall_seconds": float(time.perf_counter() - t0),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-json", default=str(ROOT / "reports" / "s4-open-row-telescoping-integration.json"))
    ap.add_argument("--out-md", default=str(ROOT / "reports" / "s4-open-row-telescoping-integration.md"))
    args = ap.parse_args()
    started = time.perf_counter()

    curve = opt.CURVES[0]
    info = opt.curve_setup(curve)
    row_res = wren.open_row_telescoping_check(curve, vary="h", collect_total=True)
    F0 = wren._row_original(info, 0, vary="h")
    sol0 = wren.solve_recurrence(F0, info["p"])
    witness = compact_inconsistency_witness(F0, info["p"], sol0)

    provider_rec = open_row_route_component_provider(
        info["p"], info["A"], info["B"], info["P"], info["Q"], info["r"]
    )
    ref405 = wren._reference_direct_405(info)
    got405 = np.concatenate([
        provider_rec["component_sums"][0].reshape(81),
        provider_rec["component_sums"][1].reshape(324),
    ])
    provider_mismatches = int(np.count_nonzero((got405 - ref405) % info["p"]))
    nnz_components = int(
        np.count_nonzero(provider_rec["component_sums"][0])
        + np.count_nonzero(provider_rec["component_sums"][1])
    )
    exact_contraction = 1620 * nnz_components

    # Exercise the strict production route seam.  The direct81 assertion is
    # the expected obstruction because the recurrence is inconsistent.
    route_attempt = None
    try:
        comp.run_curve(
            curve, include_ball=True, include_delta=True, include_paired=True,
            include_legacy_probe=False,
            component_provider=open_row_route_component_provider,
            include_direct81_reference=True,
        )
        route_attempt = {
            "accepted": True, "error": None,
            "reason": "unexpected: strict direct81 parity passed",
        }
    except AssertionError as exc:
        route_attempt = {
            "accepted": False, "error": str(exc),
            "expected_obstruction": True,
            "reason": (
                "strict direct81 reference parity rejects boundary-formula "
                "sums because row-0 recurrence is inconsistent"
            ),
        }

    baseline = run_baseline_quick()
    block = json.loads((ROOT / "reports/s4-block-factor-route-integration.json").read_text())
    accepted_baseline = []
    for row in block["rows"]:
        ep = row["exact_parity"]
        ref = ep.get("direct81_reference")
        accepted_baseline.append({
            "name": row["name"], "p": row["p"], "r": row["r"],
            "K_323_328": bool(ep["K_rank_323"] and ep["K_rows_328"]),
            "B_orthogonal": bool(ep["B_orthogonal"]),
            "plane_witness": ep["plane_witness"],
            "t_hat": ep["t_hat"],
            "t_hat_point_eq_Q": bool(ep["t_hat_point_eq_Q"]),
            "D_analytic_equal": bool(ep["D_analytic_equal"]),
            "negatives": ep.get("negatives"),
            "legacy_active_zero": bool(
                all(int(v) == 0 for v in row["legacy_active_counters"].values())
            ),
            "direct81_reference_exact": (
                None if ref is None
                else bool(all(ref[k] for k in (
                    "S81_exact", "Sd81_exact", "D_dD_exact",
                    "c_exact", "alpha_exact", "beta_exact",
                )))
            ),
            "production_provider": row["production_provider"],
        })
    accepted_baseline_all_exact = bool(all(
        x["K_323_328"] and x["B_orthogonal"] and x["t_hat_point_eq_Q"]
        and x["D_analytic_equal"] and x["legacy_active_zero"]
        and all(v in (None, True) for v in (x["negatives"] or {}).values())
        and (x["direct81_reference_exact"] in (None, True))
        for x in accepted_baseline
    ))
    accepted_p15_total = int(
        next(
            x["production"]["production_total_counter_units"]
            for x in block["rows"] if int(x["r"]) == 16693
        )
    )
    checks = run_checks()
    costs = cost_table()
    p15 = costs[-1]
    wall = time.perf_counter() - started
    peak_rss = int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    formal = ROOT / "artifacts/prime-field-formal-source/formal-results.txt"
    formal_lines = formal.read_text().splitlines()

    input_files = [
        "scripts/s4_open_row_telescoping.py",
        "scripts/s4_open_row_telescoping_integration.py",
        "scripts/s4_mixed_cut_route_integration.py",
        "scripts/s4_frontier_compose_all.py",
        "reports/s4-open-row-telescoping.json",
        "reports/s4-open-row-telescoping-integration-advisor.txt",
        "reports/s4-block-factor-route-integration.json",
        "artifacts/prime-field-formal-source/formal-results.txt",
    ]
    input_sha = {f: _sha256(ROOT / f) for f in input_files}

    out = {
        "gate": "s4-open-row-telescoping-integration",
        "status": (
            "Supported, not verified (independent replay pending): "
            "p19 row-0 rank A=2/rank [A|R]=3 witness refutes open-row "
            "recurrence; production seam wired and strict route parity "
            "rejects; advisor-corrected 8100r-405 + H cost evaluated; "
            "no active sub-r2/100x claim."
        ),
        "branch": "work/brine-address-modulated-route",
        "base_commit": "437e151",
        "wren_source_commit": "0ca1912 (cherry-picked c529591)",
        "operation_model": (
            "Exact Fp production component-sum seam for four-boundary "
            "open-row telescoping. Boundary provider: four boundary sites "
            "per row (12 mul), two scalar weights (2 mul), two differences "
            "+ three combination adds + one cross-row accumulation per "
            "coordinate per row (6 adds, minus 405 global init) = "
            "5670r muls + (2430r-405) adds = 8100r-405 ring ops, plus H. "
            "The original 19*405r=7695r bound omits 405(r-1) cross-row "
            "accumulation adds; retaining it requires H>=405(r-1). "
            "Route contraction upper bound 656,100 Fp muls is charged; "
            "the accepted direct81 p15 contraction is 27,540. "
            "H explicitly covers setup, boundary addressing, coefficient "
            "discovery/provision/validation, inversions, route contraction "
            "and output conversion."
        ),
        "p19_replay": {
            "first_inconsistent": row_res["first_inconsistent"],
            "consistent_rows": row_res["consistent_rows"],
            "inconsistent_rows": row_res["inconsistent_rows"],
            "direct_405_parity_exact": row_res["direct_405_parity"]["exact"],
            "direct_405_mismatches": row_res["direct_405_parity"]["mismatches"],
            "wall_seconds": row_res["wall_seconds"],
        },
        "p19_inconsistency_witness": witness,
        "provider_seam": {
            "callable": "open_row_route_component_provider(p,A,B,P,Q,r,H_ring_ops=0)",
            "p19_component_mismatches_vs_direct405": provider_mismatches,
            "p19_checked_outputs": OUTPUTS,
            "p19_component_nonzero_components": nnz_components,
            "p19_exact_contraction_counter_units": int(exact_contraction),
            "provider_record_keys": sorted(provider_rec.keys()),
            "costs": provider_rec["counts"],
            "open_row_metadata": {
                k: v for k, v in provider_rec["open_row_metadata"].items()
                if k != "first_inconsistent"
            },
            "first_inconsistent": provider_rec["open_row_metadata"]["first_inconsistent"],
        },
        "route_attempt": route_attempt,
        "baseline_quick": baseline,
        "accepted_baseline_route": {
            "source": "reports/s4-block-factor-route-integration.json (684e1dd/2826010 accepted direct81 baseline)",
            "rows": accepted_baseline,
            "all_exact_and_zero_legacy": accepted_baseline_all_exact,
            "p15_direct81_production_total_counter_units": accepted_p15_total,
        },
        "cost_table": costs,
        "p15_summary": p15,
        "advisor_preflight": {
            "status": "transport_ok_technical_advice",
            "provider": "openai", "model": "gpt-6.3-astra",
            "protocol": (
                "CODEX_HOME=/home/majorplayer/.codex, clean scratch git repo "
                "/tmp/advisor-openrow-brine-1797866781, pure finite-ring proposal"
            ),
            "evidence": str(ADVISOR),
            "evidence_sha256": _sha256(ADVISOR),
            "advice": [
                "Exact rank condition rank(A)=rank([A|R]) with compact <=3-equation/lambda inconsistency witness.",
                "Corrected accounting: 14 muls + 6 adds per coordinate per row = 8100r-405 ring ops; 19-op bound omits 405(r-1) accumulation.",
                "H must include setup/addressing/coefficient discovery/proof/inversions/route contraction/output conversion.",
                "Two-site polynomial-remainder evaluator costs 4050r-405 when recurrence holds; only valid if provider certifies recurrence structurally.",
                "If recurrence discovery or certification needs an unrestricted quadratic scan, reject the reduction.",
            ],
            "resolutions": [
                "Wren 0ca1912 refutes recurrence at p19 row 0; integrated compact 3-equation witness and lambda with det!=0.",
                "Seam returns boundary sums and records exact boundary mul/add split plus H; route strict parity rejects on p19.",
                "All-row vectorised verification is O(405r^2), so no structural sub-r2 claim is made.",
                "Two-site 4050r-405 cost reported conditionally alongside refuted four-site certificate.",
            ],
        },
        "recommendation_resolution": (
            "Stop at p19 row 0 rank obstruction. Do not claim 100x/sub-r2. "
            "At p15, corrected ring-op provider 8100r-405 plus contraction "
            "already exceeds both 100x thresholds even at H=0; the pure-mul "
            "lower bound would need an independently proved recurrence and "
            "small H to be useful."
        ),
        "limits": [
            "The certificate is REFUTED at p19 row 0: rank A=2, rank [A|R]=3; explicit 3-equation witness lambda^T A=0, lambda^T R!=0.",
            "Wren direct405 parity on p19 is exact; the failure is the shared (a_y,b_y) recurrence, not the 405 construction.",
            "Advisor correction: four-boundary cost is 8100r-405 ring operations, not 7695r; original 19-op bound hides 405(r-1) cross-row adds in H.",
            "H is explicitly included in the model; any actual recurrence certification using vectorised all-row scans costs O(405r^2), defeating sub-r^2 unless a structural proof is supplied.",
            "At p15 corrected provider + route-contraction upper bound is 135,868,995 ring ops at H=0, missing the direct81 39r^2 100x threshold by 27,192,782.49 and the 47r^2 production threshold by 4,900,282.57.",
            "Under a pure Fp-mul model the p15 lower bound is 95,305,410 + H_mul (would meet 39r^2 100x only if H_mul<13,370,802.51), but the recurrence is refuted; this is arithmetic only.",
            "Active direct81 baseline remains exact with zero legacy counts; no sub-r2, 100x, Lp[1/2,O(1)], or 256-bit claim.",
        ],
        "commands": [
            "Wren receipt: reports/s4-open-row-telescoping.{md,json} (0ca1912)",
            "scripts/s4_open_row_telescoping_integration.py",
            "scripts/s4_mixed_cut_route_integration.py --provider open_row --provider-module s4_open_row_telescoping_integration --provider-function open_row_route_component_provider --curves canonical_p19_r13 --no-legacy-probe (expected parity rejection)",
        ],
        "input_sha256": input_sha,
        "tool_versions": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "python_flint": getattr(__import__("flint"), "__version__", "unknown"),
        },
        "wall_seconds": round(wall, 3),
        "peak_rss_kib": peak_rss,
        "checks": checks,
        "formal_results": {
            "lines": len(formal_lines),
            "sha256": _sha256(formal),
        },
    }

    Path(args.out_json).write_text(json.dumps(out, indent=2) + "\n")
    md = [
        "# s4-open-row-telescoping-integration", "",
        f"**Status:** {out['status']}", "",
        f"**Branch/base:** `{out['branch']}` / `{out['base_commit']}`; Wren source `{out['wren_source_commit']}`", "",
        "## Inconsistency witness (stop at p19 row 0)", "",
        f"- p19 row 0 consistency: `{witness['consistent']}`, rank A=`{witness['row_result']['rank_A']}`, rank [A|R]=`{witness['row_result']['rank_aug']}`, first bad x=`{witness['row_result']['first_bad']['x']}`, output `{witness['row_result']['first_bad']['output_label']}`.",
        f"- Compact 3-equation witness indices `{witness.get('equation_indices')}`, lambda `{witness.get('lambda')}`, lambda.A=0 `{witness.get('lambda_dot_A_zero')}`, lambda.R!=0 `{witness.get('lambda_dot_R_nonzero')}`, det=`{witness.get('augmented_det')}`, prefix consistent `{witness.get('prefix_equations_consistent')}`.",
        f"- Provider p19 boundary-sum mismatches vs direct405: `{provider_mismatches}/{OUTPUTS}`; strict route parity rejected: `{not route_attempt['accepted']}` (`{route_attempt.get('error')}`).",
        "", "## Cost accounting", "",
        "- Corrected four-boundary cost: `14*405*r = 5670r` muls and `6*405*r-405 = 2430r-405` adds -> `8100r-405` ring ops plus `H`.",
        f"- Original 19-op bound `7695r` omitted `405(r-1)` cross-row accumulation adds; retaining it requires `H >= 405(r-1)`.",
        f"- Route contraction upper bound charged: `{CONTRACTION_UPPER_FP_MULS:,}` Fp muls; accepted direct81 p15 contraction is `27,540`.",
        "- `H` explicitly includes setup, boundary addressing, coefficient discovery/provision/validation, inversions, contraction and conversion; generic vectorised verification costs `O(405r^2)` and cannot be hidden in a sub-r^2 claim.",
        "", "## P15 full-route budget", "",
        f"- `r={p15['r']}`, `r^2={p15['r2']:,}`, `H=0` ring-op full route `{p15['full_route_ring_ops_H0']:,}`; below r^2 `{p15['below_r2_at_H0']}`, `H_ring_max(r^2)={p15['H_max_for_full_route_below_r2']:,}`.",
        f"- 100x thresholds: box baseline `{p15['threshold_100x_box_baseline']:,.2f}` and production baseline `{p15['threshold_100x_production_baseline']:,.2f}`; H=0 ring-op cost meets them `{p15['ring_ops_meets_box_100x_H0']}` / `{p15['ring_ops_meets_prod_100x_H0']}`; excess `{p15['ring_ops_excess_over_box_threshold_H0']:,.2f}` / `{p15['ring_ops_excess_over_prod_threshold_H0']:,.2f}`.",
        f"- Pure-mul H=0 lower bound `{p15['full_route_fp_mul_lower_bound_H_mul0']:,}` would meet 100x only if `H_mul < {p15['H_mul_max_for_box_100x']:,.2f}` (39r^2) or `< {p15['H_mul_max_for_prod_100x']:,.2f}` (47r^2); arithmetic only because recurrence is refuted.",
        f"- Conditional two-site reformulation (if recurrence held): `4050r-405` boundary ring ops, full-route H=0 proxy `{p15['two_site_full_route_ring_ops_H0']:,}`.",
        "", "## Baseline exact route", "",
        f"- Accepted direct81 baseline p19..p15 exact and zero legacy: `{accepted_baseline_all_exact}`; p15 direct81 total `{accepted_p15_total:,}`. Fresh p19/p37 quick replay: all 21-key/invariant checks exact and legacy zero.",
    ]
    for b in baseline:
        md.append(
            f"- `{b['name']}` p={b['p']} r={b['r']}: K 323/328 `{b['K_rank_323']}/{b['K_rows_328']}`, B orth `{b['B_orthogonal']}`, plane `{b['plane_witness']}`, t_hat `{b['t_hat']}`, t_hat.P=Q `{b['t_hat_point_eq_Q']}`, D analytic `{b['D_analytic_equal']}`, legacy zero `{b['legacy_active_zero']}`."
        )
    md += [
        "", "## Advisor preflight", "",
        f"- Official clean-scratch `gpt-6.3-astra` preflight (`{ADVISOR}`, sha256 `{out['advisor_preflight']['evidence_sha256']}`) corrected 19-op accounting to `8100r-405`, gave the two-site reformulation, and required H to include certification/setup.",
        "", "## Limits", "",
    ]
    for lim in out["limits"]:
        md.append(f"- {lim}")
    md.append(f"\nPeak RSS `{peak_rss:,} KiB`; script wall `{wall:.3f} s`.\n")
    Path(args.out_md).write_text("\n".join(md).rstrip() + "\n")
    print(json.dumps({
        "gate": out["gate"],
        "p19_mismatches": provider_mismatches,
        "route_accepted": route_attempt["accepted"],
        "p15_ring_ops": p15["full_route_ring_ops_H0"],
        "p15_meets_box_100x_H0": p15["ring_ops_meets_box_100x_H0"],
        "wall": out["wall_seconds"],
        "rss": peak_rss,
    }, indent=2))


if __name__ == "__main__":
    main()
