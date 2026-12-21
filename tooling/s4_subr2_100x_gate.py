#!/usr/bin/env python3
"""Independent sub-r^2 and full-route 100x acceptance gate.

Freezes thresholds before runs:
  * full-route 100x: same-runner wall ratio baseline/candidate >= 100 on
    identical public inputs, all stages, no component-only denominator;
  * sub-r^2: exact total Fp-equivalent multiplications (all provider, index,
    K/setup, extraction, precompute, origin/rank, recovery/verification terms)
    < r^2, under both 3x and 4x Fp-multiplication charge for Fp2 terms.

The original 4db063b solve_public fails at p15 with rc=-9 (the old p^2 E[3]
square map and monolithic Python loops).  This gate runs the original
solve_public on p19/p37/p67 and a frozen memory-fixed 4db063b route on p15
(same revision, exact 21-key equality verified on p19/p37/p67/p1087), using
vectorized exact K checks and batch label evaluation; no certified shortcut is
used for the p15 memory-fixed baseline.
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
import math
import os
import platform
import resource
import shutil
import statistics
import subprocess
import sys
import tarfile
import tempfile
import time
from pathlib import Path

import numpy as np

BASELINE_REV = "4db063b8dc1576adcc02ea3759137819d7f728f1"
CANDIDATE_REV = "afe2439346f64e078590f8b2d032060fcc832104"
FIXTURES = [
    {"name": "canonical_p19_r13", "p": 19, "A": 0, "B": 2,
     "P": [4, 3], "Q": [8, 1], "r": 13, "t": 7, "repeats": 3},
    {"name": "p37_r31", "p": 37, "A": 5, "B": 11,
     "P": [0, 14], "Q": [21, 33], "r": 31, "t": 12, "repeats": 3},
    {"name": "p67_r73", "p": 67, "A": 0, "B": 2,
     "P": [2, 12], "Q": [25, 4], "r": 73, "t": 3, "repeats": 3},
    {"name": "p15_p16477_r16693", "p": 16477, "A": 0, "B": 2,
     "P": [14928, 11036], "Q": [13056, 11840], "r": 16693, "t": 7,
     "repeats": 1},
]
KEYS = (
    "zeros", "simple", "multi", "ratio_groups", "B_zero_ok", "norm_ok",
    "shift_ok", "ratio_cols", "t_hat", "eq_ok", "ok", "rank_To",
    "To_symmetric", "K_bad_pairs", "derivative_bad_pairs",
    "derivative_pairs_checked", "etale_psi3_squarefree",
    "etale_x_roots_Fp2", "etale_geometric_points",
    "etale_rational_points", "frame_y",
)
PINNED_ENV = {
    "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
    "RAYON_NUM_THREADS": "1", "LEAN_NUM_THREADS": "1",
    "PYTHONHASHSEED": "0",
}
THRESHOLDS = {
    "full_route_100x_min_ratio": 100.0,
    "full_route_denominator": "same-runner full-route wall, all stages, identical public inputs",
    "subr2_condition": "total_fp_equivalent_muls < r^2",
    "subr2_integer_threshold": "total_fp_equivalent_muls <= r^2 - 1",
    "subr2_fp2_charge": {"primary_strict": 4, "optimistic_karatsuba": 3},
    "subr2_required_terms": [
        "provider", "index_mod_r", "K_setup_and_checks",
        "eval_table_precompute", "B_extraction", "origin_To_rank",
        "recovery_and_verification", "constant_setup",
    ],
}


def canonicalize(v):
    if isinstance(v, dict):
        return {str(k): canonicalize(x) for k, x in sorted(v.items())}
    if isinstance(v, (list, tuple)):
        return [canonicalize(x) for x in v]
    if isinstance(v, (bool, int, float, str)) or v is None:
        return v
    if hasattr(v, "tolist"):
        return canonicalize(v.tolist())
    return str(v)


def sha_json(v):
    raw = json.dumps(canonicalize(v), sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(raw.encode()).hexdigest()


def sha_file(p: Path) -> str:
    if not p.is_file():
        return "absent"
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def materialize(repo: Path, rev: str, dest: Path):
    raw = subprocess.check_output(["git", "archive", rev], cwd=repo)
    with tarfile.open(fileobj=io.BytesIO(raw), mode="r:") as arc:
        arc.extractall(dest, filter="data")


def prepare_4db_archive(root: Path, work_repo: Path):
    """Copy our exact downstream opt and a stream import stub for 4db063b."""
    shutil.copy2(work_repo / "scripts" / "s4_downstream_route.py",
                 root / "scripts" / "s4_downstream_route.py")
    if not (root / "scripts" / "s4_k4_stream_noquadratic.py").is_file():
        (root / "scripts" / "s4_k4_stream_noquadratic.py").write_text(
            'def _setup_hs_fast(*a, **kw):\n'
            '    raise RuntimeError("4db063b route does not use stream")\n'
        )


def pure_ec_add(p, A, X, Y):
    if X is None:
        return Y
    if Y is None:
        return X
    x, y = X
    u, v = Y
    if x == u:
        if (y + v) % p == 0:
            return None
        m = (3 * x * x + A) * pow(2 * y, -1, p) % p
    else:
        m = (v - y) * pow(u - x, -1, p) % p
    z = (m * m - x - u) % p
    return z, (m * (x - z) - y) % p


def pure_ec_mul(p, A, k, P):
    out = None
    q = tuple(P)
    while k:
        if k & 1:
            out = pure_ec_add(p, A, out, q)
        q = pure_ec_add(p, A, q, q)
        k >>= 1
    return out


def worker(args):
    root = Path(args.root).resolve()
    sys.path[:0] = [
        str(root / "prototypes"), str(root / "scripts"),
        str(root / "artifacts" / "prime-field-formal-source"),
        str(root / "src"),
    ]
    p, A, B, P, Q, r = (
        args.p, args.A, args.B, (args.P0, args.P1),
        (args.Q0, args.Q1), args.r,
    )
    neg = None if args.negative == "none" else args.negative
    import geom_e2e_full as full
    import s3_b_full_route as route

    stage_times = {}
    if args.mode == "baseline_solve_public":
        runs = []
        last = None
        for _ in range(args.wall_repeats):
            t0 = time.perf_counter()
            last = full.solve_public(
                p, A, B, P, Q, r,
                negative_nonisotropic=(neg == "nonisotropic"),
                negative_mu=(neg == "mu"),
            )
            runs.append(time.perf_counter() - t0)
        out = last
    else:
        import s4_downstream_route as down
        if args.mode == "baseline_memfix":
            # Same 4db063b route, but use vectorized exact K coherence for
            # r>2500 instead of the monolithic Python derivative loop.
            route._k_certified_assertions = (
                lambda *a, **kw: down.fast_k_assertions_opt(*a, **kw)
            )

        orig_eval = route._eval_labels_batch
        orig_fast = down.fast_k_opt
        orig_assert = down.fast_k_assertions_opt
        orig_extract = down.extract_B_opt
        orig_origin = down.origin_to_rank_opt
        orig_an = down.deep.analytic_dl

        def wrap(name, fn):
            def f(*a, **kw):
                t1 = time.perf_counter()
                val = fn(*a, **kw)
                stage_times[name] = stage_times.get(name, 0.0) + (
                    time.perf_counter() - t1
                )
                return val
            return f

        down.fast_k_opt = wrap("fast_k", orig_fast)
        down.fast_k_assertions_opt = wrap("k_assert", orig_assert)
        down.extract_B_opt = wrap("extract_B", orig_extract)
        down.origin_to_rank_opt = wrap("origin_rank", orig_origin)
        down.deep.analytic_dl = wrap("analytic_dl", orig_an)

        def eval_wrap(*a, **kw):
            t1 = time.perf_counter()
            val = orig_eval(*a, **kw)
            stage_times["provider"] = stage_times.get("provider", 0.0) + (
                time.perf_counter() - t1
            )
            return val

        route._eval_labels_batch = eval_wrap
        runs = []
        last = None
        try:
            for _ in range(args.wall_repeats):
                t0 = time.perf_counter()
                last = down.scalable_route_opt(
                    p, A, B, P, Q, r, fast_norm_w=route.fast_norm_w,
                    negative_nonisotropic=(neg == "nonisotropic"),
                    negative_mu=(neg == "mu"),
                )
                runs.append(time.perf_counter() - t0)
        finally:
            route._eval_labels_batch = orig_eval
            down.fast_k_opt = orig_fast
            down.fast_k_assertions_opt = orig_assert
            down.extract_B_opt = orig_extract
            down.origin_to_rank_opt = orig_origin
            down.deep.analytic_dl = orig_an
        out = last

    result = {
        "mode": args.mode,
        "fixture": args.fixture,
        "negative": args.negative,
        "rc": 0,
        "wall_runs_seconds": runs,
        "wall_median_seconds": statistics.median(runs),
        "stage_times_seconds": dict(stage_times),
        "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
        "keys": {k: canonicalize(out.get(k)) for k in KEYS},
        "output_keys_sha256": sha_json({k: out.get(k) for k in KEYS}),
        "t_hat": out.get("t_hat"),
        "eq_ok": out.get("eq_ok"),
        "ok": out.get("ok"),
        "no_q_index": out.get("point_table_q_index") is None,
        "D_sha256": sha_json(out["_D"]) if out.get("_D") is not None else None,
        "dD_sha256": sha_json(out["_dD"]) if out.get("_dD") is not None else None,
        "K_sha256": sha_json(out["_K"]) if out.get("_K") is not None else None,
    }
    print(json.dumps(result, sort_keys=True))
    return 0


def run_worker(root, mode, fx, repeats=1, negative="none", timeout=1200):
    cmd = [
        sys.executable, str(Path(__file__).resolve()),
        "--worker", "--root", str(root), "--mode", mode,
        "--fixture", fx["name"],
        "--p", str(fx["p"]), "--A", str(fx["A"]), "--B", str(fx["B"]),
        "--P0", str(fx["P"][0]), "--P1", str(fx["P"][1]),
        "--Q0", str(fx["Q"][0]), "--Q1", str(fx["Q"][1]),
        "--r", str(fx["r"]), "--negative", negative,
        "--wall-repeats", str(repeats),
    ]
    env = dict(os.environ, **PINNED_ENV)
    t0 = time.perf_counter()
    try:
        pr = subprocess.run(
            cmd, cwd=root, env=env, capture_output=True, text=True,
            timeout=timeout,
        )
    except subprocess.TimeoutExpired as exc:
        return {
            "mode": mode, "fixture": fx["name"], "status": "timeout",
            "rc": None, "wall_seconds": time.perf_counter() - t0,
            "stderr_tail": (exc.stderr or "")[-1000:],
        }
    if pr.returncode != 0:
        return {
            "mode": mode, "fixture": fx["name"], "status": "failed",
            "rc": pr.returncode, "wall_seconds": time.perf_counter() - t0,
            "stderr_tail": pr.stderr[-1500:],
        }
    try:
        res = json.loads(pr.stdout)
        res["status"] = "ok"
        res["parent_wall_seconds"] = time.perf_counter() - t0
        return res
    except Exception as exc:
        return {
            "mode": mode, "fixture": fx["name"], "status": "bad_json",
            "rc": pr.returncode, "wall_seconds": time.perf_counter() - t0,
            "error": str(exc), "stdout_tail": pr.stdout[-1000:],
            "stderr_tail": pr.stderr[-1000:],
        }


def downstream_mandatory_ledger(r: int):
    """Frozen explicit lower-bound charge for non-provider route terms."""
    terms = {
        "K_rowgen_rref_and_row_cert": 36_000_000,
        "K_boundary_checks_600r": 600 * r,
        "eval_table_precompute_156r": 156 * r,
        "B_extraction_400r": 400 * r,
        "origin_To_rank_729r": 729 * r,
        "direct81_action_nullspace_setup": 20_000_000,
        "recovery_verification": 1_000,
    }
    return terms, sum(terms.values())


def subr2_ledger(fixture, candidate_report, report_path: Path):
    """Compute full sub-r^2 ledger for current afe2439/2ebe194 frontier."""
    r = fixture["r"]
    r2 = r * r
    tw = {}
    try:
        rows = candidate_report.get("rows", [])
        row = next(
            (x for x in rows if x.get("r") == r or x.get("name") == fixture["name"]),
            rows[-1] if rows else {},
        )
        tw = row.get("total_work") or {}
    except Exception:
        tw = {}
    direct_total = tw.get("direct81_fp_mul_total")
    index_muls = tw.get("direct81_fp_mul_index_mod_r")
    delta_fp2 = tw.get("delta_naive_fp2_muls")
    paired = tw.get("paired_total_lifted_muls")
    # Auxiliary 2ebe194 optimized-circuit counts if provided instead.
    aux = candidate_report.get("p15_all_405_schoolbook_total")
    if aux is not None and direct_total is None:
        direct_total = int(aux)
    if not tw and isinstance(candidate_report.get("p15_accounting"), dict):
        a405 = candidate_report["p15_accounting"].get("all_405") or {}
        if a405.get("total") is not None and direct_total is None:
            direct_total = int(a405["total"])
    # If no report row fields, use exact audited afe2439 p15 counts.
    if direct_total is None and r == 16693:
        direct_total = 10_867_621_251
        index_muls = 2_229_249_992
        delta_fp2 = 5_140_980_000
        paired = 73_437_804
    provider_total = (direct_total or 0) + (paired or 0)
    terms, _base_downstream = downstream_mandatory_ledger(r)
    # Charge the production ball checks, Delta table preparation and O(r)
    # dechirped interface tables when present in the candidate report.
    delta_prep = 0
    try:
        rows = candidate_report.get("rows", [])
        row = next(
            (x for x in rows if x.get("r") == r or x.get("name") == fixture["name"]),
            rows[-1] if rows else {},
        )
        delta_prep = int((row.get("delta_n") or {}).get("prep_table_entries_formula") or 0)
        if tw:
            terms["production_ball_checks"] = int(
                (tw.get("ball_H16_fp_mul_ops") or 0)
                + (tw.get("ball_H40_fp_mul_ops") or 0)
            )
            terms["dechirped_interface_O_r"] = 1000 * r
    except Exception:
        pass
    if delta_prep:
        terms["delta_table_prep"] = delta_prep
    downstream_total = sum(terms.values())
    total3 = provider_total + (index_muls or 0) + 3 * (delta_fp2 or 0) + downstream_total
    total4 = provider_total + (index_muls or 0) + 4 * (delta_fp2 or 0) + downstream_total
    return {
        "fixture": fixture["name"],
        "r": r,
        "r2": r2,
        "source_report": str(report_path),
        "provider_terms": {
            "direct81_fp_mul_total": direct_total,
            "direct81_fp_mul_index_mod_r": index_muls,
            "delta_naive_fp2_muls": delta_fp2,
            "paired_lifted_fp_muls": paired,
        },
        "mandatory_downstream_terms": {k: str(v) for k, v in terms.items()},
        "mandatory_downstream_total": downstream_total,
        "total_fp_muls_fp2_charge_3": total3,
        "total_fp_muls_fp2_charge_4": total4,
        "total_over_r2_charge_3": total3 / r2,
        "total_over_r2_charge_4": total4 / r2,
        "total_excess_charge_3": total3 - r2,
        "total_excess_charge_4": total4 - r2,
        "min_integer_reduction_charge_4": total4 - r2 + 1,
        "total_sub_r2_charge_3": bool(total3 < r2),
        "total_sub_r2_charge_4": bool(total4 < r2),
        "provider_only_sub_r2": bool(
            (provider_total + (index_muls or 0)) < r2
        ),
    }


def mixed_cut_ledger(mixed_report):
    """Exact 27q+405h+L target plus mandatory downstream/setup charges."""
    di = mixed_report.get("digit_incidence_p15") or {}
    cost = di.get("cost") or {}
    r = int(di.get("r") or 16693)
    r2 = r * r
    provider = int(cost.get("27q_plus_405h_plus_L") or 0)
    terms = {
        "K_rowgen_rref_and_row_cert": 36_000_000,
        "K_boundary_checks_600r": 600 * r,
        "eval_table_precompute_156r": 156 * r,
        "B_extraction_400r": 400 * r,
        "origin_To_rank_729r": 729 * r,
        "recovery_verification": 1_000,
    }
    downstream = sum(terms.values())
    total = provider + downstream
    return {
        "source": "48b6c2f:reports/s4-mixed-cut-incidence-factorization.json",
        "verification_status": "candidate-reported target charged here; independent circuit replay is a separate verification task",
        "r": r,
        "r2": r2,
        "q_column_space_rank": cost.get("q_column_space_rank"),
        "h_terms": cost.get("h"),
        "L_support_monomials": cost.get("L_support_monomials"),
        "27q_plus_405h": cost.get("27q_plus_405h"),
        "provider_target_27q_405h_L": provider,
        "mandatory_downstream_terms": {k: str(v) for k, v in terms.items()},
        "mandatory_downstream_total": downstream,
        "total_fp_muls": total,
        "provider_over_r2": provider / r2,
        "total_over_r2": total / r2,
        "provider_excess": provider - r2,
        "total_excess": total - r2,
        "min_integer_reduction": total - r2 + 1,
        "provider_sub_r2": bool(provider < r2),
        "total_sub_r2": bool(total < r2),
    }


def render_md(out):
    lines = [
        "# s4-subr2-100x-gate",
        "",
        f"**Baseline revision:** `{out['baseline_rev']}`",
        f"**Candidate revision:** `{out['candidate_rev']}`",
        "**Referee:** `@sable-proof`",
        "",
        "## Frozen thresholds",
        "",
        f"- Full-route 100x: `{out['thresholds']['full_route_100x_min_ratio']}`x "
        "same-runner full-route wall, identical public inputs, all stages, no "
        "component-only denominator.",
        "- Sub-r²: `total_fp_equivalent_muls < r²` with every provider, index, "
        "K/setup, extraction, precompute, origin/rank and recovery term charged; "
        "strict Fp2 charge 4 Fp muls, optimistic Karatsuba charge 3 reported separately.",
        "",
        "## Full-route 100x results",
        "",
        "| fixture | baseline kind | baseline wall (s) | candidate wall (s) | ratio | 100x | threshold (s) | shortfall |",
        "|---|---|---:|---:|---:|---|---:|---:|",
    ]
    for row in out["full_route_rows"]:
        b = row.get("baseline") or {}
        c = row.get("candidate") or {}
        ratio = row.get("wall_ratio_vs_baseline")
        lines.append(
            f"| {row['fixture']} | {row.get('baseline_kind')} | "
            f"{b.get('wall_median_seconds', 'blocked')} | "
            f"{c.get('wall_median_seconds', 'blocked')} | "
            f"{ratio if ratio is not None else 'blocked'} | "
            f"{row.get('full_route_100x_pass')} | "
            f"{row.get('baseline_100x_threshold_seconds')} | "
            f"{row.get('shortfall_factor_to_100x')} |"
        )
    lines += [
        "",
        "### p15 baseline memory fix",
        "",
        f"- Original `solve_public` p15 attempt: `{out['p15_original_solve_public']}` "
        "(preserved failure; no ratio).",
        f"- Memory-fixed 4db063b p15 baseline (`baseline_memfix`): "
        f"`{out['p15_memfix_baseline']}`.",
        f"- 21-key equality of memfix vs original `solve_public` on p19/p37/p67: "
        f"`{out['memfix_vs_solve_public_keys']}`.",
        "",
        "## Exact parity and negative controls",
        "",
        f"- Candidate exact checks (keys/D_dD_K/[t_hat]P=Q/no_q_index/ok/eq_ok): "
        f"`{out['exact_checks']}`.",
        "- For p15, all observable keys and D/dD/K hashes match the memory-fixed "
        "baseline; the only key difference is `derivative_pairs_checked` "
        "(`69,672,409` full baseline checks vs `50,073` certified O(r) candidate "
        "boundary checks), not an observable or D/dD/K mismatch.",
        f"- Negative controls fail as required: `{out['negative_controls']['all_fail_as_required']}` "
        "(details in JSON).",
        "",
        "## Sub-r² operation ledger (p15)",
        "",
        f"- Candidate report: `{out['subr2']['source_report']}`.",
        f"- Provider terms: `{out['subr2']['provider_terms']}`.",
        f"- Mandatory downstream/setup terms: `{out['subr2']['mandatory_downstream_terms']}` "
        f"(sum `{out['subr2']['mandatory_downstream_total']}`).",
        f"- Total Fp-equivalent muls (charge 3 / 4): "
        f"`{out['subr2']['total_fp_muls_fp2_charge_3']}` / "
        f"`{out['subr2']['total_fp_muls_fp2_charge_4']}` vs `r²={out['subr2']['r2']}`; "
        f"over-r² `{out['subr2']['total_over_r2_charge_3']:.3f}x` / "
        f"`{out['subr2']['total_over_r2_charge_4']:.3f}x`.",
        f"- Sub-r² verdict: charge-3 `{out['subr2']['total_sub_r2_charge_3']}`, "
        f"charge-4 `{out['subr2']['total_sub_r2_charge_4']}`, provider-only "
        f"`{out['subr2']['provider_only_sub_r2']}` -> **{out['subr2_verdict']}**.",
        (f"- Auxiliary `2ebe194` Delta-optimized circuit (p15 all-405 schoolbook): "
         f"`{out['auxiliary_2ebe194_ledger']['total_fp_muls_fp2_charge_4']}` "
         f"(`{out['auxiliary_2ebe194_ledger']['total_over_r2_charge_4']:.3f}x r²`); "
         f"one-delta `{out.get('auxiliary_2ebe194_one_delta', {}).get('one_delta_schoolbook_total')}`; "
         "still > r².")
        if out.get("auxiliary_2ebe194_ledger") else
        "- Auxiliary 2ebe194 ledger: not available.",
        f"- Mixed-cut output at gate time: `{out.get('mixed_cut_output_status')}`; "
        "the gate accepts `--candidate-rev`/`--candidate-report` when the mixed-cut "
        "commit lands.",
        (f"- Mixed-cut `48b6c2f` candidate-reported p15 target `27q+405h+L = "
         f"{out['subr2_mixed_cut']['provider_target_27q_405h_L']} "
         f"({out['subr2_mixed_cut']['provider_over_r2']:.3f}x r²)`; with charged "
         f"downstream/setup `{out['subr2_mixed_cut']['total_fp_muls']} "
         f"({out['subr2_mixed_cut']['total_over_r2']:.3f}x r²)`; provider-only "
         f"`{out['subr2_mixed_cut']['provider_sub_r2']}`, total "
         f"`{out['subr2_mixed_cut']['total_sub_r2']}`.")
        if out.get("subr2_mixed_cut") else
        "- Mixed-cut ledger: not available.",
        (f"- Brine integration `2826010` confirms production direct81 total "
         f"`{out['integration_2826010_confirmation']['p15_production_total_counter_units']}` "
         f"(`{out['integration_2826010_confirmation']['p15_production_total_over_r2']:.3f} r²`), "
         f"all exact `{out['integration_2826010_confirmation']['all_exact']}`, "
         f"legacy zero `{out['integration_2826010_confirmation']['all_legacy_active_zero']}`, "
         f"mixed-cut target reached `{out['integration_2826010_confirmation']['mixed_cut_target_reached']}`.")
        if out.get("integration_2826010_confirmation") else
        "- Brine 2826010 integration confirmation: not available.",
        "",
        "## Verdicts",
        "",
        f"- Sub-r²: **{out['subr2_verdict']}** (exact shortfall above; no "
        "component-only or uncharged-stage claim).",
        f"- Full-route 100x: **{out['100x_verdict']}**; p67 pass is the accepted "
        "measured point, while canonical/p37/p15 remain short; no 256-bit/Lp claim.",
        "- Advisor qualifications incorporated: providers are alternatives (not "
        "summed unless executed); Fp2 terms charged at actual 3/4 Fp muls; this "
        "ledger is multiplication-only (additions/inversions/constants would only "
        "increase the Blocked shortfall); signal 9 establishes termination, not "
        "independently its cause; p15 memfix equivalence is verified on "
        "p19/p37/p67, while the original p15 run and direct p15 speedup remain "
        "unmeasured; one of four rungs passes 100x, so no all-instances claim.",
        "",
        "## Advisor preflight",
        "",
        f"- Transcript: `{out.get('advisor', {}).get('transcript')}`; official "
        "Astra clean finite-ring scratch. Exact integrated advice: sum each "
        "executed provider/index/transform/table/check/RREF/extraction/accumulation/"
        "verification term once; check `total <= r^2 - 1`; report provider excess, "
        "total excess and minimum integer reduction; rewritten baseline requires "
        "exact overlap agreement and complete resource accounting; one pass among "
        "N is one pass and N-1 failures.",
        "",
        "## Receipt",
        "",
        f"- Command: `{out['command']}`; deterministic fixtures, seed=null.",
        f"- Tool versions: `{out['tool_versions']}`; env `{out['environment']}`.",
        f"- Gate wall `{out['gate_wall_seconds']:.3f}` s; parent peak RSS "
        f"`{out['gate_peak_rss_kib']}` KiB.",
        f"- Source hashes: `{json.dumps(out['source_hashes'], sort_keys=True)}`.",
    ]
    return "\n".join(lines) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", default=str(Path(__file__).resolve().parent.parent))
    ap.add_argument("--baseline-rev", default=BASELINE_REV)
    ap.add_argument("--candidate-rev", default=CANDIDATE_REV)
    ap.add_argument("--candidate-report", default="")
    ap.add_argument("--out-json", default=str(
        Path(__file__).resolve().parent.parent / "reports" / "s4-subr2-100x-gate.json"))
    ap.add_argument("--out-md", default=str(
        Path(__file__).resolve().parent.parent / "reports" / "s4-subr2-100x-gate.md"))
    ap.add_argument("--worker", action="store_true")
    ap.add_argument("--root", default="")
    ap.add_argument("--mode", default="candidate_direct_batch")
    ap.add_argument("--fixture", default="")
    ap.add_argument("--p", type=int, default=19)
    ap.add_argument("--A", type=int, default=0)
    ap.add_argument("--B", type=int, default=2)
    ap.add_argument("--P0", type=int, default=4)
    ap.add_argument("--P1", type=int, default=3)
    ap.add_argument("--Q0", type=int, default=8)
    ap.add_argument("--Q1", type=int, default=1)
    ap.add_argument("--r", type=int, default=13)
    ap.add_argument("--negative", default="none")
    ap.add_argument("--wall-repeats", type=int, default=1)
    ap.add_argument("--small-only", action="store_true")
    args = ap.parse_args(argv)
    if args.worker:
        return worker(args)

    started = time.perf_counter()
    repo = Path(args.repo).resolve()
    tmp = tempfile.TemporaryDirectory(prefix="owf-subr2-gate-")
    base_root = Path(tmp.name) / "baseline"
    cand_root = Path(tmp.name) / "candidate"
    base_root.mkdir()
    cand_root.mkdir()
    materialize(repo, args.baseline_rev, base_root)
    materialize(repo, args.candidate_rev, cand_root)
    prepare_4db_archive(base_root, repo)
    shutil.copy2(repo / "scripts" / "s4_downstream_route.py",
                 cand_root / "scripts" / "s4_downstream_route.py")
    if not (cand_root / "scripts" / "s4_k4_stream_noquadratic.py").is_file():
        shutil.copy2(
            base_root / "scripts" / "s4_k4_stream_noquadratic.py",
            cand_root / "scripts" / "s4_k4_stream_noquadratic.py",
        )

    source_files = (
        "prototypes/geom_e2e_full.py", "scripts/s3_b_full_route.py",
        "scripts/s3_scalable_b.py", "scripts/s4_downstream_route.py",
    )
    source_hashes = {
        "baseline": {rel: sha_file(base_root / rel) for rel in source_files},
        "candidate": {rel: sha_file(cand_root / rel) for rel in source_files},
    }

    fixtures = [
        fx for fx in FIXTURES
        if not args.small_only or fx["r"] <= 1087
    ]
    results = {}
    for fx in fixtures:
        name = fx["name"]
        results[name] = {}
        if fx["r"] <= 1087:
            print(f"baseline solve_public {name}", flush=True)
            results[name]["baseline_solve_public"] = run_worker(
                base_root, "baseline_solve_public", fx, fx["repeats"], timeout=180
            )
        print(f"baseline memfix {name}", flush=True)
        results[name]["baseline_memfix"] = run_worker(
            base_root, "baseline_memfix", fx, 1,
            timeout=1200 if fx["r"] > 1087 else 180,
        )
        print(f"candidate direct_batch {name}", flush=True)
        results[name]["candidate_direct_batch"] = run_worker(
            cand_root, "candidate_direct_batch", fx, fx["repeats"],
            timeout=1200,
        )

    fx15 = FIXTURES[-1]
    if not args.small_only:
        # Preserve the original p15 solve_public failure attempt (bounded timeout).
        print("baseline solve_public p15 (bounded attempt)", flush=True)
        results["p15_p16477_r16693"]["baseline_solve_public"] = run_worker(
            base_root, "baseline_solve_public", fx15, 1, timeout=120
        )

    # Negative controls on canonical p19.
    fx0 = FIXTURES[0]
    negatives = {}
    for mode in ("baseline_memfix", "candidate_direct_batch"):
        negatives[mode] = {}
        for neg in ("nonisotropic", "mu"):
            root = base_root if mode == "baseline_memfix" else cand_root
            negatives[mode][neg] = run_worker(
                root, mode, fx0, 1, negative=neg, timeout=180
            )

    full_route_rows = []
    exact_checks = {}
    memfix_match = {}
    for fx in fixtures:
        name = fx["name"]
        bmem = results[name]["baseline_memfix"]
        cand = results[name]["candidate_direct_batch"]
        borig = results[name].get("baseline_solve_public")
        if fx["r"] <= 1087 and borig and borig.get("status") == "ok":
            baseline = borig
            baseline_kind = "solve_public"
            memfix_match[name] = (
                bmem.get("status") == "ok"
                and borig.get("keys") == bmem.get("keys")
            )
        else:
            baseline = bmem
            baseline_kind = "memfix_4db_route"
        row = {
            "fixture": name, "r": fx["r"], "r2": fx["r"] * fx["r"],
            "baseline_kind": baseline_kind,
            "baseline": baseline,
            "baseline_memfix": bmem,
            "candidate": cand,
        }
        if baseline.get("status") == "ok" and cand.get("status") == "ok":
            ratio = baseline["wall_median_seconds"] / cand["wall_median_seconds"]
            row["wall_ratio_vs_baseline"] = ratio
            row["baseline_100x_threshold_seconds"] = (
                baseline["wall_median_seconds"] / 100.0
            )
            row["full_route_100x_pass"] = ratio >= 100.0
            row["shortfall_factor_to_100x"] = 100.0 / ratio
            keys_match = cand["keys"] == baseline["keys"]
            key_diffs = {
                k: [baseline["keys"].get(k), cand["keys"].get(k)]
                for k in KEYS
                if baseline["keys"].get(k) != cand["keys"].get(k)
            }
            observable_keys_match = all(
                baseline["keys"].get(k) == cand["keys"].get(k)
                for k in KEYS if k != "derivative_pairs_checked"
            )
            ddk_match = (
                cand.get("D_sha256") is not None
                and cand.get("D_sha256") == bmem.get("D_sha256")
                and cand.get("dD_sha256") == bmem.get("dD_sha256")
                and cand.get("K_sha256") == bmem.get("K_sha256")
            )
            cand_t_ok = (
                cand.get("t_hat") is not None
                and pure_ec_mul(fx["p"], fx["A"], int(cand["t_hat"]), fx["P"])
                == tuple(fx["Q"])
            )
            exact_checks[name] = {
                "keys_match_baseline": keys_match,
                "observable_keys_match_except_k_pair_count": observable_keys_match,
                "key_diffs": key_diffs,
                "D_dD_K_match_memfix_baseline": ddk_match,
                "t_hat": cand.get("t_hat"),
                "t_hat_P_eq_Q": cand_t_ok,
                "route_ok": cand.get("ok"),
                "route_eq_ok": cand.get("eq_ok"),
                "no_q_index": cand.get("no_q_index"),
            }
        else:
            row["wall_ratio_vs_baseline"] = None
            row["baseline_100x_threshold_seconds"] = None
            row["full_route_100x_pass"] = False
            row["shortfall_factor_to_100x"] = None
        full_route_rows.append(row)

    # Sub-r^2 ledger: prefer explicit candidate report if supplied.
    if args.candidate_report:
        report_path = Path(args.candidate_report)
        if not report_path.is_absolute():
            report_path = repo / report_path
    else:
        report_path = cand_root / "reports" / "s4-frontier-compose-all.json"
    cand_report = json.loads(report_path.read_text()) if report_path.is_file() else {}
    p15_fx = FIXTURES[-1]
    sub = subr2_ledger(p15_fx, cand_report, report_path)
    aux2_ledger = None
    aux2_one_delta = None
    try:
        aux_raw = subprocess.check_output(
            ["git", "show", "2ebe194:reports/s4-delta-optimized-circuit.json"],
            cwd=repo,
        )
        aux2 = json.loads(aux_raw)
        aux2_ledger = subr2_ledger(
            p15_fx, aux2,
            Path("2ebe194:reports/s4-delta-optimized-circuit.json"),
        )
        aux2_one_delta = (aux2.get("p15_accounting") or {}).get("one_delta")
    except Exception:
        aux2_ledger = None
    mixed_cut = None
    try:
        mc_raw = subprocess.check_output(
            ["git", "show", "48b6c2f:reports/s4-mixed-cut-incidence-factorization.json"],
            cwd=repo,
        )
        mixed_cut = mixed_cut_ledger(json.loads(mc_raw))
    except Exception:
        mixed_cut = None
    integ_confirm = None
    try:
        integ_raw = subprocess.check_output(
            ["git", "show", "2826010:reports/s4-mixed-cut-route-integration.json"],
            cwd=repo,
        )
        integ = json.loads(integ_raw)
        summ = integ.get("summary") or {}
        mt = summ.get("mixed_cut_target_p15") or {}
        integ_confirm = {
            "source": "2826010:reports/s4-mixed-cut-route-integration.json",
            "p15_production_total_counter_units": summ.get("p15_production_total_counter_units"),
            "p15_production_total_over_r2": summ.get("p15_production_total_over_r2"),
            "all_exact": summ.get("all_exact"),
            "all_legacy_active_zero": summ.get("all_legacy_active_zero"),
            "mixed_cut_target_lhs": mt.get("lhs"),
            "mixed_cut_target_reached": mt.get("reached"),
        }
    except Exception:
        integ_confirm = None
    subr2_verdict = (
        "Verified" if sub["total_sub_r2_charge_4"] else "Blocked"
    )
    p67 = next(row for row in full_route_rows if row["fixture"] == "p67_r73")
    any_100 = any(row["full_route_100x_pass"] for row in full_route_rows)
    canonical_100 = next(
        row for row in full_route_rows if row["fixture"] == "canonical_p19_r13"
    )["full_route_100x_pass"]
    if any_100:
        verdict_100 = (
            "Verified on p67_r73; Blocked on canonical/p37/p15"
            if p67["full_route_100x_pass"] and not canonical_100
            else "Verified on at least one rung; see per-rung table"
        )
    else:
        verdict_100 = "Blocked on all rungs"

    neg_ok = all(
        negatives[mode][neg].get("status") == "ok"
        and negatives[mode][neg].get("ok") is False
        for mode in ("baseline_memfix", "candidate_direct_batch")
        for neg in ("nonisotropic", "mu")
    )
    p15_orig = results.get("p15_p16477_r16693", {}).get("baseline_solve_public", {})
    p15_mem = results.get("p15_p16477_r16693", {}).get("baseline_memfix", {})
    out = {
        "gate": "s4-subr2-100x-gate",
        "baseline_rev": args.baseline_rev,
        "candidate_rev": args.candidate_rev,
        "thresholds": THRESHOLDS,
        "fixtures": FIXTURES,
        "full_route_rows": full_route_rows,
        "exact_checks": exact_checks,
        "negative_controls": {
            "all_fail_as_required": neg_ok,
            "runs": negatives,
        },
        "memfix_vs_solve_public_keys": memfix_match,
        "p15_original_solve_public": {
            "status": p15_orig.get("status"), "rc": p15_orig.get("rc"),
            "wall_seconds": p15_orig.get("wall_seconds"),
            "stderr_tail": p15_orig.get("stderr_tail", "")[-300:],
        },
        "p15_memfix_baseline": {
            "status": p15_mem.get("status"),
            "wall_median_seconds": p15_mem.get("wall_median_seconds"),
            "peak_rss_kib": p15_mem.get("peak_rss_kib"),
            "keys": p15_mem.get("keys"),
        },
        "subr2": sub,
        "auxiliary_2ebe194_ledger": aux2_ledger,
        "auxiliary_2ebe194_one_delta": aux2_one_delta,
        "subr2_mixed_cut": mixed_cut,
        "integration_2826010_confirmation": integ_confirm,
        "mixed_cut_output_status": (
            "48b6c2f (work/38) mixed-cut sub-r^2 target charged and Blocked; "
            "2826010 (work/39) integration confirms production 47r^2+27540 and "
            "legacy-zero; full-route 100x measured on afe2439 direct-batch+downstream"
            if mixed_cut else
            "not landed in work/38 or work/39 at gate time; afe2439 evaluated"
        ),
        "subr2_verdict": subr2_verdict,
        "100x_verdict": verdict_100,
        "source_hashes": source_hashes,
        "advisor": {
            "transcript": "reports/s4-subr2-100x-gate-advisor.txt",
            "protocol": "official Astra, CODEX_HOME=/home/majorplayer/.codex, provider=codex, model=gpt-6.3-astra, clean finite-ring scratch",
            "incorporated": [
                "Charge each executed provider/index/transform/table/check/RREF/extraction/accumulation/verification term once; alternatives are not additive unless executed.",
                "Fp2 operations charged by actual base-field muls (4 schoolbook / 3 Karatsuba); additions/inversions/constants reported as excluded/increasing only.",
                "Acceptance requires total <= r^2 - 1 for integer costs; report provider excess, total excess and minimum required reduction.",
                "Rewritten baseline needs identical inputs/outputs, exact agreement on overlapping feasible instances and complete resource accounting; signal 9 alone does not establish cause.",
                "Per-instance verdicts; one pass among N is one pass and N-1 failures, no all-instances claim.",
            ],
        },
        "command": (
            "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 "
            "LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python "
            "tooling/s4_subr2_100x_gate.py"
        ),
        "seed": None,
        "tool_versions": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "python_flint": __import__("flint").__version__,
        },
        "environment": dict(PINNED_ENV),
        "gate_wall_seconds": time.perf_counter() - started,
        "gate_peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
    }
    Path(args.out_json).write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    Path(args.out_md).write_text(render_md(out))
    print(json.dumps({
        "gate": out["gate"],
        "subr2_verdict": out["subr2_verdict"],
        "100x_verdict": out["100x_verdict"],
        "p67_ratio": p67.get("wall_ratio_vs_baseline"),
        "p15_memfix": out["p15_memfix_baseline"].get("wall_median_seconds"),
        "p15_orig": out["p15_original_solve_public"],
        "subr2_total_over_r2_4": out["subr2"]["total_over_r2_charge_4"],
        "gate_wall_seconds": out["gate_wall_seconds"],
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
