#!/usr/bin/env python3
"""Independent full-route acceptance gate for any claimed >=100x improvement.

The gate freezes a same-instance baseline/candidate comparison, replays both
from clean git archives in fresh single-threaded child processes, counts exact
F2 adapter calls and elliptic-curve boundary calls, records nested stage
timings, verifies all 21 observable keys plus exact D/dD/K references, checks
negative controls and q_index leakage, and preserves explicit hidden r^2 work.

The F2 adapter total is exact but partial: F_p/Python/NumPy/FLINT/EC work is
outside that counter and is visible only in the stage manifest and wall time.
Therefore an F2-only ratio above 100x does not by itself pass the gate.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import io
import json
import os
import platform
import resource
import shlex
import statistics
import subprocess
import sys
import tarfile
import tempfile
import time
from pathlib import Path

FROZEN_BASELINE = "4db063b8dc1576adcc02ea3759137819d7f728f1"
DEFAULT_CANDIDATE = "4db063b8dc1576adcc02ea3759137819d7f728f1"
PINNED_ENV = {
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "RAYON_NUM_THREADS": "1",
    "LEAN_NUM_THREADS": "1",
    "PYTHONHASHSEED": "0",
}
KEYS = (
    "zeros", "simple", "multi", "ratio_groups", "B_zero_ok", "norm_ok",
    "shift_ok", "ratio_cols", "t_hat", "eq_ok", "ok", "rank_To",
    "To_symmetric", "K_bad_pairs", "derivative_bad_pairs",
    "derivative_pairs_checked", "etale_psi3_squarefree", "etale_x_roots_Fp2",
    "etale_geometric_points", "etale_rational_points", "frame_y",
)
FIXTURES = {
    "canonical": {
        "p": 19, "A": 0, "B": 2, "P": [4, 3], "Q": [8, 1], "r": 13, "t": 7,
        "role": "primary 100x denominator instance",
    },
    "p37_r31": {
        "p": 37, "A": 5, "B": 11, "P": [0, 14], "Q": [21, 33], "r": 31,
        "t": 12, "role": "scaling control",
    },
    "p67_r73": {
        "p": 67, "A": 0, "B": 2, "P": [2, 12], "Q": [25, 4], "r": 73,
        "t": 3, "role": "scaling control",
    },
}
SOURCE_FILES = (
    "prototypes/geom_e2e_prototype.py",
    "prototypes/geom_e2e_full.py",
    "prototypes/deep_compress_probe.py",
    "scripts/s3_b_full_route.py",
    "scripts/s3_scalable_b.py",
)


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def canonicalize(value):
    if isinstance(value, dict):
        return {str(k): canonicalize(v) for k, v in sorted(value.items())}
    if isinstance(value, (list, tuple)):
        return [canonicalize(v) for v in value]
    if isinstance(value, bool) or value is None or isinstance(value, str):
        return value
    if isinstance(value, int):
        return int(value)
    if isinstance(value, float):
        return value
    if hasattr(value, "tolist"):
        return canonicalize(value.tolist())
    if hasattr(value, "item"):
        return canonicalize(value.item())
    return str(value)


def sha256_json(value) -> str:
    raw = json.dumps(canonicalize(value), sort_keys=True, separators=(",", ":"))
    return sha256_bytes(raw.encode("utf-8"))


def file_hashes(root: Path) -> dict[str, str]:
    out = {}
    for rel in SOURCE_FILES:
        path = root / rel
        if path.is_file():
            out[rel] = sha256_bytes(path.read_bytes())
        else:
            out[rel] = "absent"
    return out


def tool_versions() -> dict[str, str]:
    versions = {
        "python": platform.python_version(),
        "platform": platform.platform(),
    }
    for name, dist in (
        ("numpy", "numpy"),
        ("python_flint", "python-flint"),
        ("sympy", "sympy"),
    ):
        try:
            versions[name] = importlib.metadata.version(dist)
        except importlib.metadata.PackageNotFoundError:
            versions[name] = "unavailable"
    return versions


def materialize_archive(repo: Path, revision: str, destination: Path) -> None:
    raw = subprocess.check_output(["git", "archive", revision], cwd=repo)
    with tarfile.open(fileobj=io.BytesIO(raw), mode="r:") as archive:
        archive.extractall(destination, filter="data")


def stage_worker(args: argparse.Namespace) -> int:
    root = Path(args.root).resolve()
    sys.path[:0] = [
        str(root / "prototypes"),
        str(root / "artifacts" / "prime-field-formal-source"),
        str(root / "scripts"),
    ]
    import geom_e2e_prototype as base
    import geom_e2e_full as full
    import deep_compress_probe as deep

    p, A, B, P, Q, r = args.p, args.A, args.B, tuple(args.P), tuple(args.Q), args.r
    negative = None if args.negative == "none" else args.negative

    if args.solver == "deep":
        t0 = time.perf_counter()
        out = deep.solve_deep(
            p, A, B, P, Q, r,
            negative_nonisotropic=(negative == "nonisotropic"),
            negative_mu=(negative == "mu"),
        )
        wall = time.perf_counter() - t0
        payload = {
            "solver": "deep",
            "rc": 0,
            "wall_seconds": wall,
            "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            "outputs": {k: canonicalize(out[k]) for k in KEYS},
            "D_sha256": sha256_json(out["_D"]),
            "dD_sha256": sha256_json(out["_dD"]),
            "K_sha256": sha256_json(out["_K"]),
        }
        print(json.dumps(payload, sort_keys=True))
        return 0

    route = sb = None
    if args.solver == "route":
        import s3_b_full_route as route
        import s3_scalable_b as sb

    def invoke_solver():
        if args.solver == "baseline":
            return full.solve_public(
                p, A, B, P, Q, r,
                negative_nonisotropic=(negative == "nonisotropic"),
                negative_mu=(negative == "mu"),
            )
        return route._scalable_route(
            p, A, B, P, Q, r,
            negative_nonisotropic=(negative == "nonisotropic"),
            negative_mu=(negative == "mu"),
        )

    def result_signature(result: dict) -> tuple:
        return (
            {k: canonicalize(result[k]) for k in KEYS},
            sha256_json(result["_D"]) if "_D" in result else None,
            sha256_json(result["_dD"]) if "_dD" in result else None,
            sha256_json(result["_K"]) if "_K" in result else None,
        )

    f2_keys = ("mul", "add", "sub", "inv", "scale")

    # Warm the runner, then measure instrument-free timed solves.
    base.make_F2(p)
    wall_runs = []
    timing_signatures = []
    last_timed_out = None
    for _ in range(args.wall_repeats):
        t0 = time.perf_counter()
        timed_out = invoke_solver()
        wall_runs.append(time.perf_counter() - t0)
        timing_signatures.append(result_signature(timed_out))
        last_timed_out = timed_out
        if args.wall_repeats > 1:
            del timed_out
    wall = statistics.median(wall_runs)
    timing_repeats_equal = all(
        sig == timing_signatures[0] for sig in timing_signatures[1:]
    )
    timed_signature = timing_signatures[0]

    two_pass_equal = None
    counted_wall = None
    f2_by_stage = {}
    f2_totals = {k: 0 for k in f2_keys}
    f2_totals["total"] = 0
    ec_by_stage = {}
    ec_totals = {"add": 0, "mul": 0, "total": 0}
    stage_timings = {}
    stage_calls = {}

    if negative is None:
        state = {
            "stage": "solve_body",
            "f2": {},
            "ec": {},
            "timings": {},
            "calls": {},
        }

        def bump(mapping: dict, stage: str, key: str) -> None:
            bucket = mapping.setdefault(stage, {})
            bucket[key] = bucket.get(key, 0) + 1

        def stage_wrap(name: str, fn):
            def wrapped(*a, **kw):
                previous = state["stage"]
                state["stage"] = name
                state["calls"][name] = state["calls"].get(name, 0) + 1
                t0 = time.perf_counter()
                try:
                    return fn(*a, **kw)
                finally:
                    state["timings"][name] = state["timings"].get(name, 0.0) + (
                        time.perf_counter() - t0
                    )
                    state["stage"] = previous
            return wrapped

        original_f2 = {k: getattr(base.F2, k) for k in f2_keys}
        for key, original in original_f2.items():
            def wrapped_f2(self, *a, _key=key, _orig=original):
                bump(state["f2"], state["stage"], _key)
                return _orig(self, *a)
            setattr(base.F2, key, wrapped_f2)

        orig_ec_add = full._ec_add_fp
        orig_ec_mul = full._ec_mul_fp

        def wrapped_ec_add(*a):
            bump(state["ec"], state["stage"], "add")
            return orig_ec_add(*a)

        def wrapped_ec_mul(*a):
            bump(state["ec"], state["stage"], "mul")
            return orig_ec_mul(*a)

        full._ec_add_fp = wrapped_ec_add
        full._ec_mul_fp = wrapped_ec_mul

        def patch(module, attr: str, stage: str) -> None:
            if hasattr(module, attr):
                setattr(module, attr, stage_wrap(stage, getattr(module, attr)))

        if args.solver == "baseline":
            patch(full, "_e3_basis", "E3_basis")
            patch(base, "find_E3_points", "E3_scan")
            patch(full, "_frames_y", "frames")
            patch(full, "_solve_K", "K_solve")
            patch(full, "_k_and_frame_assertions", "K_assertions")
            patch(full, "_dual_frame_derivatives", "K_derivatives")
        else:
            patch(route, "_algebraic_e3_points_fast", "E3_algebraic")
            patch(full, "_frames_y", "frames")
            patch(deep, "fast_k", "K_solve")
            patch(route, "_fast_k_assertions", "K_assertions")
            patch(sb, "extract_B", "B_extract")
            patch(route, "_precompute_eval_tables", "eval_tables")
            patch(route, "_eval_labels_batch", "label_sums")
            patch(deep, "analytic_dl", "analytic_D_dD")
            patch(route, "_ev", "frame_eval")
            patch(full, "_ec_mul", "recovery_verify")

        del last_timed_out
        t0 = time.perf_counter()
        out = invoke_solver()
        counted_wall = time.perf_counter() - t0
        two_pass_equal = (
            timing_repeats_equal and result_signature(out) == timed_signature
        )

        for stage, counts in state["f2"].items():
            row = {k: counts.get(k, 0) for k in f2_keys}
            row["total"] = sum(row.values())
            f2_by_stage[stage] = row
        f2_totals = {
            k: sum(row[k] for row in f2_by_stage.values()) for k in f2_keys
        }
        f2_totals["total"] = sum(f2_totals.values())

        ec_by_stage = {
            stage: {
                "add": counts.get("add", 0),
                "mul": counts.get("mul", 0),
                "total": counts.get("add", 0) + counts.get("mul", 0),
            }
            for stage, counts in state["ec"].items()
        }
        ec_totals = {
            "add": sum(row["add"] for row in ec_by_stage.values()),
            "mul": sum(row["mul"] for row in ec_by_stage.values()),
        }
        ec_totals["total"] = ec_totals["add"] + ec_totals["mul"]
        stage_timings = state["timings"]
        stage_calls = state["calls"]
    else:
        out = last_timed_out

    metadata = {}
    for key in (
        "K_rows_built", "K_rank_flint", "K_times_seconds",
        "K_bad_pairs", "derivative_bad_pairs", "derivative_pairs_checked",
        "point_table_ec_add_calls", "point_table_q_index", "B_extract",
        "wall_seconds",
    ):
        if key in out:
            metadata[key] = canonicalize(out[key])

    if args.solver == "baseline":
        structural = {
            "e3_square_table_entries": p * p,
            "e3_x_candidates_scanned": p * p,
            "k_value_pairs": r * r,
            "label_sum_plane_points": r * r,
            "label_sum_labels_per_point": 81,
            "label_sum_derivative_directions_per_point": 4,
            "origin_line_points": r,
            "to_entries": 81 * 81,
            "rank_matrix_entries": 81 * 81,
        }
    else:
        structural = {
            "e3_psi3_degree": 4,
            "k_rows_built": out.get("K_rows_built"),
            "k_rank_flint": out.get("K_rank_flint"),
            "k_value_pairs": r * r,
            "k_derivative_pairs_checked": out.get("derivative_pairs_checked"),
            "label_sum_plane_points": r * r,
            "label_sum_batched_sums": 3,
            "origin_line_points": r,
            "to_entries": 81 * 81,
            "rank_matrix_entries": 81 * 81,
        }

    payload = {
        "solver": args.solver,
        "negative": args.negative,
        "rc": 0,
        "wall_seconds": wall,
        "wall_runs_seconds": wall_runs,
        "wall_aggregate": "median",
        "wall_scope": "uninstrumented clean solver passes",
        "instrumented_wall_seconds": counted_wall,
        "two_pass_equal": two_pass_equal,
        "timing_repeats_equal": timing_repeats_equal,
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "outputs": {k: canonicalize(out[k]) for k in KEYS},
        "output_sha256": sha256_json({k: canonicalize(out[k]) for k in KEYS}),
        "D_dD_K_sha256": {
            "D": sha256_json(out["_D"]) if "_D" in out else "not-exposed",
            "dD": sha256_json(out["_dD"]) if "_dD" in out else "not-exposed",
            "K": sha256_json(out["_K"]) if "_K" in out else "not-exposed",
        },
        "f2_counts": f2_totals,
        "f2_by_stage": f2_by_stage,
        "ec_counts": ec_totals,
        "ec_by_stage": ec_by_stage,
        "stage_timings_s": {
            k: round(v, 6) for k, v in sorted(stage_timings.items())
        },
        "stage_timings_scope": "instrumented counting pass; not used for wall ratio",
        "stage_calls": dict(sorted(stage_calls.items())),
        "metadata": metadata,
        "structural_counts": structural,
        "no_q_index": (
            out.get("point_table_q_index", "absent") is None
            if args.solver == "route" else None
        ),
    }
    print(json.dumps(payload, sort_keys=True))
    return 0


def run_worker(
    root: Path,
    solver: str,
    fixture: dict,
    negative: str = "none",
    wall_repeats: int = 1,
) -> dict:
    command = [
        sys.executable,
        str(Path(__file__).resolve()),
        "--worker",
        "--root", str(root),
        "--solver", solver,
        "--p", str(fixture["p"]),
        "--A", str(fixture["A"]),
        "--B", str(fixture["B"]),
        "--P", str(fixture["P"][0]), str(fixture["P"][1]),
        "--Q", str(fixture["Q"][0]), str(fixture["Q"][1]),
        "--r", str(fixture["r"]),
        "--negative", negative,
        "--wall-repeats", str(wall_repeats),
    ]
    env = dict(os.environ, **PINNED_ENV)
    proc = subprocess.run(command, text=True, capture_output=True, env=env)
    if proc.returncode != 0:
        return {
            "solver": solver,
            "negative": negative,
            "rc": proc.returncode,
            "error": proc.stderr[-4000:],
            "command": command,
        }
    try:
        result = json.loads(proc.stdout)
    except json.JSONDecodeError:
        return {
            "solver": solver,
            "negative": negative,
            "rc": proc.returncode,
            "error": proc.stdout[-4000:],
            "command": command,
        }
    result["command"] = command
    result["rc"] = proc.returncode
    return result


def equality_and_reference_checks(
    baseline: dict,
    candidate: dict,
    deep_reference: dict | None,
    fixture: dict,
) -> dict:
    if baseline.get("rc") != 0 or candidate.get("rc") != 0:
        return {
            "both_ran": False,
            "all_21_equal": False,
            "reference_D_dD_K_equal": False,
            "public_scalar_verified": False,
            "candidate_ok": False,
            "no_q_index": False,
        }
    key_equality = {
        key: baseline["outputs"][key] == candidate["outputs"][key] for key in KEYS
    }
    ref_equal = None
    if deep_reference is not None and deep_reference.get("rc") == 0:
        ref_equal = candidate.get("D_dD_K_sha256") == {
            "D": deep_reference["D_sha256"],
            "dD": deep_reference["dD_sha256"],
            "K": deep_reference["K_sha256"],
        }
    return {
        "both_ran": True,
        "baseline_two_pass_equal": baseline.get("two_pass_equal") is True,
        "candidate_two_pass_equal": candidate.get("two_pass_equal") is True,
        "baseline_timing_repeats_equal": baseline.get("timing_repeats_equal") is True,
        "candidate_timing_repeats_equal": candidate.get("timing_repeats_equal") is True,
        "all_21_equal": all(key_equality.values()),
        "key_equality": key_equality,
        "reference_D_dD_K_equal": ref_equal,
        "public_scalar_verified": (
            candidate["outputs"]["eq_ok"] is True
            and candidate["outputs"]["t_hat"] == fixture["t"]
        ),
        "candidate_ok": candidate["outputs"]["ok"] is True,
        "no_q_index": candidate.get("no_q_index") is True,
    }


def negative_check(result: dict) -> dict:
    if result.get("rc") != 0:
        return {"passed": False, "rc": result.get("rc"), "error": result.get("error")}
    outputs = result["outputs"]
    return {
        "passed": outputs["ok"] is False,
        "ok": outputs["ok"],
        "eq_ok": outputs["eq_ok"],
        "t_hat": outputs["t_hat"],
        "zeros": outputs["zeros"],
        "simple": outputs["simple"],
        "multi": outputs["multi"],
        "K_bad_pairs": outputs["K_bad_pairs"],
        "derivative_bad_pairs": outputs["derivative_bad_pairs"],
    }


def ratio_row(baseline: dict, candidate: dict) -> dict:
    base_f2 = baseline.get("f2_counts", {}).get("total")
    cand_f2 = candidate.get("f2_counts", {}).get("total")
    base_wall = baseline.get("wall_seconds")
    cand_wall = candidate.get("wall_seconds")
    ratios = {}
    if base_f2 and cand_f2:
        ratios["f2_total"] = base_f2 / cand_f2
        ratios["f2_threshold_max_integer_total"] = base_f2 // 100
    for key in ("mul", "add", "sub", "inv", "scale"):
        b = baseline.get("f2_counts", {}).get(key)
        c = candidate.get("f2_counts", {}).get(key)
        if b and c:
            ratios[f"f2_{key}"] = b / c
    if base_wall and cand_wall:
        ratios["wall"] = base_wall / cand_wall
        ratios["wall_min_observed_pair"] = (
            min(baseline.get("wall_runs_seconds", [base_wall]))
            / max(candidate.get("wall_runs_seconds", [cand_wall]))
        )
        ratios["wall_max_observed_pair"] = (
            max(baseline.get("wall_runs_seconds", [base_wall]))
            / min(candidate.get("wall_runs_seconds", [cand_wall]))
        )
        ratios["wall_threshold_seconds"] = base_wall / 100.0
    return ratios


def build_stage_manifest(canonical: dict) -> list[dict]:
    base = canonical["baseline"]
    cand = canonical["candidate"]
    bs = base.get("structural_counts", {})
    cs = cand.get("structural_counts", {})

    def f2_total(row: dict, stage: str) -> int:
        return row.get("f2_by_stage", {}).get(stage, {}).get("total", 0)

    def ec_total(row: dict, stage: str) -> int:
        return row.get("ec_by_stage", {}).get(stage, {}).get("total", 0)

    return [
        {
            "stage": "E3 construction / etale",
            "baseline": {
                "structural": {
                    "square_table_entries": bs.get("e3_square_table_entries"),
                    "x_candidates_scanned": bs.get("e3_x_candidates_scanned"),
                },
                "f2_calls": f2_total(base, "E3_scan") + f2_total(base, "E3_basis"),
                "wall_s": base.get("stage_timings_s", {}).get("E3_basis", 0.0),
            },
            "candidate": {
                "structural": {"psi3_degree": cs.get("e3_psi3_degree")},
                "f2_calls": f2_total(cand, "E3_algebraic"),
                "wall_s": cand.get("stage_timings_s", {}).get("E3_algebraic", 0.0),
            },
            "common_exact_unit": False,
        },
        {
            "stage": "K solve / K row generation",
            "baseline": {
                "ec_boundary_calls": ec_total(base, "K_solve"),
                "f2_calls": f2_total(base, "K_solve"),
                "wall_s": base.get("stage_timings_s", {}).get("K_solve", 0.0),
            },
            "candidate": {
                "rows_built": cs.get("k_rows_built"),
                "rank_flint": cs.get("k_rank_flint"),
                "ec_boundary_calls": ec_total(cand, "K_solve"),
                "f2_calls": f2_total(cand, "K_solve"),
                "wall_s": cand.get("stage_timings_s", {}).get("K_solve", 0.0),
            },
            "common_exact_unit": False,
        },
        {
            "stage": "K coherence (values + derivatives)",
            "baseline": {
                "r2_value_pairs": bs.get("k_value_pairs"),
                "f2_calls": f2_total(base, "K_assertions") + f2_total(base, "K_derivatives"),
                "wall_s": base.get("stage_timings_s", {}).get("K_assertions", 0.0),
            },
            "candidate": {
                "r2_value_pairs": cs.get("k_value_pairs"),
                "derivative_pairs_checked": cs.get("k_derivative_pairs_checked"),
                "f2_calls": f2_total(cand, "K_assertions"),
                "wall_s": cand.get("stage_timings_s", {}).get("K_assertions", 0.0),
            },
            "common_exact_unit": False,
        },
        {
            "stage": "public point table + plane/B extraction",
            "baseline": {
                "point_table_form": "inline (r-1) repeated scalar multiplications + 8 linear combinations",
                "ec_boundary_calls_solve_body": ec_total(base, "solve_body"),
                "f2_calls": None,
                "f2_note": "folded into the inline solve_body count; not separately isolated",
            },
            "candidate": {
                "point_table_ec_add_calls": cand.get("metadata", {}).get(
                    "point_table_ec_add_calls"
                ),
                "B_extract_ec_adds": cand.get("metadata", {}).get(
                    "B_extract", {}
                ).get("ec_add_calls_total"),
                "B_extract_lll_steps": cand.get("metadata", {}).get(
                    "B_extract", {}
                ).get("lll_steps"),
                "ec_boundary_calls": ec_total(cand, "B_extract"),
                "f2_calls": f2_total(cand, "B_extract"),
                "wall_s": cand.get("stage_timings_s", {}).get("B_extract", 0.0),
            },
            "common_exact_unit": False,
        },
        {
            "stage": "frames + Tables",
            "baseline": {
                "f2_calls": f2_total(base, "frames"),
                "wall_s": base.get("stage_timings_s", {}).get("frames", 0.0),
            },
            "candidate": {
                "f2_calls": f2_total(cand, "frames") + f2_total(cand, "eval_tables"),
                "wall_s": (
                    cand.get("stage_timings_s", {}).get("frames", 0.0)
                    + cand.get("stage_timings_s", {}).get("eval_tables", 0.0)
                ),
            },
            "common_exact_unit": False,
        },
        {
            "stage": "label sums / structural D and dD",
            "baseline": {
                "r2_plane_points": bs.get("label_sum_plane_points"),
                "labels_per_point": bs.get("label_sum_labels_per_point"),
                "derivatives_per_point": bs.get(
                    "label_sum_derivative_directions_per_point"
                ),
                "f2_calls": f2_total(base, "solve_body"),
                "f2_note": "solve_body also contains origin/To/rank/gradients/recovery",
                "wall_s": None,
            },
            "candidate": {
                "r2_plane_points": cs.get("label_sum_plane_points"),
                "batched_label_sums": cs.get("label_sum_batched_sums"),
                "f2_calls_in_batch": f2_total(cand, "label_sums"),
                "f2_calls_in_analytic_dD": f2_total(cand, "analytic_D_dD"),
                "wall_s": (
                    cand.get("stage_timings_s", {}).get("label_sums", 0.0)
                    + cand.get("stage_timings_s", {}).get("analytic_D_dD", 0.0)
                ),
            },
            "common_exact_unit": False,
            "hidden_r2_in_f2_counter": True,
        },
        {
            "stage": "origin, To, rank, gradients, recovery/verification",
            "baseline": {
                "origin_line_points": bs.get("origin_line_points"),
                "to_entries": bs.get("to_entries"),
                "rank_matrix_entries": bs.get("rank_matrix_entries"),
                "f2_calls": f2_total(base, "solve_body"),
                "f2_note": "same combined inline solve_body count as the label-sums row",
                "ec_boundary_calls_solve_body": ec_total(base, "solve_body"),
            },
            "candidate": {
                "origin_line_points": cs.get("origin_line_points"),
                "to_entries": cs.get("to_entries"),
                "rank_matrix_entries": cs.get("rank_matrix_entries"),
                "frame_eval_f2_calls": f2_total(cand, "frame_eval"),
                "route_body_f2_calls": f2_total(cand, "solve_body"),
                "recovery_verify_ec_calls": ec_total(cand, "recovery_verify"),
                "recovery_verify_f2_calls": f2_total(cand, "recovery_verify"),
            },
            "common_exact_unit": False,
        },
    ]


def evaluate_gate(
    fixture_rows: dict,
    canonical_checks: dict,
    negatives: dict,
) -> tuple[dict, dict]:
    canonical = fixture_rows["canonical"]
    ratios = canonical["ratios"]
    wall_ratio = ratios["wall"]
    f2_ratio = ratios["f2_total"]
    r2_remains = (
        canonical["candidate"]["structural_counts"]["label_sum_plane_points"] > 0
        and canonical["candidate"]["structural_counts"]["k_value_pairs"] > 0
    )
    correctness = (
        canonical_checks["all_21_equal"]
        and canonical_checks["baseline_two_pass_equal"]
        and canonical_checks["candidate_two_pass_equal"]
        and canonical_checks["baseline_timing_repeats_equal"]
        and canonical_checks["candidate_timing_repeats_equal"]
        and canonical_checks["reference_D_dD_K_equal"] is True
        and canonical_checks["public_scalar_verified"]
        and canonical_checks["candidate_ok"]
        and canonical_checks["no_q_index"]
        and negatives["nonisotropic"]["passed"]
        and negatives["mu"]["passed"]
    )
    all_scaling_equal = all(
        row["checks"]["all_21_equal"]
        and row["checks"]["baseline_two_pass_equal"]
        and row["checks"]["candidate_two_pass_equal"]
        and row["checks"]["baseline_timing_repeats_equal"]
        and row["checks"]["candidate_timing_repeats_equal"]
        and row["checks"]["public_scalar_verified"]
        and row["checks"]["candidate_ok"]
        and row["checks"]["no_q_index"]
        for name, row in fixture_rows.items()
    )
    exact_complete = False
    wall_pass = wall_ratio >= 100.0
    f2_partial_pass = f2_ratio >= 100.0
    gate_pass = correctness and all_scaling_equal and wall_pass
    checks = {
        "same_instance": True,
        "canonical_correctness": correctness,
        "all_scaling_controls_equal": all_scaling_equal,
        "negative_controls_pass": (
            negatives["nonisotropic"]["passed"] and negatives["mu"]["passed"]
        ),
        "instrumentation_two_pass_equal": (
            canonical_checks.get("baseline_two_pass_equal") is True
            and canonical_checks.get("candidate_two_pass_equal") is True
        ),
        "timing_repeat_outputs_equal": (
            canonical_checks.get("baseline_timing_repeats_equal") is True
            and canonical_checks.get("candidate_timing_repeats_equal") is True
        ),
        "no_q_index": canonical_checks["no_q_index"],
        "r2_work_present": r2_remains,
        "r2_work_explicitly_manifested": True,
        "r2_work_visible_outside_f2_counter": True,
        "homogeneous_exact_operation_total_complete": exact_complete,
        "canonical_f2_only_ratio_ge_100": f2_partial_pass,
        "canonical_wall_ratio_ge_100": wall_pass,
        "full_route_100x_pass": gate_pass,
        "partial_f2_crosses_100_but_wall_below_100": [
            name for name, row in fixture_rows.items()
            if row["ratios"].get("f2_total", 0.0) >= 100.0
            and row["ratios"].get("wall", 0.0) < 100.0
        ],
    }
    if gate_pass:
        verdict = {
            "status": "Verified",
            "claim_100x": True,
            "metric": "same-runner full-route wall seconds",
            "reason": "all exact checks pass and measured wall ratio is >=100x",
        }
    else:
        verdict = {
            "status": "Blocked",
            "claim_100x": False,
            "metric": "none (canonical wall ratio below 100x and no complete homogeneous exact total)",
            "reason": (
                f"canonical full-route wall ratio is {wall_ratio:.6f}x "
                f"and canonical partial F2 ratio is {f2_ratio:.6f}x"
            ),
        }
    return checks, verdict


def build_gate(args: argparse.Namespace) -> dict:
    repo = Path(__file__).resolve().parents[1]
    temp_dirs = []
    if args.baseline_root:
        baseline_root = Path(args.baseline_root).resolve()
        baseline_source = str(baseline_root)
    else:
        temp = tempfile.TemporaryDirectory(prefix="owf-100x-baseline-")
        temp_dirs.append(temp)
        baseline_root = Path(temp.name)
        materialize_archive(repo, args.baseline_rev, baseline_root)
        baseline_source = f"clean git archive {args.baseline_rev}"

    if args.candidate_root:
        candidate_root = Path(args.candidate_root).resolve()
        candidate_source = str(candidate_root)
    else:
        temp = tempfile.TemporaryDirectory(prefix="owf-100x-candidate-")
        temp_dirs.append(temp)
        candidate_root = Path(temp.name)
        materialize_archive(repo, args.candidate_rev, candidate_root)
        candidate_source = f"clean git archive {args.candidate_rev}"

    try:
        fixture_rows = {}
        for name, fixture in FIXTURES.items():
            baseline = run_worker(
                baseline_root, "baseline", fixture, wall_repeats=args.wall_repeats
            )
            candidate = run_worker(
                candidate_root, "route", fixture, wall_repeats=args.wall_repeats
            )
            deep_reference = None
            if name == "canonical":
                deep_reference = run_worker(
                    candidate_root, "deep", fixture, wall_repeats=1
                )
            checks = equality_and_reference_checks(
                baseline, candidate, deep_reference, fixture
            )
            fixture_rows[name] = {
                "fixture": fixture,
                "baseline": baseline,
                "candidate": candidate,
                "deep_reference": deep_reference,
                "checks": checks,
                "ratios": ratio_row(baseline, candidate),
            }

        canonical_fixture = FIXTURES["canonical"]
        neg_noniso_base = run_worker(
            baseline_root, "baseline", canonical_fixture, "nonisotropic", 1
        )
        neg_noniso_route = run_worker(
            candidate_root, "route", canonical_fixture, "nonisotropic", 1
        )
        neg_mu_base = run_worker(
            baseline_root, "baseline", canonical_fixture, "mu", 1
        )
        neg_mu_route = run_worker(
            candidate_root, "route", canonical_fixture, "mu", 1
        )
        negatives = {
            "nonisotropic": {
                "baseline": negative_check(neg_noniso_base),
                "candidate": negative_check(neg_noniso_route),
            },
            "mu": {
                "baseline": negative_check(neg_mu_base),
                "candidate": negative_check(neg_mu_route),
            },
        }
        negatives["nonisotropic"]["passed"] = (
            negatives["nonisotropic"]["baseline"]["passed"]
            and negatives["nonisotropic"]["candidate"]["passed"]
        )
        negatives["mu"]["passed"] = (
            negatives["mu"]["baseline"]["passed"]
            and negatives["mu"]["candidate"]["passed"]
        )

        checks, verdict = evaluate_gate(
            fixture_rows, fixture_rows["canonical"]["checks"], negatives
        )
        canonical_ratios = fixture_rows["canonical"]["ratios"]
        thresholds = {
            "canonical_f2_exact_ratio_target": 100.0,
            "canonical_f2_exact_max_integer_total": canonical_ratios[
                "f2_threshold_max_integer_total"
            ],
            "canonical_f2_exact_fractional_total": (
                fixture_rows["canonical"]["baseline"]["f2_counts"]["total"] / 100.0
            ),
            "canonical_wall_ratio_target": 100.0,
            "canonical_wall_threshold_seconds": canonical_ratios[
                "wall_threshold_seconds"
            ],
            "note": "wall threshold is host/run dependent; F2 threshold is exact but partial",
        }
        canonical_row = fixture_rows["canonical"]
        canonical_base = canonical_row["baseline"]
        canonical_cand = canonical_row["candidate"]
        denominator = {
            "primary_instance": "canonical",
            "instance": canonical_fixture,
            "baseline_solver": "4db063b8dc1576adcc02ea3759137819d7f728f1:prototypes/geom_e2e_full.py:solve_public",
            "candidate_solver": f"{args.candidate_rev}:scripts/s3_b_full_route.py:_scalable_route",
            "full_route_boundary": (
                "public-input call through E3/etale, frames, K solve+coherence, point table/B extraction, "
                "label sums/analytic D,dD, origin/To/rank, gradient, recovery and [t_hat]P=Q, and all fixed checks"
            ),
            "exact_adapter_denominator": {
                "unit": "one F2 adapter call (mul/add/sub/inv/scale)",
                "baseline_total": canonical_base["f2_counts"]["total"],
                "baseline_counts": canonical_base["f2_counts"],
                "candidate_total": canonical_cand["f2_counts"]["total"],
                "ratio": canonical_row["ratios"]["f2_total"],
                "scope": "exact, but partial: excludes direct F_p/EC/Python, NumPy and FLINT work",
                "threshold_100x_max_integer": thresholds[
                    "canonical_f2_exact_max_integer_total"
                ],
            },
            "wall_denominator": {
                "unit": "same-runner uninstrumented solver wall seconds (median of runs)",
                "baseline_median_seconds": canonical_base["wall_seconds"],
                "baseline_runs_seconds": canonical_base["wall_runs_seconds"],
                "candidate_median_seconds": canonical_cand["wall_seconds"],
                "candidate_runs_seconds": canonical_cand["wall_runs_seconds"],
                "ratio": canonical_row["ratios"]["wall"],
                "ratio_observed_range": [
                    canonical_row["ratios"]["wall_min_observed_pair"],
                    canonical_row["ratios"]["wall_max_observed_pair"],
                ],
                "threshold_seconds": thresholds["canonical_wall_threshold_seconds"],
                "scope": "includes every executed stage and unmeasured F_p/EC/NumPy/FLINT work; host dependent",
            },
            "stage_vector": [
                "E3 construction/etale",
                "norm_W/frame shifts",
                "frames C/dC and eval tables",
                "K row generation/RREF",
                "K value+derivative coherence",
                "public point table/plane/B extraction",
                "label sums/analytic D,dD",
                "gradient/ratio groups",
                "origin/To/rank",
                "recovery and [t_hat]P=Q",
            ],
            "primary_gate_metric": (
                "measured same-runner full-route wall ratio >=100x, or a future complete homogeneous "
                "exact operation ledger covering every stage; the F2 adapter total is a supporting exact count"
            ),
        }
        receipt = {
            "gate": "s3-100x-acceptance-gate",
            "schema": "owf-100x-acceptance-v1",
            "created_utc_epoch": time.time(),
            "invocation": shlex.join([sys.executable, *sys.argv]),
            "tool_versions": tool_versions(),
            "environment": dict(PINNED_ENV),
            "baseline": {
                "revision": args.baseline_rev,
                "root_source": baseline_source,
                "entry": "prototypes/geom_e2e_full.py:solve_public",
                "source_sha256": file_hashes(baseline_root),
            },
            "candidate": {
                "revision": args.candidate_rev,
                "root_source": candidate_source,
                "entry": "scripts/s3_b_full_route.py:_scalable_route",
                "source_sha256": file_hashes(candidate_root),
            },
            "harness_sha256": sha256_bytes(Path(__file__).read_bytes()),
            "fixtures": FIXTURES,
            "fixture_set_sha256": sha256_json(FIXTURES),
            "denominator": denominator,
            "accounting": {
                "same_instance": "baseline and candidate receive identical public (p,A,B,P,Q,r); t is never passed",
                "measurement_boundary": (
                    "public call through all solver stages, checks and [t_hat]P=Q; negative controls "
                    "and imports/F2 warmup are outside the timed solve"
                ),
                "execution": (
                    "fresh warm child process per solver; same interpreter and single-thread environment"
                ),
                "exact_f2_unit": "one F2 adapter call (mul/add/sub/inv/scale)",
                "f2_counter_scope": (
                    "exact for calls through base.F2; omits direct F_p arithmetic, EC/Python, NumPy, FLINT "
                    "and other code outside the adapter boundary"
                ),
                "full_route_wall_scope": (
                    "includes every executed solver stage and all Python/F_p/NumPy/FLINT/EC overhead"
                ),
                "ec_boundary_unit": "one call at geom_e2e_full._ec_add_fp or _ec_mul_fp, reported separately",
                "full_route_boundary_stages": [
                    "E3 construction/etale", "norm_W/frame shifts", "frames C/dC",
                    "K row generation/RREF", "K value+derivative coherence",
                    "public point table/plane/B extraction", "label sums/analytic D,dD",
                    "gradient/ratio groups", "origin/T_o/rank", "recovery and [t_hat]P=Q",
                    "21-key observable construction and checks",
                ],
                "excluded_from_timed_solve": [
                    "module imports", "F2 warmup", "test-fixture Q construction",
                    "negative-control runs", "parent archive extraction and JSON serialization",
                ],
                "hidden_work_rule": (
                    "no stage may be dropped or moved outside the manifest; r^2 work must be stated explicitly"
                ),
            },
            "stage_scorecard": build_stage_manifest(fixture_rows["canonical"]),
            "fixture_results": fixture_rows,
            "negative_controls": negatives,
            "thresholds": thresholds,
            "checks": checks,
            "verdict": verdict,
            "limits": [
                "finite canonical p=19/r=13 primary instance plus p37/r31 and p67/r73 scaling controls",
                "F2 counts are exact but partial; full-route wall includes unmeasured F_p/EC/NumPy/FLINT work",
                "wall time varies by host/run; exact counts and output hashes are deterministic",
                "current route retains r^2 label sums and r^2 K coherence value pairs",
                "no asymptotic, 256-bit, upstream-parity, or GPU claim is made",
            ],
            "evidence_needed_to_flip": [
                "fresh candidate revision with same public instance and all 21 keys, D/dD/K, [t_hat]P=Q, negatives and no_q_index checks passing",
                "complete stage manifest with no dropped or moved stage; previously unwrapped F_p/EC/NumPy/FLINT work explicitly counted or included in wall",
                "same-runner full-route wall ratio >= 100x, or a complete homogeneous exact cost ledger with ratio >= 100x",
                "canonical F2 diagnostic total <= 4,401 if F2 is used as a supporting unit (exact 440,167/100 = 4,401.67)",
                "independent clean replay over canonical plus scaling controls; if an asymptotic claim is made, explicit elimination or proof of the r^2 label-sum and K-coherence stages",
            ],
        }
        return receipt
    finally:
        for temp in temp_dirs:
            temp.cleanup()


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--root", help=argparse.SUPPRESS)
    parser.add_argument("--solver", choices=("baseline", "route", "deep"), help=argparse.SUPPRESS)
    parser.add_argument("--p", type=int, help=argparse.SUPPRESS)
    parser.add_argument("--A", type=int, help=argparse.SUPPRESS)
    parser.add_argument("--B", type=int, help=argparse.SUPPRESS)
    parser.add_argument("--P", type=int, nargs=2, help=argparse.SUPPRESS)
    parser.add_argument("--Q", type=int, nargs=2, help=argparse.SUPPRESS)
    parser.add_argument("--r", type=int, help=argparse.SUPPRESS)
    parser.add_argument(
        "--negative", choices=("none", "nonisotropic", "mu"), default="none",
        help=argparse.SUPPRESS,
    )
    parser.add_argument("--baseline-rev", default=FROZEN_BASELINE)
    parser.add_argument("--candidate-rev", default=DEFAULT_CANDIDATE)
    parser.add_argument("--baseline-root")
    parser.add_argument("--candidate-root")
    parser.add_argument("--write-json")
    parser.add_argument("--wall-repeats", type=int, default=3)
    args = parser.parse_args(argv)

    if args.worker:
        return stage_worker(args)

    receipt = build_gate(args)
    rendered = json.dumps(receipt, indent=2, sort_keys=True) + "\n"
    if args.write_json:
        Path(args.write_json).write_text(rendered)
    print(rendered, end="")
    return 0 if receipt["verdict"]["claim_100x"] or receipt["verdict"]["status"] == "Blocked" else 1


if __name__ == "__main__":
    raise SystemExit(main())
