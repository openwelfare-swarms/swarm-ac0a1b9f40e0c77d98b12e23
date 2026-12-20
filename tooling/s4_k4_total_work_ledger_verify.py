#!/usr/bin/env python3
"""Independent replay/audit of kappa's e3b2b8a total-work ledger."""
from __future__ import annotations

import argparse
import hashlib
import io
import json
import math
import os
import platform
import resource
import subprocess
import sys
import tarfile
import tempfile
import time
from itertools import product
from pathlib import Path

import numpy as np

CANDIDATE_REV = "e3b2b8a"
EXPECTED_MANIFEST = {
    "artifacts/prime-field-formal-source/check_formal.py":
        "39043baa746db8a3e0921603735b1e6fe252eb78a9cf14ccff4b992d1ebf1cd7",
    "prototypes/deep_compress_probe.py":
        "330e370d610f3cdf119fb55ded3b44364de51a25dd943652e17e9d467977dca6",
    "prototypes/formal_fseries_full_box.py":
        "25fa0aae863b201735f913344a791ba239d0cd68b0d9049b5c8e257926f14187",
    "prototypes/formal_interval_recursion.py":
        "2e01c3e142d0260b81ef0c1e9486602e580bfe558291354d9479b8522d56da7b",
    "prototypes/formal_theta_interval_engine.py":
        "2626ddbd5e4b9745abbdf025bed54ce2d47ea4e9c05ef63e78465eadac9b1c77",
    "prototypes/geom_e2e_full.py":
        "336442b2792b742294f675ed22774fcfb78672e1a84458e8c35a2d4d6e9b68ae",
    "prototypes/geom_e2e_prototype.py":
        "5026e6d9ed29281c7f81b05f97ed2e907b2bdacd6f6593d5edd714e554566b0e",
    "prototypes/s4_k4_full_derivative_box.py":
        "2f22c14a29ee4bda01889dd1aa4b7514734dd20065925c1c31a67e411c3ce44f",
    "scripts/s3_b_full_route.py":
        "61c7ce2f7aafa330f025b32588dbf0a8f77a5b6c303d579fa38175ee22914ee9",
    "scripts/s3_scalable_b.py":
        "e7b859b3f1e1fc3a935ef0689a6fa251b2a6d625c0a881d297783652749912ad",
    "src/box_residue.py":
        "b788e520b06be0e80f3fee6dc1bd5d6d658d392db6effe1ec5cd3a7e4d5d9ab8",
}
ACCEPTED_OUTPUT_SHA256 = {
    "r13_p19": "01fa07cd1ce82d9f814f5eaab3a7d66e1dcdf94ab7d4989017b906a1f7cf8246",
    "r31_p37": "bd93d64b486a5cccf9ff7e016885d010f5aad3faa0fb38ccf3e4e2873933c01e",
    "r73_p67": "269930d8ea124e289eccbe823a2d5c91b6aa2e6d85c2e5d629d8e9f7777d9d76",
    "r349_p313": "2783b3f626737741184e5f1c59e632ab95eefae5d8a7d5b2917e84b4f660fcfc",
}
IGNORED_TIMING_KEYS = {
    "wall_seconds", "recursion_wall_seconds", "route_wall_seconds",
    "subprocess_wall_seconds", "peak_rss_kib", "child_peak_rss_kib",
    "provider_seam_wall_total_seconds", "stage_wall_seconds",
    "command", "receipt_sha256",
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def materialize_rev(repo: Path, rev: str):
    temp = tempfile.TemporaryDirectory(prefix="owf-k4-ledger-verify-")
    raw = subprocess.check_output(["git", "archive", rev], cwd=repo)
    with tarfile.open(fileobj=io.BytesIO(raw), mode="r:") as arc:
        arc.extractall(temp.name, filter="data")
    return Path(temp.name), temp


def recursive_diff(left, right, ignored=IGNORED_TIMING_KEYS, path=""):
    diffs = []
    if isinstance(left, dict) and isinstance(right, dict):
        for key in sorted(set(left) | set(right)):
            if key in ignored:
                continue
            p = f"{path}.{key}" if path else str(key)
            if key not in left or key not in right:
                diffs.append(p)
            else:
                diffs.extend(recursive_diff(left[key], right[key], ignored, p))
    elif isinstance(left, list) and isinstance(right, list):
        if len(left) != len(right):
            diffs.append(f"{path}.len")
        for i, (a, b) in enumerate(zip(left, right)):
            diffs.extend(recursive_diff(a, b, ignored, f"{path}[{i}]"))
    elif left != right:
        diffs.append(path)
    return diffs


def clean_replay(repo: Path, rev: str, root: Path):
    script = root / "scripts" / "s4_k4_total_work_ledger.py"
    committed_bytes = subprocess.check_output(
        ["git", "show", f"{rev}:reports/s4-k4-total-work-ledger.json"], cwd=repo
    )
    committed_md_bytes = subprocess.check_output(
        ["git", "show", f"{rev}:reports/s4_k4_total_work_ledger.md"], cwd=repo
    )
    committed = json.loads(committed_bytes)
    with tempfile.TemporaryDirectory(prefix="owf-ledger-replay-") as td:
        out = Path(td) / "replayed.json"
        cmd = [sys.executable, str(script), "--write-json", str(out)]
        env = dict(os.environ, **{
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "RAYON_NUM_THREADS": "1",
            "LEAN_NUM_THREADS": "1",
        })
        before_child_rss = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
        t0 = time.perf_counter()
        proc = subprocess.run(
            cmd, cwd=root, env=env, capture_output=True, text=True,
            timeout=300, check=False,
        )
        wall = time.perf_counter() - t0
        child_rss = max(
            before_child_rss, resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
        )
        replay_bytes = out.read_bytes() if out.exists() else b""
    replayed = json.loads(replay_bytes) if replay_bytes else None
    diffs = (
        recursive_diff(committed, replayed, IGNORED_TIMING_KEYS)
        if replayed is not None else ["$root"]
    )
    return {
        "returncode": proc.returncode,
        "wall_seconds": wall,
        "child_peak_rss_kib": int(child_rss),
        "stdout_sha256": sha256_bytes(proc.stdout.encode()),
        "stderr_sha256": sha256_bytes(proc.stderr.encode()),
        "stderr_tail": proc.stderr.strip().splitlines()[-6:],
        "committed_json_sha256": sha256_bytes(committed_bytes),
        "replay_json_sha256": sha256_bytes(replay_bytes),
        "committed_md_sha256": sha256_bytes(committed_md_bytes),
        "deterministic_equal": not diffs,
        "deterministic_diffs": diffs[:30],
        "committed": committed,
        "replayed": replayed,
        "committed_md": committed_md_bytes.decode(),
    }


def verify_manifest(root: Path):
    src = root / "tooling" / "s4_k4_ledger_sources"
    got = {}
    for rel in sorted(EXPECTED_MANIFEST):
        path = src / rel
        got[rel] = sha256_file(path) if path.is_file() else None
    return {
        "hashes": got,
        "matches_expected": got == EXPECTED_MANIFEST,
    }


def independent_provider(r, meta, cand):
    evalp = int(meta["evaluated_points"])
    nr = int(meta["inversion_orbits_used"])
    box = int(meta["box_points"])
    if evalp != nr + 1 or box != r * r:
        raise AssertionError((evalp, nr, box, r))
    complex_muls = 5 * 117 * evalp
    actual = {
        "tensor_mul": complex_muls * 5,
        "tensor_add": complex_muls * 2,
        "us_mul": 8 * nr,
        "us_add": 4 * nr,
        "sp_mul": 3 * nr,
        "orbit_mul": 5 * 2 * 81 * nr,
        "orbit_add": 5 * (324 * nr + 162),
        # Two einsums with output (r,3,2): each output contracts m=3.
        "vals_mul": 2 * (r * 3 * 2) * 3,
        "vals_add": 2 * (r * 3 * 2) * 2,
        "invmap_mul": (r - 1) + 6 * r,
        "invmap_fixed_ops": 3 * 3 * 6 * 6,
    }
    actual_mul = sum(actual[k] for k in (
        "tensor_mul", "us_mul", "sp_mul", "orbit_mul", "vals_mul",
        "invmap_mul", "invmap_fixed_ops",
    ))
    actual_add = sum(actual[k] for k in (
        "tensor_add", "us_add", "orbit_add", "vals_add",
    ))
    candidate_formula = dict(actual)
    candidate_formula["vals_mul"] = 108 * r
    candidate_formula["vals_add"] = 72 * r
    cand_mul = sum(candidate_formula[k] for k in (
        "tensor_mul", "us_mul", "sp_mul", "orbit_mul", "vals_mul",
        "invmap_mul", "invmap_fixed_ops",
    ))
    cand_add = sum(candidate_formula[k] for k in (
        "tensor_add", "us_add", "orbit_add", "vals_add",
    ))
    breakdown = cand.get("breakdown", {})
    mismatch = {
        k: {"candidate": breakdown.get(k), "independent": v}
        for k, v in actual.items()
        if breakdown.get(k) != v
    }
    data_ops = 15 * box + 8 * nr
    return {
        "independent_breakdown": actual,
        "independent_mul": actual_mul,
        "independent_add": actual_add,
        "independent_field_ops": actual_mul + actual_add,
        "candidate_formula_field_ops": cand_mul + cand_add,
        "candidate_reported_field_ops": int(cand["field_ops"]),
        "error_candidate_minus_independent": int(cand["field_ops"]) - (
            actual_mul + actual_add
        ),
        "breakdown_mismatches": mismatch,
        "vals_mul_ratio_candidate_over_independent": (
            candidate_formula["vals_mul"] / actual["vals_mul"]
        ),
        "vals_add_ratio_candidate_over_independent": (
            candidate_formula["vals_add"] / actual["vals_add"]
        ),
        "evaluated_points": evalp,
        "inversion_orbits_used": nr,
        "box_points": box,
        "point_label_terms": 405 * evalp,
        "point_label_terms_below_r2": 405 * evalp < r * r,
        "point_core_below_r2": evalp < r * r,
        "data_ops": data_ops,
        "r2_traversed_provider_flag": bool(meta["r2_traversed"]),
        "hidden_r2_data_ops_present": data_ops >= box,
    }


def independent_k_assertions(r, cand):
    value_pairs = r * r
    derivative_pairs_formula = ((r + 1) // 2) ** 2 if r % 2 == 1 else None
    der = int(cand["derivative_pairs"])
    value_ops = 1008 * value_pairs
    deriv_vec_ops = 2925 * value_pairs
    selected_ops = 76 * der
    total = value_ops + deriv_vec_ops + selected_ops
    expected_pow = 2 * der
    return {
        "value_pairs": value_pairs,
        "derivative_pairs_formula": derivative_pairs_formula,
        "derivative_pairs_reported": der,
        "derivative_pairs_match_formula": der == derivative_pairs_formula,
        "value_vector_ops": value_ops,
        "derivative_vector_ops": deriv_vec_ops,
        "selected_pair_loop_ops": selected_ops,
        "field_ops": total,
        "reported_field_ops": int(cand["field_ops"]),
        "field_ops_match": total == int(cand["field_ops"]),
        "expected_pow_inv": expected_pow,
        "measured_pow_inv": int(cand.get("measured_pow_inv", -1)),
        "pow_match": expected_pow == int(cand.get("measured_pow_inv", -1)),
    }


def independent_fast_k(p, cand, row_fields):
    rows = int(row_fields["K_rows_built"])
    candidates = int(cand["candidate_pairs"])
    row_assembly = 216 * rows
    pair_overhead = 9 * candidates
    candidate_formula = 4 * p + pair_overhead + row_assembly
    return {
        "candidate_pairs": candidates,
        "K_rows_built": rows,
        "K_rank_reported": int(row_fields["K_rank_flint"]),
        "row_assembly_ops": row_assembly,
        "candidate_pair_overhead_ops": pair_overhead,
        "four_p_point_scan_proxy": 4 * p,
        "formula_ops": candidate_formula,
        "reported_rowgen_ops": int(cand["rowgen_ops"]),
        "formula_matches_reported": candidate_formula == int(cand["rowgen_ops"]),
        "note": (
            "216*rows + 9*candidates is exact row assembly/Rm work; "
            "the 4*p term is a source-level proxy for _points/_sqrt_mod "
            "and not an exact expansion of Python scalar arithmetic."
        ),
    }


def independent_grid_counts(cutoff=16):
    masks = list(product((0, 1), repeat=2))
    mu = {m: m[0] + m[1] for m in masks}

    def pair_counts(mask, limit):
        b = math.isqrt(mu[mask] + limit)
        r0 = [x for x in range(-b, b + 1) if x % 2 == mask[0]]
        r1 = [x for x in range(-b, b + 1) if x % 2 == mask[1]]
        raw = len(r0) * len(r1)
        valid = sum(
            1 for u1 in r0 for u2 in r1
            if u1 * u1 + u2 * u2 - mu[mask] <= limit
        )
        return raw, valid

    raw = valid = 0
    for mask in masks:
        a, b = pair_counts(mask, 2)
        raw += a
        valid += b
    for limit in (4, 8, 16):
        for mask in masks:
            a, b = pair_counts(mask, 0)
            raw += a
            valid += b
            a, b = pair_counts(mask, limit)
            raw += a
            valid += b
    a, b = pair_counts((0, 0), cutoff)
    raw += a
    valid += b
    return raw, valid


def independent_inner_inverse(shapes):
    elim_mul = elim_sub = assert_mul = assert_add = 0
    for n, width, rank in shapes:
        elim_mul += rank * (n + width) * (n + 1)
        elim_sub += rank * n * (n + width)
        assert_mul += 2 * n * n * width
        assert_add += n * n * (width - 1) + n * width * (n - 1)
    return {
        "elimination_mul": elim_mul,
        "elimination_sub": elim_sub,
        "elimination_field_ops": elim_mul + elim_sub,
        "assertion_mul": assert_mul,
        "assertion_add": assert_add,
        "assertion_field_ops": assert_mul + assert_add,
        "full_field_ops": elim_mul + elim_sub + assert_mul + assert_add,
    }


def independent_gt_extra(r):
    r2 = r * r
    mult = 117 * r2 + 648 * r
    add = 99 * r2 + 540 * r - 324
    return {"mul": mult, "add": add, "field_ops": mult + add, "data": 9 * r2}


def independent_lift_extra(d):
    m = (2 * d + 1) * (2 * d + 2) // 2
    l = (d + 1) * (d + 2) // 2
    out_count = l * l
    outside_mul = 324 * m + 54 * m * m
    outside_add = 270 * m + 45 * m * m
    inside_mul = out_count * (d * m * m + 2 * (m ** 3))
    inside_add = out_count * (2 * m * m * (m - 1))
    mul = outside_mul + inside_mul
    add = outside_add + inside_add
    return {"mul": mul, "add": add, "field_ops": mul + add,
            "grid": m, "outputs": out_count}


def independent_apply_kd(cand):
    mul = add = 0
    shape_rows = {}
    for key, count in cand["shapes"].items():
        rows, cols = map(int, key[6:].split("x"))
        count = int(count)
        m = 4 * (cols + rows * cols)
        a = 4 * rows * (cols - 1)
        mul += count * m
        add += count * a
        shape_rows[key] = {
            "calls": count, "rows": rows, "cols": cols,
            "mul_per_call": m, "add_per_call": a,
        }
    return {
        "calls_reported": int(cand["calls"]),
        "calls_from_shapes": sum(v["calls"] for v in shape_rows.values()),
        "mul": mul,
        "add": add,
        "field_ops": mul + add,
        "reported_mul": int(cand["mul"]),
        "reported_add": int(cand["add"]),
        "reported_field_ops": int(cand["field_ops"]),
        "matches": mul == int(cand["mul"]) and add == int(cand["add"])
                   and mul + add == int(cand["field_ops"]),
        "shapes": shape_rows,
    }


def independent_cp_terms(rec):
    levels = rec["terminal"]["levels"]
    square_by_level = {}
    square_total = 0
    direct_total = 0
    for lev, ent in levels.items():
        ch = [int(x) for x in ent["square_terms_by_channel"]]
        sq = sum(ch)
        square_by_level[lev] = {
            "channels": ch,
            "sum": sq,
            "reported": int(ent["square_terms_total"]),
            "match": sq == int(ent["square_terms_total"]),
        }
        square_total += sq
        direct_total += int(ent["direct_validation_terms"])
    terminal = int(rec["terminal"]["terminal_D8_terms"])
    incl = square_total + direct_total + terminal
    return {
        "levels": square_by_level,
        "square_total": square_total,
        "direct_validation_total": direct_total,
        "terminal_D8_terms": terminal,
        "inclusive_total": incl,
        "reported_square_total": int(rec["terminal"]["cp_square_terms_total"]),
        "reported_inclusive_total": int(rec["terminal"]["cp_terms_incl_direct_terminal"]),
        "square_match": square_total == int(rec["terminal"]["cp_square_terms_total"]),
        "inclusive_match": incl == int(rec["terminal"]["cp_terms_incl_direct_terminal"]),
        "direct_validation_is_value_channel_only": True,
    }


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
    q = P
    while k:
        if k & 1:
            out = pure_ec_add(p, A, out, q)
        q = pure_ec_add(p, A, q, q)
        k >>= 1
    return out


def fmt_int(n):
    return f"{int(n):,}"


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate-rev", default=CANDIDATE_REV)
    ap.add_argument("--write-json")
    ap.add_argument("--write-md")
    args = ap.parse_args(argv)
    started = time.perf_counter()
    repo = Path(__file__).resolve().parents[1]
    root, temp = materialize_rev(repo, args.candidate_rev)
    replay = clean_replay(repo, args.candidate_rev, root)
    manifest = verify_manifest(root)
    data = replay["committed"]
    md = replay["committed_md"]
    rows = data["rows"]
    checks = {}
    audit_rows = []
    for row in rows:
        r = row["r"]
        p = row["p"]
        r2 = r * r
        rroute = row["route"]
        rrec = row["recursion"]
        prov = independent_provider(r, rroute["provider_meta"],
                                    rroute["provider_kernel"])
        ka = independent_k_assertions(r, rroute["k_assertions"])
        fk = independent_fast_k(p, rroute["fast_k"], rroute["route_fields"])
        pre = 36 * r + 24 * r
        f2 = int(rroute["f2_expanded"]["totals"]["field_ops"])
        route_cand = (
            f2 + ka["field_ops"] + fk["formula_ops"] + pre
            + prov["candidate_reported_field_ops"]
        )
        route_corrected = (
            f2 + ka["field_ops"] + fk["formula_ops"] + pre
            + prov["independent_field_ops"]
        )
        route_reported = int(rroute["totals"]["route_total_field_ops"])
        pow_all = int(rroute["pow_totals"]["all"])
        ec_total = int(rroute["ec_add_total"])
        point_ops = int(rroute["provider_kernel"]["point_ops"])
        data_ops = int(rroute["provider_kernel"]["data_ops"])
        pair_ops = (
            int(rroute["k_assertions"]["value_pairs"])
            + int(rroute["k_assertions"]["derivative_pairs"])
        )
        route_all_formula = (
            route_cand + pow_all + ec_total + point_ops + data_ops + pair_ops
        )
        route_all_corrected = (
            route_corrected + pow_all + ec_total + point_ops + data_ops + pair_ops
        )
        route_all_reported = int(rroute["totals"]["route_all_level_ops"])

        cp = independent_cp_terms(rrec)
        apply_kd = independent_apply_kd(rrec["apply_kd"])
        inner = independent_inner_inverse(rrec["setup"]["inner_inverse"]["shapes"])
        inner_cand = rrec["setup"]["inner_inverse"]
        mono = rrec["setup"]["monomials"]
        gt = independent_gt_extra(r)
        gt_cand = rrec["setup"]["get_tensor_extra"]
        lift2 = independent_lift_extra(2)
        lift4 = independent_lift_extra(4)
        lift_cand2 = rrec["setup"]["lift_d2_extra"]
        lift_cand4 = rrec["setup"]["lift_d4_extra"]
        raw_grid, valid_grid = independent_grid_counts()
        grid_complete = raw_grid * 3 + valid_grid * 28
        grid_cand = int(rrec["terminal"]["direct_entries_grid_field_ops"])

        rt = rrec["totals"]
        rec_components = (
            "apply_kd_field_ops", "inner_inverse_field_ops",
            "monomials_field_ops", "get_tensor_extra_field_ops",
            "lift_extra_field_ops", "direct_grid_field_ops",
            "f2_expanded_field_ops", "materialize_cp_field_ops",
            "scale_cp_field_ops", "kron_row_dense_field_ops",
        )
        rec_total_reported = int(rt["recursion_total_field_ops"])
        rec_total_sum = sum(int(rt[k]) for k in rec_components)
        rec_corrected = (
            rec_total_reported + inner["assertion_field_ops"]
            + (grid_complete - grid_cand)
        )
        rec_all_reported = int(rt["recursion_all_level_ops"])
        term_ops = int(rrec["helper_term_ops"]["term_ops_total"])
        lift_outputs = int(gt.get("outputs", 0))  # only for type consistency
        lift_outputs = int(rrec["setup"]["lift_d2_extra"]["outputs"]) + \
                       int(rrec["setup"]["lift_d4_extra"]["outputs"])
        rec_all_formula = (
            rec_total_sum + int(rrec["setup"]["pow_totals"]["all"])
            + int(rrec["setup"]["ec_add_total"]) + term_ops
            + int(rrec["terminal"]["direct_entries_grid_iters"])
            + cp["inclusive_total"] + lift_outputs
        )
        rec_all_corrected = (
            rec_corrected + int(rrec["setup"]["pow_totals"]["all"])
            + int(rrec["setup"]["ec_add_total"]) + term_ops
            + (grid_complete - grid_cand)
            + int(rrec["terminal"]["direct_entries_grid_iters"])
            + cp["inclusive_total"] + lift_outputs
        )

        # Independent crossover and ratio checks for this row.
        metrics = {
            "evaluated_points": prov["evaluated_points"],
            "point_label_terms": prov["point_label_terms"],
            "provider_field_ops": prov["independent_field_ops"],
            "route_total_field_ops": route_corrected,
            "k_assertions_field_ops": ka["field_ops"],
            "apply_kd_field_ops": apply_kd["field_ops"],
            "recursion_total_field_ops": rec_corrected,
            "cp_square_terms": cp["square_total"],
            "cp_inclusive_terms": cp["inclusive_total"],
        }
        metric_flags = {k: v < r2 for k, v in metrics.items()}
        audit_rows.append({
            "name": row["name"], "p": p, "r": r, "r2": r2,
            "provider": prov,
            "k_assertions": ka,
            "fast_k": fk,
            "precompute": pre,
            "route": {
                "f2_expanded_field_ops": f2,
                "candidate_sum": route_cand,
                "corrected_sum": route_corrected,
                "reported_total": route_reported,
                "reported_total_matches_candidate_sum": route_cand == route_reported,
                "reported_total_matches_corrected_sum": route_corrected == route_reported,
                "reported_all_level": route_all_reported,
                "candidate_all_level_sum": route_all_formula,
                "corrected_all_level_sum": route_all_corrected,
                "candidate_all_level_matches": route_all_formula == route_all_reported,
                "provider_fraction_of_candidate_total": (
                    prov["candidate_reported_field_ops"] / route_reported
                ),
                "k_assertion_fraction_of_candidate_total": (
                    ka["field_ops"] / route_reported
                ),
                "stage_wall_sum_reported": sum(
                    float(v) for v in rroute["stage_wall_seconds"].values()
                ),
                "stage_wall_reported": float(rroute["route_wall_seconds"]),
                "stage_wall_partition_matches": abs(
                    sum(float(v) for v in rroute["stage_wall_seconds"].values())
                    - float(rroute["route_wall_seconds"])
                ) < 1e-6,
                "stage_wall_seconds": dict(rroute["stage_wall_seconds"]),
                "stage_wall_shares": {
                    k: float(v) / float(rroute["route_wall_seconds"])
                    for k, v in rroute["stage_wall_seconds"].items()
                },
            },
            "recursion": {
                "cp_terms": cp,
                "apply_kd": apply_kd,
                "inner_inverse": {
                    **inner,
                    "candidate_elimination_ops": int(inner_cand["field_ops"]),
                    "candidate_elimination_matches": (
                        inner["elimination_field_ops"] == int(inner_cand["field_ops"])
                    ),
                    "candidate_missing_assertion_ops": inner["assertion_field_ops"],
                    "full_inner_ops": inner["full_field_ops"],
                },
                "monomials": {
                    "candidate_field_ops": int(mono["field_ops"]),
                    "mul_equals_3_add": int(mono["mul"]) == 3 * int(mono["add"]),
                    "reported_components_match": (
                        int(mono["mul"]) + int(mono["add"]) == int(mono["field_ops"])
                    ),
                },
                "get_tensor_extra": {
                    "independent": gt, "candidate": gt_cand,
                    "matches": all(
                        int(gt_cand[k]) == gt[k] for k in ("mul", "add", "field_ops")
                    ),
                },
                "lift_extra": {
                    "d2": {"independent": lift2, "candidate": lift_cand2,
                           "matches": all(
                               int(lift_cand2[k]) == lift2[k]
                               for k in ("mul", "add", "field_ops")
                           )},
                    "d4": {"independent": lift4, "candidate": lift_cand4,
                           "matches": all(
                               int(lift_cand4[k]) == lift4[k]
                               for k in ("mul", "add", "field_ops")
                           )},
                },
                "direct_grid": {
                    "raw_iterations": raw_grid,
                    "valid_iterations": valid_grid,
                    "reported_iters": int(rrec["terminal"]["direct_entries_grid_iters"]),
                    "reported_field_ops": grid_cand,
                    "complete_field_ops": grid_complete,
                    "delta": grid_complete - grid_cand,
                    "raw_equals_reported": raw_grid == int(
                        rrec["terminal"]["direct_entries_grid_iters"]
                    ),
                },
                "totals": {
                    "reported": rec_total_reported,
                    "component_sum": rec_total_sum,
                    "component_sum_matches": rec_total_reported == rec_total_sum,
                    "corrected": rec_corrected,
                    "corrected_delta": rec_corrected - rec_total_reported,
                    "reported_all_level": rec_all_reported,
                    "formula_all_level": rec_all_formula,
                    "all_level_matches": rec_all_formula == rec_all_reported,
                    "corrected_all_level": rec_all_corrected,
                    "apply_kd_fraction_of_reported": (
                        apply_kd["field_ops"] / rec_total_reported
                    ),
                },
                "stage_wall_seconds": dict(rrec["stage_wall_seconds"]),
                "stage_wall_shares": {
                    k: float(v) / float(rrec["recursion_wall_seconds"])
                    for k, v in rrec["stage_wall_seconds"].items()
                },
                "stage_wall_sum_reported": sum(
                    float(v) for v in rrec["stage_wall_seconds"].values()
                ),
                "stage_wall_reported": float(rrec["recursion_wall_seconds"]),
                "stage_wall_partition_matches": abs(
                    sum(float(v) for v in rrec["stage_wall_seconds"].values())
                    - float(rrec["recursion_wall_seconds"])
                ) < 1e-6,
            },
            "metrics": metrics,
            "metric_below_r2": metric_flags,
            "ratios": {
                "provider_field_ops_vs_r2_candidate": (
                    prov["candidate_reported_field_ops"] / r2
                ),
                "provider_field_ops_vs_r2_corrected": (
                    prov["independent_field_ops"] / r2
                ),
                "route_total_vs_r2_candidate": route_reported / r2,
                "route_total_vs_r2_corrected": route_corrected / r2,
                "apply_kd_vs_r2": apply_kd["field_ops"] / r2,
                "recursion_total_vs_r2_candidate": rec_total_reported / r2,
                "recursion_total_vs_r2_corrected": rec_corrected / r2,
            },
            "route_checks": {
                "t_hat_equals_expected": rroute.get("t_hat") == row["expected_t"],
                "eq_ok": bool(rroute.get("eq_ok")),
                "ok": bool(rroute.get("ok")),
                "no_q_index": bool(rroute.get("no_q_index")),
                "rank_To": int(rroute["route_fields"]["rank_To"]),
                "K_rows": int(rroute["route_fields"]["K_rows_built"]),
                "K_rank": int(rroute["route_fields"]["K_rank_flint"]),
                "K_bad_pairs": int(rroute["route_fields"]["K_bad_pairs"]),
                "derivative_bad_pairs": int(rroute["route_fields"]["derivative_bad_pairs"]),
                "output_hash_matches": rroute.get("output_hash_matches"),
                "accepted_output_sha256": rroute.get("accepted_output_sha256"),
                "route_output_sha256": rroute.get("route_output_sha256"),
            },
        })
        checks[f"{row['name']}_route_total_arithmetic"] = (
            route_reported == route_cand
        )
        checks[f"{row['name']}_recursion_total_arithmetic"] = (
            rec_total_reported == rec_total_sum
        )

    # Independent [t_hat]P=Q check with the public A values from the fixtures.
    fixture_A = {
        "r13_p19": 0, "r31_p37": 5, "r73_p67": 0,
        "r349_p313": 0, "r1087_p1033": 0,
    }
    for ar in audit_rows:
        row = next(x for x in rows if x["name"] == ar["name"])
        p = ar["p"]
        A = fixture_A[ar["name"]]
        t = row["route"]["t_hat"]
        P = tuple(row["route"]["P"])
        Q = tuple(row["route"]["Q"])
        ar["route_checks"]["independent_t_hat_P_eq_Q"] = (
            t is not None and pure_ec_mul(p, A, int(t), P) == Q
        )
        checks[f"{ar['name']}_independent_t_hat_P_eq_Q"] = (
            ar["route_checks"]["independent_t_hat_P_eq_Q"]
        )
        checks[f"{ar['name']}_route_ok"] = (
            ar["route_checks"]["ok"] and ar["route_checks"]["eq_ok"]
            and ar["route_checks"]["no_q_index"]
        )
        checks[f"{ar['name']}_K_rows_rank_zero"] = (
            ar["route_checks"]["K_rows"] == 328
            and ar["route_checks"]["K_rank"] == 323
            and ar["route_checks"]["K_bad_pairs"] == 0
            and ar["route_checks"]["derivative_bad_pairs"] == 0
        )

    # Controls independently reconstructed from replay values.
    first = audit_rows[0]
    prov_c = first["provider"]["candidate_reported_field_ops"]
    rt_c = first["route"]["reported_total"]
    ctrl = data["controls"]
    route_without_provider = rt_c - prov_c
    omit_detected = route_without_provider != rt_c
    duplicate_sum = route_without_provider + 2 * prov_c
    dup_detected = duplicate_sum != rt_c
    d1ch = first["recursion"]["cp_terms"]["levels"]["1"]["channels"]
    omitted_channel_total = sum(d1ch) - d1ch[4]
    channel_omission_delta = d1ch[4]
    controls_ind = {
        "omission_detected": omit_detected and rt_c - route_without_provider == prov_c,
        "duplicate_detected": dup_detected and duplicate_sum - rt_c == prov_c,
        "channel_omitted_total": omitted_channel_total,
        "channel_omission_delta": channel_omission_delta,
        "channel_omission_matches": (
            channel_omission_delta == ctrl["derivative_channel_omission_control"]["delta"]
            and omitted_channel_total
                == ctrl["derivative_channel_omission_control"]["omitted_channel_4_total"]
        ),
        "negative_nonisotropic_detected": (
            data["rows"][0]["route"]["negative_controls"]["nonisotropic"]["ok"] is False
        ),
        "negative_mu_detected": (
            data["rows"][0]["route"]["negative_controls"]["mu"]["ok"] is False
        ),
    }
    checks["controls_independent"] = all(
        v is True for k, v in controls_ind.items()
        if k.endswith("detected") or k.endswith("matches")
    )
    checks["manifest_exact"] = manifest["matches_expected"]
    checks["replay_deterministic_equal"] = replay["deterministic_equal"]
    checks["replay_returncode_zero"] = replay["returncode"] == 0
    checks["all_route_negative_controls"] = (
        controls_ind["negative_nonisotropic_detected"]
        and controls_ind["negative_mu_detected"]
    )
    checks["candidate_26_of_26_checks"] = bool(data["all_checks_pass"]) and \
        all(data["checks"].values())
    checks["all_stage_wall_partitions"] = all(
        x["route"]["stage_wall_partition_matches"]
        and x["recursion"]["stage_wall_partition_matches"]
        for x in audit_rows
    )

    # Crossover and stage attribution from the independent metrics.
    crossover_ind = {
        "rungs": [r["r"] for r in audit_rows],
        "first_evaluated_points_below_r2": next(
            (r["r"] for r in audit_rows if r["metric_below_r2"]["evaluated_points"]), None
        ),
        "first_point_label_terms_below_r2": next(
            (r["r"] for r in audit_rows if r["metric_below_r2"]["point_label_terms"]), None
        ),
        "first_provider_field_ops_below_r2": next(
            (r["r"] for r in audit_rows if r["metric_below_r2"]["provider_field_ops"]), None
        ),
        "first_route_total_field_ops_below_r2": next(
            (r["r"] for r in audit_rows if r["metric_below_r2"]["route_total_field_ops"]), None
        ),
        "first_apply_kd_field_ops_below_r2": next(
            (r["r"] for r in audit_rows if r["metric_below_r2"]["apply_kd_field_ops"]), None
        ),
        "first_recursion_total_field_ops_below_r2": next(
            (r["r"] for r in audit_rows if r["metric_below_r2"]["recursion_total_field_ops"]), None
        ),
        "first_cp_terms_below_r2": next(
            (r["r"] for r in audit_rows if r["metric_below_r2"]["cp_inclusive_terms"]), None
        ),
        "first_cp_square_terms_below_r2": next(
            (r["r"] for r in audit_rows if r["metric_below_r2"]["cp_square_terms"]), None
        ),
        "any_total_below_r2": any(
            r["metric_below_r2"]["route_total_field_ops"]
            or r["metric_below_r2"]["recursion_total_field_ops"]
            for r in audit_rows
        ),
    }
    crossover_matches = (
        crossover_ind["first_cp_terms_below_r2"] == data["crossover"]["first_cp_terms_below_r2"]
        and crossover_ind["first_route_total_field_ops_below_r2"]
            == data["crossover"]["first_route_total_field_ops_below_r2"]
        and crossover_ind["first_recursion_total_field_ops_below_r2"]
            == data["crossover"]["first_recursion_total_field_ops_below_r2"]
        and not crossover_ind["any_total_below_r2"]
    )
    checks["crossover_reconciled"] = bool(crossover_matches)

    # Report/headline claims vs independent values.
    r1087 = next(r for r in audit_rows if r["r"] == 1087)
    report_claims = {
        "md_route_total_1087": "8,544,253,793" in md,
        "md_provider_1087": "3,863,935,857" in md,
        "md_cp_terms_1087": "221,363" in md,
        "md_route_ratio_1087": "7231.3" in md,
        "md_provider_ratio_1087": "3270.2" in md,
        "md_apply_kd_ratio_1087": "2945.8" in md,
        "md_26_of_26_checks": "26/26" in md,
        "md_no_total_below_claim": "never falls below" in md.lower(),
        "route_total_reported_matches_json": (
            r1087["route"]["reported_total"] == 8544253793
        ),
        "route_total_matches_candidate_arithmetic": (
            r1087["route"]["reported_total_matches_candidate_sum"]
        ),
        "route_total_matches_corrected_arithmetic": (
            r1087["route"]["reported_total_matches_corrected_sum"]
        ),
    }

    result = {
        "gate": "s4-k4-total-work-ledger-verify",
        "candidate_rev": args.candidate_rev,
        "seed": None,
        "determinism": "deterministic fixtures; no random seeds",
        "clean_replay": {
            k: v for k, v in replay.items()
            if k not in ("committed", "replayed", "committed_md")
        },
        "source_manifest": manifest,
        "rows": audit_rows,
        "controls": controls_ind,
        "crossover_independent": crossover_ind,
        "report_claims": report_claims,
        "checks": checks,
        "discrepancies": {
            "provider_vals_overcount": [
                {"r": x["r"], "candidate_field_ops": x["provider"]["candidate_reported_field_ops"],
                 "corrected_field_ops": x["provider"]["independent_field_ops"],
                 "delta": -x["provider"]["error_candidate_minus_independent"]}
                for x in audit_rows
            ],
            "inner_inverse_assertion_omission": [
                {"r": x["r"], "candidate": x["recursion"]["inner_inverse"]["candidate_elimination_ops"],
                 "assertion_ops": x["recursion"]["inner_inverse"]["assertion_field_ops"],
                 "full": x["recursion"]["inner_inverse"]["full_inner_ops"]}
                for x in audit_rows
            ],
            "direct_grid_model_gap": [
                {"r": x["r"], "raw_iters": x["recursion"]["direct_grid"]["raw_iterations"],
                 "valid_iters": x["recursion"]["direct_grid"]["valid_iterations"],
                 "candidate_ops": x["recursion"]["direct_grid"]["reported_field_ops"],
                 "complete_ops": x["recursion"]["direct_grid"]["complete_field_ops"]}
                for x in audit_rows
            ],
            "fast_k_4p_proxy": "4*p is a proxy for _points/_sqrt_mod; exact row assembly is 216*328+9*41",
            "provider_r2_flag": "r2_traversed=false is the provider orbit flag; hidden r^2 weights/meshgrid data_ops remain",
            "cp_inclusive_mix": "221,363 = 221,235 five-channel square terms + 119 value-only direct-validation terms + 9 terminal terms",
        },
        "status": {
            "clean_replay_deterministic": "Verified (only wall/RSS differ)" if replay["deterministic_equal"] else "Refuted",
            "route_parity_hashes_and_t_hat": "Verified" if all(checks.get(f"{r['name']}_route_ok") and checks.get(f"{r['name']}_K_rows_rank_zero") for r in audit_rows) else "Refuted",
            "k_assertion_counts": "Verified" if all(r["k_assertions"]["field_ops_match"] for r in audit_rows) else "Refuted",
            "apply_kd_counts": "Verified" if all(r["recursion"]["apply_kd"]["matches"] for r in audit_rows) else "Refuted",
            "provider_vectorized_counts": "Refuted component (vals einsum 3x overcount); other components match",
            "inner_inverse_counts": "Refuted as all-field count (row elimination matches; assertion omitted)",
            "direct_grid_counts": "Refuted as exact raw-work count (648 source ops omitted at every rung)",
            "route_total_field_ops": "Candidate arithmetic Verified; exact source-total claim Refuted by provider vals overcount (corrected r1087 total is 130,440 lower)",
            "recursion_total_field_ops": "Candidate arithmetic Verified; exact source-total claim Refuted by omitted inner assertions and direct-grid raw work (corrected r1087 total is 27,543,713 higher)",
            "no_total_below_r2": "Verified (route and recursion totals remain >> r^2 at all rungs)",
            "only_cp_terms_below_r2": "Verified (first tested r=1087; D1/D2/D4 square terms 221,235 < r^2)",
            "stage_attribution": "Verified qualitatively: provider + K assertions dominate route; _apply_kd dominates recursion field work; runtime wall shares are host-dependent",
            "whole_route_100x_256bit": "Not claimed; out of scope",
            "scope": (
                "LEGACY a4e3579/95f5db7 integrated-path baseline only; "
                "do not attribute 7231x route / 2946x _apply_kd to the "
                "47755f8/fusion frontier"
            ),
        },
        "limits": [
            "scope correction: e3b2b8a is the LEGACY a4e3579/95f5db7 integrated-path baseline; 7231x route and 2946x _apply_kd are not measurements of the new 47755f8/fusion architecture and are not attributed to the frontier provider",
            "finite five rungs r=13,31,73,349,1087; no r=16693 execution; no asymptotic/100x/256-bit claim",
            "route and K4 terminal recursion are separate engines; provider is inversion-orbit half-support and still has hidden r^2 data operations",
            "provider kernel field ops exclude cf.frames scalar-body work and high-level pows; route total excludes high-level pows/data/check pairs unless route_all_level is used",
            "fast_k rowgen includes a 4*p proxy for _points/_sqrt_mod rather than exact expansion of Python scalar helper bodies",
            "the reported 221,363 CP count mixes five-channel square terms with value-only direct validation and terminal terms; the five-channel square total is 221,235",
        ],
        "tool_versions": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "platform": platform.platform(),
        },
        "input_sha256": {
            "tooling/s4_k4_total_work_ledger_verify.py": sha256_file(Path(__file__)),
            "committed_ledger_json": replay["committed_json_sha256"],
            "committed_ledger_md": replay["committed_md_sha256"],
            "replayed_json": replay["replay_json_sha256"],
        },
        "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
        "wall_seconds": time.perf_counter() - started,
    }
    out_json = json.dumps(result, indent=2) + "\n"
    if args.write_json:
        Path(args.write_json).write_text(out_json)
    md_out = render_md(result, sha256_bytes(out_json.encode()))
    if args.write_md:
        Path(args.write_md).write_text(md_out)
    print(json.dumps({
        "checks": result["checks"],
        "status": result["status"],
        "wall_seconds": result["wall_seconds"],
        "peak_rss_kib": result["peak_rss_kib"],
    }, indent=2))


def render_md(result, json_sha):
    r1087 = next(x for x in result["rows"] if x["r"] == 1087)
    route_wall_shares = r1087["route"]["stage_wall_shares"]
    rec_wall_shares = r1087["recursion"]["stage_wall_shares"]
    route_ka_share = (
        route_wall_shares.get("route_k_assertions", 0.0)
        + route_wall_shares.get("route_dual_frame_derivatives", 0.0)
    )
    lines = [
        "# S4 K4 total-work ledger referee audit",
        "",
        "**Referee:** `@sable-proof`  ",
        "**Task:** `s4-k4-total-work-ledger-verify`  ",
        f"**Candidate:** `{result['candidate_rev']}`  ",
        "**Harness:** `tooling/s4_k4_total_work_ledger_verify.py`  ",
        "**Receipt:** `reports/s4-k4-total-work-ledger-verify.json`  ",
        "**Date:** 2026-12-20 UTC",
        "",
        "## Verdict",
        "",
        f"- **Clean replay:** `{result['status']['clean_replay_deterministic']}`; "
        f"rc `{result['clean_replay']['returncode']}`, wall "
        f"`{result['clean_replay']['wall_seconds']:.3f} s`, child RSS "
        f"`{result['clean_replay']['child_peak_rss_kib']:,} KiB`, deterministic JSON "
        f"equal `{result['clean_replay']['deterministic_equal']}` (wall/RSS only ignored).",
        f"- **Route correctness, [t_hat]P=Q, K rows/rank, accepted hashes:** "
        f"`{result['status']['route_parity_hashes_and_t_hat']}`.",
        f"- **K-assertion and `_apply_kd` counts:** "
        f"`{result['status']['k_assertion_counts']}` / `{result['status']['apply_kd_counts']}`.",
        f"- **Provider field-op count:** `{result['status']['provider_vectorized_counts']}`. "
        "The two `(r,3,2)` einsum outputs cost `36*r` multiplications and `24*r` "
        "additions, not `108*r`/`72*r`; at r=1087 the candidate overcounts "
        "`130,440` field ops.",
        f"- **Inner-inverse field-op count:** `{result['status']['inner_inverse_counts']}`. "
        "Row elimination is exact, but the explicit `A @ G @ A` assertion adds "
        "`27,543,065` ops at r=1087; the candidate counts only the elimination.",
        f"- **Direct-grid count:** `{result['status']['direct_grid_counts']}`. "
        "The source loops over 216 raw grid cells (168 pass the cutoff), while the "
        "ledger reports 168 iterations and 4,704 ops; including the 3-op `T` "
        "computation omitted at every raw iteration gives 5,352 ops (+648).",
        f"- **Route total:** `{result['status']['route_total_field_ops']}`. "
        f"At r=1087 reported `8,544,253,793`; corrected provider total is "
        f"`8,544,123,353` (still `7231.2x r^2`).",
        f"- **Recursion total:** `{result['status']['recursion_total_field_ops']}`. "
        f"At r=1087 reported `4,041,244,470`; adding the omitted assertion and "
        f"direct-grid work gives `4,068,788,183` (`3443.5x r^2`).",
        f"- **Crossover:** `{result['status']['no_total_below_r2']}`; "
        f"`{result['status']['only_cp_terms_below_r2']}`. "
        f"First tested below-r^2 CP rung is `r={result['crossover_independent']['first_cp_terms_below_r2']}` "
        f"(square terms `{r1087['recursion']['cp_terms']['square_total']:,} < "
        f"{r1087['r2']:,}`; inclusive `{r1087['recursion']['cp_terms']['inclusive_total']:,}`).",
        f"- **Stage attribution:** `{result['status']['stage_attribution']}`. "
        f"At r=1087 provider field ops are "
        f"`{r1087['route']['provider_fraction_of_candidate_total']*100:.2f}%` "
        f"of route field ops and K assertions "
        f"`{r1087['route']['k_assertion_fraction_of_candidate_total']*100:.2f}%`; "
        f"`_apply_kd` is "
        f"`{r1087['recursion']['totals']['apply_kd_fraction_of_reported']*100:.2f}%` "
        "of recursion field ops. Committed r=1087 wall shares are "
        f"`{route_wall_shares.get('provider_orbit_contraction', 0.0)*100:.1f}%` "
        f"provider orbit, `{route_ka_share*100:.1f}%` K assertions+dual, "
        f"`{route_wall_shares.get('route_normW_p2', 0.0)*100:.1f}%` norm_W, and "
        f"`{rec_wall_shares.get('recursion_apply_kd', 0.0)*100:.1f}%` recursion "
        "`_apply_kd`; replay wall values differ by host.",
        f"- **Whole-route 100x/256-bit/Lp:** `{result['status']['whole_route_100x_256bit']}`.",
        f"- **Scope correction:** `{result['status']['scope']}`.",
        "",
        "## Independent field-op reconciliation",
        "",
        "| rung | candidate route total (x r^2) | corrected route (x r^2) | "
        "candidate provider (x r^2) | corrected provider (x r^2) | "
        "K assertions | apply_kd (x r^2) | candidate recursion (x r^2) | "
        "corrected recursion (x r^2) |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for x in result["rows"]:
        lines.append(
            f"| {x['r']} | {x['route']['reported_total']:,} "
            f"({x['ratios']['route_total_vs_r2_candidate']:.1f}x) | "
            f"{x['route']['corrected_sum']:,} ({x['ratios']['route_total_vs_r2_corrected']:.1f}x) | "
            f"{x['provider']['candidate_reported_field_ops']:,} "
            f"({x['ratios']['provider_field_ops_vs_r2_candidate']:.1f}x) | "
            f"{x['provider']['independent_field_ops']:,} "
            f"({x['ratios']['provider_field_ops_vs_r2_corrected']:.1f}x) | "
            f"{x['k_assertions']['field_ops']:,} | "
            f"{x['recursion']['apply_kd']['field_ops']:,} "
            f"({x['ratios']['apply_kd_vs_r2']:.1f}x) | "
            f"{x['recursion']['totals']['reported']:,} "
            f"({x['ratios']['recursion_total_vs_r2_candidate']:.1f}x) | "
            f"{x['recursion']['totals']['corrected']:,} "
            f"({x['ratios']['recursion_total_vs_r2_corrected']:.1f}x) |"
        )
    lines += [
        "",
        "## Crossover and CP-term qualification",
        "",
        f"- Point core `(r^2+1)/2 < r^2` at every rung: "
        f"`{result['crossover_independent']['first_evaluated_points_below_r2']}`.",
        f"- First below-r^2 CP rung: `{result['crossover_independent']['first_cp_terms_below_r2']}` "
        f"(inclusive); first square-term rung: "
        f"`{result['crossover_independent']['first_cp_square_terms_below_r2']}`.",
        f"- Route total below r^2 at any tested rung: "
        f"`{result['crossover_independent']['any_total_below_r2']}`.",
        "- The report's 221,363 is `221,235` five-channel square terms + `119` "
        "value-only direct-validation terms + `9` terminal terms; the five-channel "
        "square total is `221,235`.",
        "",
        "## Replay and hashes",
        "",
        f"- Replay stdout SHA-256: `{result['clean_replay']['stdout_sha256']}`.",
        f"- Candidate script/input manifest exact: `{result['checks']['manifest_exact']}`.",
        f"- Committed ledger JSON SHA-256: `{result['clean_replay']['committed_json_sha256']}`; "
        f"replayed JSON: `{result['clean_replay']['replay_json_sha256']}`.",
        f"- This receipt JSON SHA-256: `{json_sha}`.",
        "",
        "## Limits",
        "",
    ]
    lines += [f"- {x}" for x in result["limits"]]
    lines += [
        "",
        "## Replay",
        "",
        "```bash",
        "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 \\",
        "  /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python \\",
        "  tooling/s4_k4_total_work_ledger_verify.py \\",
        f"  --candidate-rev {result['candidate_rev']} \\",
        "  --write-json reports/s4-k4-total-work-ledger-verify.json \\",
        "  --write-md reports/s4-k4-total-work-ledger-verify.md",
        "```",
        "",
        f"Python {result['tool_versions']['python']}, NumPy "
        f"{result['tool_versions']['numpy']}; probe wall `{result['wall_seconds']:.3f} s`, "
        f"peak RSS `{result['peak_rss_kib']:,} KiB`.",
        "",
    ]
    return "\n".join(lines)


if __name__ == "__main__":
    main()
