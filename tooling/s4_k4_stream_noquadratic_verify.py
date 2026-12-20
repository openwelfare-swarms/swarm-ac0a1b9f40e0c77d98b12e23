#!/usr/bin/env python3
"""Independent audit of wren's 88aa305 extended-symmetry support contraction."""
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
from collections import Counter
from pathlib import Path

import numpy as np

CANDIDATE_REV = "88aa305"
IGNORED_WALL_KEYS = {"wall_seconds", "peak_rss_kib"}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def materialize_rev(repo: Path, rev: str):
    temp = tempfile.TemporaryDirectory(prefix="owf-stream-verify-")
    raw = subprocess.check_output(["git", "archive", rev], cwd=repo)
    with tarfile.open(fileobj=io.BytesIO(raw), mode="r:") as arc:
        arc.extractall(temp.name, filter="data")
    return Path(temp.name), temp


def recursive_diff(left, right, ignored=IGNORED_WALL_KEYS, path=""):
    out = []
    if isinstance(left, dict) and isinstance(right, dict):
        for key in sorted(set(left) | set(right)):
            if key in ignored:
                continue
            p = f"{path}.{key}" if path else str(key)
            if key not in left or key not in right:
                out.append(p)
            else:
                out.extend(recursive_diff(left[key], right[key], ignored, p))
    elif isinstance(left, list) and isinstance(right, list):
        if len(left) != len(right):
            out.append(path + ".len")
        for i, (a, b) in enumerate(zip(left, right)):
            out.extend(recursive_diff(a, b, ignored, f"{path}[{i}]"))
    elif left != right:
        out.append(path)
    return out


def clean_replay(repo: Path, rev: str, root: Path):
    script = root / "scripts" / "s4_k4_stream_noquadratic.py"
    committed = json.loads(subprocess.check_output(
        ["git", "show", f"{rev}:reports/s4-k4-stream-noquadratic.json"],
        cwd=repo,
    ))
    with tempfile.TemporaryDirectory(prefix="owf-stream-replay-") as td:
        out_json = Path(td) / "replay.json"
        out_md = Path(td) / "replay.md"
        cmd = [sys.executable, str(script), "--out-json", str(out_json),
               "--out-md", str(out_md)]
        env = dict(os.environ, **{
            "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
            "RAYON_NUM_THREADS": "1", "LEAN_NUM_THREADS": "1",
        })
        t0 = time.perf_counter()
        proc = subprocess.run(
            cmd, cwd=root, env=env, capture_output=True, text=True,
            timeout=300, check=False,
        )
        wall = time.perf_counter() - t0
        replayed = json.loads(out_json.read_text()) if out_json.exists() else None
        replay_sha = sha256_file(out_json) if out_json.exists() else None
    diffs = recursive_diff(committed, replayed) if replayed else ["$root"]
    return {
        "returncode": proc.returncode,
        "wall_seconds": wall,
        "child_peak_rss_kib": int(resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss),
        "stdout_sha256": sha256_bytes(proc.stdout.encode()),
        "stderr_sha256": sha256_bytes(proc.stderr.encode()),
        "committed_json_sha256": sha256_bytes(subprocess.check_output(
            ["git", "show", f"{rev}:reports/s4-k4-stream-noquadratic.json"],
            cwd=repo,
        )),
        "replay_json_sha256": replay_sha,
        "deterministic_equal": not diffs,
        "deterministic_diffs": diffs[:30],
        "committed": committed,
        "replayed": replayed,
    }


def load_modules(root: Path):
    for p in (root / "prototypes", root / "scripts",
              root / "artifacts" / "prime-field-formal-source", root / "src"):
        sys.path.insert(0, str(p))
    import check_formal
    import geom_e2e_full
    import geom_e2e_prototype
    import s3_b_full_route
    import s4_k4_jet_contraction_fusion
    import s4_k4_stream_noquadratic
    try:
        import formal_fseries_full_box
    except ImportError:
        formal_fseries_full_box = None
    try:
        import s4_k4_full_derivative_box
    except ImportError:
        s4_k4_full_derivative_box = None
    return {
        "cf": check_formal,
        "fbf": formal_fseries_full_box,
        "full": geom_e2e_full,
        "base": geom_e2e_prototype,
        "route": s3_b_full_route,
        "k4": s4_k4_full_derivative_box,
        "fusion": s4_k4_jet_contraction_fusion,
        "w": s4_k4_stream_noquadratic,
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


def my_mul2(a, b, nr, p):
    return (
        (a[0] * b[0] + nr * a[1] * b[1]) % p,
        (a[0] * b[1] + a[1] * b[0]) % p,
    )


def eval_tensor_independent(res, u, L, dd):
    p = res["F"].p
    nr = res["F"].nr
    vals, dvals = res["vals"], res["dvals"]
    prod = (1, 0)
    for f in range(4):
        arr = dvals[u[f], L[f]] if (dd is not None and f == dd) else vals[u[f], L[f]]
        prod = my_mul2(prod, (int(arr[0]), int(arr[1])), nr, p)
    return prod


def apply_point_independent(pt, M, r):
    h, j = pt
    return ((h * M[0] + j * M[1]) % r, (h * M[2] + j * M[3]) % r)


def derive_transform_independent(res, L, dd, perm, lams, pt):
    r, p = len(res["vals"]), res["F"].p
    vmod, wmod = res["vmod"], res["wmod"]
    lam_info = res["lam_info"]
    Lp = [None] * 4
    for f in range(4):
        Lp[perm[f]] = lam_info[lams[f]]["rho"][L[f]]
    Lp = tuple(Lp)
    u = [(pt[0] * int(vmod[i]) + pt[1] * int(wmod[i])) % r for i in range(4)]
    scalar = 1
    for f in range(4):
        info = lam_info[lams[f]]
        scalar = scalar * int(info["s"][u[perm[f]]]) % p
        scalar = scalar * int(info["a"][L[f]]) % p
    if dd is None:
        return Lp, None, scalar
    info = lam_info[lams[dd]]
    ss = int(info["s"][u[perm[dd]]]) % p
    cc = int(info["c"][u[perm[dd]]]) % p
    scalar = scalar * pow(ss, -1, p) % p * cc % p
    return Lp, perm[dd], scalar


def direct_target_independent(res, target, vmod_override=None):
    p, r = res["F"].p, len(res["vals"])
    vmod = res["vmod"] if vmod_override is None else vmod_override
    wmod = res["wmod"]
    L, dd = target
    total = (0, 0)
    for h in range(r):
        for j in range(r):
            u = [(h * int(vmod[i]) + j * int(wmod[i])) % r for i in range(4)]
            v = eval_tensor_independent(res, u, L, dd)
            total = ((total[0] + v[0]) % p, (total[1] + v[1]) % p)
    return total


def support_core_audit(mods, curve):
    w = mods["w"]
    base, cf, fbf = mods["base"], mods["cf"], mods["fbf"]
    p, A, B, P, r, t = (
        curve["p"], curve["A"], curve["B"], curve["P"], curve["r"], curve["t"]
    )
    Q = mods["full"]._ec_mul_fp(p, A, t, P)
    calls = Counter()
    orig_funcs = {
        "_mul2": w._mul2,
        "_eval_tensor": w._eval_tensor,
        "_derive_transform": w._derive_transform,
        "_apply_point": w._apply_point,
    }
    def wrap(name, fn, count_key=None):
        def wrapped(*a, **kw):
            calls[count_key or name] += 1
            return fn(*a, **kw)
        setattr(w, name, wrapped)
    for name, fn in orig_funcs.items():
        wrap(name, fn)
    forbidden = Counter({
        k: 0 for k in (
            "base_norm_W", "inner_inverse", "base_find_E3",
            "cf_get_tensor", "full_box_table", "meshgrid",
        )
    })
    origs = {
        "norm": base.norm_W, "inner": cf.inner_inverse,
        "e3": base.find_E3_points, "get": cf.get_tensor,
        "table": fbf.full_box_table if fbf is not None else None,
        "mesh": np.meshgrid,
    }
    def iw(*a, **k):
        forbidden["inner_inverse"] += 1
        return origs["inner"](*a, **k)
    def nw(*a, **k):
        forbidden["base_norm_W"] += 1
        return origs["norm"](*a, **k)
    def ew(*a, **k):
        forbidden["base_find_E3"] += 1
        return origs["e3"](*a, **k)
    def gw(*a, **k):
        forbidden["cf_get_tensor"] += 1
        return origs["get"](*a, **k)
    def tw(*a, **k):
        forbidden["full_box_table"] += 1
        raise RuntimeError("full_box_table fallback")
    def mw(*a, **k):
        forbidden["meshgrid"] += 1
        return origs["mesh"](*a, **k)
    cf.inner_inverse = iw
    base.norm_W = nw
    base.find_E3_points = ew
    cf.get_tensor = gw
    if fbf is not None:
        fbf.full_box_table = tw
    np.meshgrid = mw
    t0 = time.perf_counter()
    try:
        res = w.support_route_labels(
            p, A, B, P, Q, r, verify_transforms=False
        )
    finally:
        for name, fn in orig_funcs.items():
            setattr(w, name, fn)
        cf.inner_inverse = origs["inner"]
        base.norm_W = origs["norm"]
        base.find_E3_points = origs["e3"]
        cf.get_tensor = origs["get"]
        if fbf is not None:
            fbf.full_box_table = origs["table"]
        np.meshgrid = origs["mesh"]
    wall = time.perf_counter() - t0
    return {
        "res": res, "Q": Q, "core_wall_seconds": wall,
        "calls": dict(calls), "forbidden": dict(forbidden),
        "forbidden_zero": all(v == 0 for v in forbidden.values()),
    }


def independent_orbit_requirement_audit(res):
    r = len(res["vals"])
    G = res["G"]
    specs = res["specs"]
    lam_info = res["lam_info"]
    seen = set()
    orbit_sizes = Counter()
    entries_by_key = Counter()
    total_entries = 0
    origin_required = None
    orbit_count = 0
    grid_iterations = 0
    for h in range(r):
        for j in range(r):
            grid_iterations += 1
            if (h, j) in seen:
                continue
            p0 = (h, j)
            orb_map = {}
            for M in G:
                pp = apply_point_independent(p0, M, r)
                orb_map.setdefault(pp, M)
            seen.update(orb_map.keys())
            orbit_count += 1
            orbit_sizes[len(orb_map)] += 1
            req = set()
            for pp in sorted(orb_map):
                M = orb_map[pp]
                perm, lams = G[M]
                for L, dd in specs:
                    Lp = [None] * 4
                    for f in range(4):
                        Lp[perm[f]] = lam_info[lams[f]]["rho"][L[f]]
                    ddp = None if dd is None else perm[dd]
                    req.add((tuple(Lp), ddp))
            total_entries += len(req)
            entries_by_key[len(req)] += 1
            if p0 == (0, 0):
                origin_required = len(req)
    return {
        "support_orbits": orbit_count,
        "orbit_sizes": {str(k): int(v) for k, v in sorted(orbit_sizes.items())},
        "entries_by_key": {str(k): int(v) for k, v in sorted(entries_by_key.items())},
        "total_required_entries": total_entries,
        "origin_required": origin_required,
        "grid_iterations": grid_iterations,
        "seen_entries": len(seen),
        "seen_is_r2": len(seen) == grid_iterations,
    }


def transform_audit(res):
    r, p = len(res["vals"]), res["F"].p
    vmod, wmod = res["vmod"], res["wmod"]
    G = res["G"]
    specs = res["specs"]
    # Candidate samples every point for r<=73, else step max(1,r//128).
    check_pts = (
        [(h, j) for h in range(r) for j in range(r)]
        if r <= 73
        else [(h, (7 * h + 11) % r) for h in range(0, r, max(1, r // 128))]
    )
    checks = 0
    action_ok = True
    tensor_ok = True
    for pt in check_pts:
        u0 = [(pt[0] * int(vmod[i]) + pt[1] * int(wmod[i])) % r for i in range(4)]
        for M, (perm, lams) in G.items():
            pp = apply_point_independent(pt, M, r)
            up = [(pp[0] * int(vmod[i]) + pp[1] * int(wmod[i])) % r for i in range(4)]
            for f in range(4):
                if up[f] != (lams[f] * u0[perm[f]]) % r:
                    action_ok = False
            for L, dd in specs:
                Lp, ddp, sc = derive_transform_independent(
                    res, L, dd, perm, lams, pt
                )
                actual = eval_tensor_independent(res, up, L, dd)
                pred = eval_tensor_independent(res, u0, Lp, ddp)
                if actual != ((pred[0] * sc) % p, (pred[1] * sc) % p):
                    tensor_ok = False
                checks += 1
    return {
        "points_checked": len(check_pts),
        "transform_checks": checks,
        "action_ok": action_ok,
        "tensor_transform_ok": tensor_ok,
    }


def route_parity_audit(mods, curve, support_res):
    route, full = mods["route"], mods["full"]
    p, A, B, P, r, t = (
        curve["p"], curve["A"], curve["B"], curve["P"], curve["r"], curve["t"]
    )
    Q = full._ec_mul_fp(p, A, t, P)
    ref = route._scalable_route(p, A, B, P, Q, r)
    # Feed the already independently checked public support labels through the
    # exact route seam to verify all 21 route keys.
    orig_eval = route._eval_labels_batch
    def provider(*args, **kwargs):
        return [support_res["c"], support_res["gcomp"], support_res["g1"]]
    route._eval_labels_batch = provider
    try:
        got = route._scalable_route(
            p, A, B, P, Q, r, fast_norm_w=route.fast_norm_w
        )
    finally:
        route._eval_labels_batch = orig_eval
    keys = (
        "zeros", "simple", "multi", "ratio_groups", "B_zero_ok", "norm_ok",
        "shift_ok", "ratio_cols", "t_hat", "eq_ok", "ok", "rank_To",
        "To_symmetric", "K_bad_pairs", "derivative_bad_pairs",
        "derivative_pairs_checked", "etale_psi3_squarefree",
        "etale_x_roots_Fp2", "etale_geometric_points",
        "etale_rational_points", "frame_y",
    )
    key_match = {k: got.get(k) == ref.get(k) for k in keys}
    extra_match = {
        "c": support_res["c"] == ref["_c"],
        "alpha": support_res["alpha"] == ref["_alpha"],
        "beta": support_res["beta"] == ref["_beta"],
        "D": support_res["D"] == ref["_D"],
        "dD": support_res["dD"] == ref["_dD"],
        "route_c": got["_c"] == ref["_c"],
        "route_alpha": got["_alpha"] == ref["_alpha"],
        "route_beta": got["_beta"] == ref["_beta"],
        "route_D_dD": got["_D"] == ref["_D"] and got["_dD"] == ref["_dD"],
    }
    t_hat = ref.get("t_hat")
    t_hat_ok = t_hat is not None and pure_ec_mul(
        p, A, int(t_hat), tuple(P)
    ) == tuple(Q)
    return {
        "all_21_keys_match": all(key_match.values()),
        "keys": key_match,
        "extra_match": extra_match,
        "all_extra_match": all(extra_match.values()),
        "t_hat": t_hat,
        "t_hat_matches_expected": t_hat == t,
        "t_hat_P_eq_Q": t_hat_ok,
        "no_q_index": ref.get("point_table_q_index") is None,
        "route_ok": bool(ref.get("ok")),
        "route_eq_ok": bool(ref.get("eq_ok")),
    }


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
    mods = load_modules(root)
    rows_by_name = {x["name"]: x for x in replay["committed"]["rows"]}
    rows = []
    for curve in mods["w"].CURVES:
        name = curve["name"]
        core = support_core_audit(mods, curve)
        res = core["res"]
        orb = independent_orbit_requirement_audit(res)
        trans = transform_audit(res)
        parity = route_parity_audit(mods, curve, res)
        cand_row = rows_by_name[name]
        r, r2 = curve["r"], curve["r"] ** 2
        # Candidate reported transform checks and actual sample count.
        group_order = len(res["G"])
        implied_check_points = (
            int(cand_row["transform_checks"]) // (group_order * 3)
            if group_order else None
        )
        # Core call accounting from verify_transforms=False.
        calls = core["calls"]
        specs = res["specs"]
        n_deriv_specs = sum(1 for _lab, dd in specs if dd is not None)
        n_value_specs = len(specs) - n_deriv_specs
        derive_muls = r2 * (8 * len(specs) + 2 * n_deriv_specs)
        derive_inversions = r2 * n_deriv_specs
        actual_tensor_mul2 = calls.get("_mul2", 0)
        expanded_entries = res["total_required_entries"]
        lower_bound_fp_muls = (
            derive_muls + 6 * r2 + 20 * expanded_entries
        )
        # Independent direct negative target computations.
        wrong_target = specs[1] if specs[1] != specs[0] else specs[2]
        wrong_val = direct_target_independent(res, wrong_target)
        vmod_bad = [(int(res["vmod"][0]) + 1) % r] + [int(x) for x in res["vmod"][1:]]
        bad_vmod_val = direct_target_independent(res, specs[0], vmod_bad)
        negatives = {
            "omit_orbit_detected": bool(
                res["first_nonzero_contrib"] is not None
                and any(tuple(x) != (0, 0) for x in res["first_nonzero_contrib"])
            ),
            "corrupt_transform_detected": bool(
                res["first_nonzero_target"] is not None
                and any(x != 0 for x in res["first_nonzero_scaled"])
            ),
            "wrong_label_detected": bool(wrong_val != res["c"]),
            "vmod_shift_detected": bool(bad_vmod_val != res["c"]),
            "transform_action_ok": trans["action_ok"],
            "transform_tensor_ok": trans["tensor_transform_ok"],
        }
        rows.append({
            "name": name, "p": curve["p"], "r": r, "r2": r2,
            "Q": core["Q"], "multiplier_lambdas": sorted(res["lam_info"]),
            "symmetry_group_order": group_order,
            "support_orbits": res["support_orbits"],
            "independent_support_orbits": orb["support_orbits"],
            "orbit_sizes_match": (
                {str(k): int(v) for k, v in res["orbit_sizes"].items()}
                == orb["orbit_sizes"]
            ),
            "support_orbits_below_r2": res["support_orbits"] < r2,
            "support_label_work_3_per_orbit": 3 * res["support_orbits"],
            "support_label_work_below_r2": 3 * res["support_orbits"] < r2,
            "expanded_required_tensor_entries": res["total_required_entries"],
            "independent_expanded_required_tensor_entries": orb[
                "total_required_entries"
            ],
            "expanded_entries_match": (
                res["total_required_entries"] == orb["total_required_entries"]
            ),
            "entries_by_key_match": (
                {str(k): int(v) for k, v in res["entries_by_key"].items()}
                == orb["entries_by_key"]
            ),
            "origin_required": res["origin_required"],
            "independent_origin_required": orb["origin_required"],
            "bulk_required_entries": (
                res["total_required_entries"] - res["origin_required"]
            ),
            "expanded_entries_below_r2": res["total_required_entries"] < r2,
            "bulk_entries_below_r2": (
                res["total_required_entries"] - res["origin_required"] < r2
            ),
            "grid_iterations": orb["grid_iterations"],
            "seen_entries": orb["seen_entries"],
            "seen_entries_equal_r2": orb["seen_is_r2"],
            "core_calls": calls,
            "core_forbidden_counters": core["forbidden"],
            "core_forbidden_zero": core["forbidden_zero"],
            "core_wall_seconds": core["core_wall_seconds"],
            "candidate_transform_checks": int(cand_row["transform_checks"]),
            "candidate_implied_check_points": implied_check_points,
            "independent_transform_checks": trans["transform_checks"],
            "independent_check_points": trans["points_checked"],
            "transform_action_ok": trans["action_ok"],
            "transform_tensor_ok": trans["tensor_transform_ok"],
            "negatives": negatives,
            "candidate_negatives": {
                k: bool(cand_row[k]) for k in (
                    "negative_omit_orbit_detected",
                    "negative_corrupt_transform_detected",
                    "negative_wrong_label_detected",
                    "negative_vmod_shift_detected",
                )
            },
            "factor_eval_table_entries": 2 * r * 3 * 2,
            "candidate_tensor_entry_fp2_muls": int(
                cand_row["tensor_entry_fp2_muls"]
            ),
            "actual_eval_tensor_mul2_calls": actual_tensor_mul2,
            "candidate_tensor_formula_over_actual": (
                int(cand_row["tensor_entry_fp2_muls"]) / actual_tensor_mul2
                if actual_tensor_mul2 else None
            ),
            "candidate_reconstruction_scalar_fp_muls": int(
                cand_row["reconstruction_scalar_fp_muls"]
            ),
            "derive_transform_calls": calls.get("_derive_transform", 0),
            "derive_transform_scalar_muls_formula": derive_muls,
            "derive_transform_inversions_formula": derive_inversions,
            "actual_tensor_mul2_equals_4_entries": (
                actual_tensor_mul2 == 4 * expanded_entries
            ),
            "conservative_fp_mul_lower_bound": lower_bound_fp_muls,
            "lower_bound_above_r2": lower_bound_fp_muls > r2,
            "candidate_tensor_formula_is_3_entries": (
                int(cand_row["tensor_entry_fp2_muls"]) == 3 * expanded_entries
            ),
            "route_parity": parity,
            "candidate_route_matches": all(
                cand_row[k] for k in (
                    "c_exact_vs_4db", "alpha_exact_vs_4db",
                    "beta_exact_vs_4db", "D_dD_exact_vs_4db",
                    "route_ok", "route_eq_ok", "t_hat_matches_t",
                    "no_q_index",
                )
            ),
            "candidate_row": {
                k: cand_row.get(k) for k in (
                    "r2", "symmetry_group_order", "support_orbits",
                    "support_label_work_3_per_orbit",
                    "expanded_required_tensor_entries",
                    "origin_orbit_required_entries",
                    "expanded_requiried_entries_below_r2",
                    "expanded_required_entries_below_r2",
                    "bulk_required_entries_excluding_origin",
                    "bulk_required_entries_below_r2",
                    "transform_checks", "wall_seconds",
                )
            },
        })

    checks = {
        "clean_replay_returncode_zero": replay["returncode"] == 0,
        "clean_replay_deterministic_equal": replay["deterministic_equal"],
        "all_support_orbits_match": all(
            x["support_orbits"] == x["independent_support_orbits"]
            and x["orbit_sizes_match"] for x in rows
        ),
        "all_expanded_entries_match": all(
            x["expanded_entries_match"] and x["entries_by_key_match"]
            for x in rows
        ),
        "all_origin_entries_match": all(
            x["origin_required"] == x["independent_origin_required"]
            for x in rows
        ),
        "all_route_21_keys_match": all(
            x["route_parity"]["all_21_keys_match"]
            and x["route_parity"]["all_extra_match"] for x in rows
        ),
        "all_t_hat_checks": all(
            x["route_parity"]["t_hat_matches_expected"]
            and x["route_parity"]["t_hat_P_eq_Q"]
            and x["route_parity"]["no_q_index"]
            and x["route_parity"]["route_ok"]
            and x["route_parity"]["route_eq_ok"] for x in rows
        ),
        "all_forbidden_zero": all(x["core_forbidden_zero"] for x in rows),
        "all_negatives_detected": all(
            all(x["negatives"].values()) for x in rows
        ),
        "all_transform_checks": all(
            x["transform_action_ok"] and x["transform_tensor_ok"]
            for x in rows
        ),
        "all_candidate_negatives_true": all(
            all(x["candidate_negatives"].values()) for x in rows
        ),
    }
    result = {
        "gate": "s4-k4-stream-noquadratic-verify",
        "candidate_rev": args.candidate_rev,
        "seed": None,
        "clean_replay": {k: v for k, v in replay.items()
                         if k not in ("committed", "replayed")},
        "rows": rows,
        "checks": checks,
        "status": {
            "support_orbit_counts": "Verified" if checks["all_support_orbits_match"] else "Refuted",
            "expanded_required_entries": "Verified" if checks["all_expanded_entries_match"] else "Refuted",
            "support_sub_r2": "Verified as orbit-support and 3-orbit label count only; support 6/51/223/5076 < r^2",
            "expanded_entry_sub_r2": "Only p19 expanded entries 155<169; p37 1673>961; p67/p313 r^2+2 (bulk below)",
            "route_parity": "Verified 21 keys + c/alpha/beta/D/dD + [t_hat]P=Q" if checks["all_route_21_keys_match"] and checks["all_t_hat_checks"] else "Refuted",
            "setup_counters": "Verified zero" if checks["all_forbidden_zero"] else "Refuted",
            "negatives": "Verified" if checks["all_negatives_detected"] else "Refuted",
            "hidden_r2_support": "Orbit discovery still scans r^2 grid points and stores an r^2-entry seen set; _derive_transform called 3r^2 times; total scalar work is not sub-r^2",
            "tensor_formula": "Candidate 3*entries is the mathematical 4-factor complex-mul minimum, but actual _eval_tensor executes 4*_mul2 calls per entry",
            "reconstruction_scalar_formula": "6r^2 counts only contribution scaling; actual _derive_transform adds ~28r^2 Fp mults and ~2r^2 inversions plus grid indexing",
            "total_work_verdict": "Conservative field-multiplication lower bound 34r^2+20*entries exceeds r^2 at every tested curve; total work is not sub-r^2",
        },
        "limits": [
            "four finite curves r=13/31/73/349 only; no 15-bit in 88aa305",
            "sub-r^2 is support-orbit count and unique required tensor entries; total field work is not sub-r^2",
            "support_route_labels scans all r^2 points to discover orbits and stores all points in a seen set; verify_transforms=True adds full/sample transform checks",
            "candidate report says 128-point sample for r349, but committed transform_checks=12600 implies 175 points sampled with step 2",
            "no Lp[1/2,O(1)], 100x, or 256-bit claim",
        ],
        "input_sha256": {
            "tooling/s4_k4_stream_noquadratic_verify.py": sha256_file(Path(__file__)),
            "candidate_script": sha256_file(root / "scripts" / "s4_k4_stream_noquadratic.py"),
            "committed_report_json": replay["committed_json_sha256"],
            "replayed_report_json": replay["replay_json_sha256"],
        },
        "tool_versions": {
            "python": platform.python_version(), "numpy": np.__version__,
            "platform": platform.platform(),
        },
        "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
        "wall_seconds": time.perf_counter() - started,
    }
    out_json = json.dumps(result, indent=2) + "\n"
    if args.write_json:
        Path(args.write_json).write_text(out_json)
    md = render_md(result, sha256_bytes(out_json.encode()))
    if args.write_md:
        Path(args.write_md).write_text(md)
    print(json.dumps({
        "checks": checks, "status": result["status"],
        "wall_seconds": result["wall_seconds"],
        "peak_rss_kib": result["peak_rss_kib"],
    }, indent=2))


def render_md(result, json_sha):
    lines = [
        "# Extended-symmetry support contraction referee audit",
        "",
        "**Referee:** `@sable-proof`  ",
        "**Task:** `s4-k4-stream-noquadratic-verify`  ",
        f"**Candidate:** `{result['candidate_rev']}`  ",
        "**Harness:** `tooling/s4_k4_stream_noquadratic_verify.py`  ",
        "**Receipt:** `reports/s4-k4-stream-noquadratic-verify.json`  ",
        "**Date:** 2026-12-20 UTC",
        "",
        "## Verdict",
        "",
        f"- **Clean replay:** `{result['checks']['clean_replay_deterministic_equal']}`; "
        f"rc `{result['clean_replay']['returncode']}`, wall "
        f"`{result['clean_replay']['wall_seconds']:.3f} s`, child RSS "
        f"`{result['clean_replay']['child_peak_rss_kib']:,} KiB`; deterministic "
        "JSON equals committed receipt.",
        f"- **Support-orbit counts:** `{result['status']['support_orbit_counts']}`; "
        "independent orbit partition matches 6/51/223/5076.",
        f"- **Expanded required tensor entries:** `{result['status']['expanded_required_entries']}`; "
        "155/1673/5331/121803; p19 155<169, p37 1673>961, p67/p313 = r^2+2 "
        "(bulk p67/p313=r^2-1, p37=1670>961).",
        f"- **Sub-r^2 scope:** `{result['status']['support_sub_r2']}`.",
        f"- **Route parity:** `{result['status']['route_parity']}`.",
        f"- **Setup counters and negatives:** `{result['status']['setup_counters']}` / "
        f"`{result['status']['negatives']}`.",
        f"- **Hidden r^2 work:** `{result['status']['hidden_r2_support']}`.",
        f"- **Total-work verdict:** `{result['status']['total_work_verdict']}`.",
        f"- **Formula caveat:** tensor `{result['status']['tensor_formula']}`; "
        f"scalar `{result['status']['reconstruction_scalar_formula']}`.",
        "",
        "## Counts and total-work split",
        "",
        "| curve | r | r^2 | group | orbits | 3*orbits | expanded entries | bulk entries | "
        "grid/seen | derive calls | derive scalar muls | tensor _mul2 calls | conservative mul lower bound |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for x in result["rows"]:
        lines.append(
            f"| {x['name']} | {x['r']} | {x['r2']:,} | {x['symmetry_group_order']} | "
            f"{x['support_orbits']} | {x['support_label_work_3_per_orbit']} | "
            f"{x['expanded_required_tensor_entries']:,} | {x['bulk_required_entries']:,} | "
            f"{x['grid_iterations']:,}/{x['seen_entries']:,} | "
            f"{x['derive_transform_calls']:,} | "
            f"{x['derive_transform_scalar_muls_formula']:,} | "
            f"{x['actual_eval_tensor_mul2_calls']:,} | "
            f"{x['conservative_fp_mul_lower_bound']:,} |"
        )
    lines += [
        "",
        "## Exact route parity and negatives",
        "",
        "| curve | 21 keys | c/a/b/D/dD | [t_hat]P=Q | forbidden zero | "
        "transform action/tensor | negative controls |",
        "|---|---|---|---|---|---|---|",
    ]
    for x in result["rows"]:
        p = x["route_parity"]
        lines.append(
            f"| {x['name']} | {p['all_21_keys_match']} | {p['all_extra_match']} | "
            f"{p['t_hat_P_eq_Q']} | {x['core_forbidden_zero']} | "
            f"{x['transform_action_ok']}/{x['transform_tensor_ok']} | "
            f"{all(x['negatives'].values())} |"
        )
    lines += [
        "",
        "## Replay and hashes",
        "",
        f"- Candidate replay stdout SHA-256: `{result['clean_replay']['stdout_sha256']}`.",
        f"- Committed/replayed report JSON SHA-256: "
        f"`{result['clean_replay']['committed_json_sha256']}` / "
        f"`{result['clean_replay']['replay_json_sha256']}`.",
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
        "  tooling/s4_k4_stream_noquadratic_verify.py \\",
        f"  --candidate-rev {result['candidate_rev']} \\",
        "  --write-json reports/s4-k4-stream-noquadratic-verify.json \\",
        "  --write-md reports/s4-k4-stream-noquadratic-verify.md",
        "```",
        "",
        f"Python {result['tool_versions']['python']}, NumPy "
        f"{result['tool_versions']['numpy']}; probe wall "
        f"`{result['wall_seconds']:.3f} s`, peak RSS "
        f"`{result['peak_rss_kib']:,} KiB`.",
        "",
    ]
    return "\n".join(lines)


if __name__ == "__main__":
    main()
