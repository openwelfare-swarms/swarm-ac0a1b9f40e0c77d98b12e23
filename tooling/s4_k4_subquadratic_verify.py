#!/usr/bin/env python3
"""Independent instrumentation audit for brine's subquadratic K4 full-box provider.

This script does not trust the provider's own r2_traversed/term flags.  It:
  * instruments Python loop headers and NumPy repeat/tile expansions;
  * records calls to old p^2/r^2 setup helpers (get_tensor/inner_inverse,
    norm_W, find_E3_points, plane_interval_weights, full_box_table/old provider);
  * guards against a formal_fseries_full_box.full_box_table fallback;
  * compares returned c/gcomp/g1 (and D/dD when exposed) against the accepted
    4db063b route; and
  * reports actual observed elements/loop counts versus r^2.
"""
from __future__ import annotations

import argparse
import ast
import collections
import hashlib
import inspect
import json
import os
import resource
import sys
import tarfile
import tempfile
import time
from pathlib import Path

FIXTURES = [
    {"name": "canonical", "p": 19, "A": 0, "B": 2, "P": [4, 3],
     "Q": [8, 1], "r": 13, "t": 7},
    {"name": "p37", "p": 37, "A": 5, "B": 11, "P": [0, 14],
     "Q": [21, 33], "r": 31, "t": 12},
    {"name": "p67", "p": 67, "A": 0, "B": 2, "P": [2, 12],
     "Q": [25, 4], "r": 73, "t": 3},
    {"name": "p313", "p": 313, "A": 0, "B": 10, "P": [1, 18],
     "Q": [299, 205], "r": 349, "t": 17},
]


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_text(text: str) -> str:
    return sha256_bytes(text.encode("utf-8"))


def file_sha(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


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


def materialize(root_arg, rev_arg, repo):
    if root_arg:
        return Path(root_arg).resolve(), None
    tmp = tempfile.TemporaryDirectory(prefix="owf-k4-subquad-verify-")
    raw = __import__("subprocess").check_output(["git", "archive", rev_arg], cwd=repo)
    import io
    with tarfile.open(fileobj=io.BytesIO(raw), mode="r:") as arc:
        arc.extractall(tmp.name, filter="data")
    return Path(tmp.name), tmp


def loop_lines_for(root: Path):
    """Return AST loop-header line numbers for candidate Python files."""
    lines = {}
    for path in root.rglob("*.py"):
        try:
            tree = ast.parse(path.read_text())
        except (OSError, SyntaxError):
            continue
        lines[str(path.resolve())] = {
            node.lineno for node in ast.walk(tree)
            if isinstance(node, (
                ast.For, ast.AsyncFor, ast.While,
                ast.ListComp, ast.SetComp, ast.DictComp, ast.GeneratorExp,
            ))
        }
    return lines


def choose_provider(k4, explicit_module=None, explicit_function=None):
    import importlib
    candidates = []
    if explicit_module:
        mod = importlib.import_module(explicit_module)
        if explicit_function and hasattr(mod, explicit_function):
            return mod, getattr(mod, explicit_function)
        candidates.append((mod, explicit_function or "full_box_provider"))
    for mod_name, fn_name in (
        ("s4_k4_subquadratic_full_box", "full_box_subquadratic_provider"),
        ("s4_k4_subquadratic_full_box", "subquadratic_full_box_provider"),
        ("s4_k4_subquadratic_full_box", "full_box_provider"),
        ("s4_k4_full_derivative_box", "full_box_subquadratic_provider"),
        ("s4_k4_full_derivative_box", "subquadratic_full_box_provider"),
        ("s4_k4_full_derivative_box", "full_box_provider"),
    ):
        try:
            mod = importlib.import_module(mod_name)
        except Exception:
            continue
        if hasattr(mod, fn_name):
            candidates.append((mod, fn_name))
            break
    if not candidates:
        raise RuntimeError("no K4 full-box provider function found")
    mod, name = candidates[0]
    return mod, getattr(mod, name)


def call_provider(fn, p, A, B, P, Q, r):
    sig = inspect.signature(fn)
    params = list(sig.parameters)
    if len(params) >= 6:
        return fn(p, A, B, P, Q, r)
    return fn({"p": p, "A": A, "B": B, "P": P, "Q": Q, "r": r})


def scalar_meta(result):
    """Keep small scalar/list provenance fields; hash large arrays instead."""
    if not isinstance(result, dict):
        return {}
    out = {}
    large = {}
    for k, v in result.items():
        if k in ("D_total", "dD_totals", "cols", "specs", "p", "A", "B",
                 "P", "Q", "r", "D", "dD"):
            if k in ("D_total", "dD_totals"):
                large[k] = sha256_text(json.dumps(canonicalize(v), sort_keys=True))
            continue
        if isinstance(v, (bool, int, float, str)) or v is None:
            out[k] = v
        elif isinstance(v, (list, tuple)):
            if len(v) <= 32 and all(isinstance(x, (bool, int, float, str, type(None))) for x in v):
                out[k] = v
            else:
                large[k] = {"length": len(v)}
        elif isinstance(v, dict):
            small = {}
            for kk, vv in v.items():
                if isinstance(vv, (bool, int, float, str)) or vv is None:
                    small[str(kk)] = vv
                elif isinstance(vv, (list, tuple)) and len(vv) <= 32:
                    small[str(kk)] = vv
            if small:
                out[k] = small
    out["_large_hashes"] = large
    return out


def audit_fixture(root, fixture, provider_mod, provider_fn):
    import check_formal as cf
    import deep_compress_probe as deep
    import formal_fseries_full_box as fbf
    import formal_interval_recursion as fir
    import formal_theta_interval_engine as old
    import geom_e2e_full as full
    import geom_e2e_prototype as base
    import s3_b_full_route as route
    import s3_scalable_b as sb
    import numpy as np

    p, A, B = fixture["p"], fixture["A"], fixture["B"]
    P, Q, r = tuple(fixture["P"]), tuple(fixture["Q"]), fixture["r"]
    r2 = r * r

    # Reference accepted route (all public inputs).
    ref = route._scalable_route(p, A, B, P, Q, r)
    ex = sb.extract_B(p, A, P, Q, r)
    specs, prodS, col0dd0 = fbf.plane_specs(p, ex["cols"])
    F = base.make_F2(p)
    ref_gcomp = F.mul(ref["_alpha"], (col0dd0, 0))
    ref_g1 = F.mul(ref["_beta"], (prodS, 0))

    def norm_f2_list(v):
        return [[int(x[0]), int(x[1])] for x in v]

    ref_D = norm_f2_list(ref["_D"])
    ref_dD = [
        [[int(ref["_dD"][k][dd][0]), int(ref["_dD"][k][dd][1])]
         for k in range(81)]
        for dd in range(4)
    ]

    records = {
        "calls": collections.Counter(),
        "inner_inverse": [],
        "norm_W": [],
        "plane_interval_weights": [],
        "full_box_table": [],
        "old_provider": [],
        "full_box_interval_weighted": [],
        "np_alloc": [],
        "func_calls": collections.Counter(),
    }
    patches = []

    def patch(mod, attr, label, pre=None, post=None):
        if not hasattr(mod, attr):
            return
        orig = getattr(mod, attr)
        def wrapped(*a, **kw):
            records["calls"][label] += 1
            if pre:
                pre(a, kw)
            val = orig(*a, **kw)
            if post:
                post(a, kw, val)
            return val
        setattr(mod, attr, wrapped)
        patches.append((mod, attr, orig))

    patch(cf, "get_tensor", "cf.get_tensor")
    patch(cf, "monomials", "cf.monomials")
    patch(cf, "inner_inverse", "cf.inner_inverse",
          post=lambda a, kw, v: records["inner_inverse"].append(
              list(getattr(a[0], "shape", [])) if a else []
          ))
    patch(base, "norm_W", "base.norm_W",
          post=lambda a, kw, v: records["norm_W"].append(
              int(a[0].p) if a and hasattr(a[0], "p") else None
          ))
    patch(base, "find_E3_points", "base.find_E3_points")
    patch(old, "_plane_label_setup", "old._plane_label_setup")
    patch(route, "fast_norm_w", "route.fast_norm_w")
    patch(sb, "extract_B", "sb.extract_B")
    patch(fir, "plane_interval_weights", "fir.plane_interval_weights",
          post=lambda a, kw, v: records["plane_interval_weights"].append(
              canonicalize(v[1]) if isinstance(v, tuple) and len(v) > 1 else None
          ))
    # Guard against the r^2 table fallback.
    original_table = fbf.full_box_table
    def forbidden_table(*_a, **_kw):
        records["calls"]["fbf.full_box_table"] += 1
        raise RuntimeError("formal_fseries_full_box.full_box_table fallback called")
    fbf.full_box_table = forbidden_table
    patches.append((fbf, "full_box_table", original_table))

    # Record old r^2 providers if a new provider calls them.
    patch(provider_mod, "full_box_interval_weighted",
          "provider_mod.full_box_interval_weighted",
          post=lambda a, kw, v: records["full_box_interval_weighted"].append(1))
    if hasattr(provider_mod, "full_box_provider"):
        patch(provider_mod, "full_box_provider", "provider_mod.full_box_provider",
              post=lambda a, kw, v: records["old_provider"].append(1))

    np_names = ("repeat", "tile", "array", "zeros", "ones", "empty",
                "arange", "meshgrid", "einsum", "matmul", "dot")
    np_originals = {name: getattr(np, name) for name in np_names}
    def tracked_np(name, orig):
        def wrapped(*a, **kw):
            val = orig(*a, **kw)
            if isinstance(val, (tuple, list)):
                arrs = [x for x in val if hasattr(x, "size")]
            else:
                arrs = [val] if hasattr(val, "size") else []
            for arr in arrs:
                size = int(arr.size)
                if size:
                    records["np_alloc"].append({"fn": name, "size": size})
            return val
        return wrapped
    for name, orig in np_originals.items():
        setattr(np, name, tracked_np(name, orig))

    loop_lines = loop_lines_for(root)
    line_hits = collections.Counter()
    def local_trace(frame, event, arg):
        if event == "line":
            line_hits[(frame.f_code.co_filename, frame.f_lineno)] += 1
        return local_trace
    def global_trace(frame, event, arg):
        if event in ("call", "line"):
            fn = str(Path(frame.f_code.co_filename).resolve())
            if event == "call" and fn in loop_lines:
                records["func_calls"][frame.f_code.co_name] += 1
            if fn in loop_lines:
                return local_trace
        return None

    t0 = time.perf_counter()
    sys.settrace(global_trace)
    try:
        raw = call_provider(provider_fn, p, A, B, P, Q, r)
    finally:
        sys.settrace(None)
        for mod, attr, orig in reversed(patches):
            setattr(mod, attr, orig)
        for name, orig in np_originals.items():
            setattr(np, name, orig)
    provider_wall = time.perf_counter() - t0

    # Parse provider output.
    values = None
    metadata = {}
    D_provider = None
    dD_provider = None
    if isinstance(raw, dict):
        metadata = scalar_meta(raw)
        values = [raw.get("cval", raw.get("c")), raw.get("gcomp"), raw.get("g1")]
        D_provider = raw.get("D_total")
        dD_provider = raw.get("dD_totals")
    elif isinstance(raw, (tuple, list)):
        if len(raw) >= 3:
            values = list(raw[:3])
            if len(raw) > 3 and isinstance(raw[3], dict):
                metadata = scalar_meta(raw[3])
        elif len(raw) == 2:
            values = list(raw[0]) if isinstance(raw[0], (tuple, list)) else None
            metadata = scalar_meta(raw[1]) if isinstance(raw[1], dict) else {}
    if values is None or any(v is None for v in values):
        raise RuntimeError(f"provider returned no c/gcomp/g1: {type(raw)}")

    values_ok = [
        values[0] == ref["_c"],
        values[1] == ref_gcomp,
        values[2] == ref_g1,
    ]
    D_ok = None
    dD_ok = None
    if D_provider is not None:
        D_ok = norm_f2_list(D_provider) == ref_D
    if dD_provider is not None:
        dD_provider_by_dir = [
            norm_f2_list(direction) for direction in dD_provider
        ]
        # Accept either 4 x 81 or 81 x 4 layout.
        if dD_provider_by_dir and len(dD_provider_by_dir) == 81 and len(dD_provider_by_dir[0]) == 4:
            dD_provider_by_dir = [
                [dD_provider_by_dir[k][dd] for k in range(81)]
                for dd in range(4)
            ]
        dD_ok = dD_provider_by_dir == ref_dD

    # Loop-header hit counts from the trace.
    loop_hits = []
    for (filename, lineno), hits in line_hits.items():
        if filename in loop_lines and lineno in loop_lines[filename]:
            loop_hits.append({
                "file": str(Path(filename).relative_to(root)),
                "line": lineno,
                "hits": hits,
            })
    loop_hits.sort(key=lambda x: x["hits"], reverse=True)
    max_loop_hits = max((x["hits"] for x in loop_hits), default=0)
    np_max = max(
        (x["size"] for x in records["np_alloc"]), default=0
    )
    inner_shapes = records["inner_inverse"]
    old_get_tensor = records["calls"].get("cf.get_tensor", 0)
    old_inner = records["calls"].get("cf.inner_inverse", 0)
    old_norm_w = len(records["norm_W"])
    old_find_e3 = records["calls"].get("base.find_E3_points", 0)
    interval_weight_calls = len(records["plane_interval_weights"])
    fallback_calls = records["calls"].get("fbf.full_box_table", 0)
    old_provider_calls = records["calls"].get("provider_mod.full_box_provider", 0)
    old_weighted_calls = records["calls"].get("provider_mod.full_box_interval_weighted", 0)

    reported_r2 = metadata.get("r2_traversed")
    reported_support = metadata.get("support_points")
    reported_terms = metadata.get("point_label_terms_total", metadata.get("total_work"))
    checks = {
        "provider_values_exact": all(values_ok),
        "provider_values": {
            "c": values_ok[0], "gcomp": values_ok[1], "g1": values_ok[2]
        },
        "provider_D_exact": D_ok,
        "provider_dD_exact": dD_ok,
        "reported_r2_traversed": reported_r2,
        "reported_r2_false": reported_r2 is False,
        "observed_r2_loop_or_array": bool(max_loop_hits >= r2 or np_max >= r2),
        "max_python_loop_line_hits": max_loop_hits,
        "max_np_alloc_elements": np_max,
        "old_get_tensor_calls": old_get_tensor,
        "old_inner_inverse_calls": old_inner,
        "old_norm_W_calls": old_norm_w,
        "old_find_E3_calls": old_find_e3,
        "plane_interval_weight_calls": interval_weight_calls,
        "full_box_table_fallback_calls": fallback_calls,
        "old_full_box_provider_calls": old_provider_calls,
        "old_full_box_interval_weighted_calls": old_weighted_calls,
        "no_hidden_old_setup": bool(
            old_get_tensor == 0 and old_inner == 0 and old_norm_w == 0
            and old_find_e3 == 0 and interval_weight_calls == 0
        ),
        "no_fallback": bool(
            fallback_calls == 0 and old_provider_calls == 0 and old_weighted_calls == 0
        ),
        "reported_terms": reported_terms,
        "reported_support_points": reported_support,
        "reported_terms_below_r2": (
            reported_terms is not None and reported_terms < r2
        ),
        "reported_support_below_r2": (
            reported_support is not None and reported_support < r2
        ),
    }
    return {
        "name": fixture["name"],
        "p": p, "A": A, "B": B, "P": list(P), "Q": list(Q), "r": r,
        "r2": r2,
        "provider_module": provider_mod.__name__,
        "provider_function": provider_fn.__name__,
        "provider_wall_seconds": provider_wall,
        "provider_metadata": metadata,
        "provider_result_sha256": sha256_text(
            json.dumps(canonicalize({
                "values": values,
                "metadata": metadata,
            }), sort_keys=True)
        ),
        "route_reference": {
            "route_ok": bool(ref["ok"]),
            "route_eq_ok": bool(ref["eq_ok"]),
            "t_hat": ref["t_hat"],
            "no_q_index": ref["point_table_q_index"] is None,
            "K_bad_pairs": ref["K_bad_pairs"],
            "derivative_bad_pairs": ref["derivative_bad_pairs"],
            "zeros": ref["zeros"],
            "simple": ref["simple"],
            "multi": ref["multi"],
        },
        "inner_inverse_shapes": inner_shapes,
        "norm_W_calls": records["norm_W"],
        "plane_interval_weight_stats": records["plane_interval_weights"],
        "np_alloc_top": sorted(
            records["np_alloc"], key=lambda x: x["size"], reverse=True
        )[:20],
        "func_calls": dict(sorted(records["func_calls"].items())),
        "loop_line_hits_top": loop_hits[:20],
        "checks": checks,
    }


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--root")
    parser.add_argument("--rev")
    parser.add_argument("--provider-module")
    parser.add_argument("--provider-function")
    parser.add_argument("--curves", nargs="*")
    parser.add_argument("--write-json")
    args = parser.parse_args(argv)
    repo = Path(__file__).resolve().parents[1]
    root, temp = materialize(args.root, args.rev, repo)
    sys.path[:0] = [
        str(root / "prototypes"),
        str(root / "scripts"),
        str(root / "artifacts" / "prime-field-formal-source"),
        str(root / "src"),
    ]
    import s4_k4_full_derivative_box as k4
    provider_mod, provider_fn = choose_provider(
        k4, args.provider_module, args.provider_function
    )
    fixtures = FIXTURES
    if args.curves:
        fixtures = [f for f in fixtures if f["name"] in args.curves]
    started = time.perf_counter()
    rows = [audit_fixture(root, f, provider_mod, provider_fn) for f in fixtures]
    out = {
        "gate": "s4-k4-subquadratic-verify",
        "schema": "owf-k4-subquadratic-audit-v1",
        "created_utc_epoch": time.time(),
        "root": str(root),
        "revision": args.rev,
        "provider_module": provider_mod.__name__,
        "provider_function": provider_fn.__name__,
        "source_sha256": {
            str(p.relative_to(root)): file_sha(p)
            for p in sorted(root.rglob("*.py"))
            if p.name in (
                "s4_k4_full_derivative_box.py",
                "s4_k4_subquadratic_full_box.py",
                "formal_fseries_full_box.py",
                "formal_theta_interval_engine.py",
                "formal_interval_recursion.py",
                "s4_k4_square_root_recursion.py",
                "geom_e2e_prototype.py",
                "s3_b_full_route.py",
            )
        },
        "rows": rows,
        "checks": {
            "all_provider_values_exact": all(
                r["checks"]["provider_values_exact"] for r in rows
            ),
            "all_r2_reported_false": all(
                r["checks"]["reported_r2_false"] for r in rows
            ),
            "all_observed_no_r2_loop_or_array": all(
                not r["checks"]["observed_r2_loop_or_array"] for r in rows
            ),
            "all_no_hidden_old_setup": all(
                r["checks"]["no_hidden_old_setup"] for r in rows
            ),
            "all_no_fallback": all(r["checks"]["no_fallback"] for r in rows),
            "all_reported_terms_below_r2": all(
                r["checks"]["reported_terms_below_r2"] for r in rows
            ),
            "all_reported_support_below_r2": all(
                r["checks"]["reported_support_below_r2"] for r in rows
            ),
        },
        "wall_seconds": time.perf_counter() - started,
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "limits": [
            "finite curves only",
            "trace/array instrumentation is independent of provider-declared flags",
            "NumPy C-level work outside repeat/tile/loop events can only be bounded by shapes/source audit",
            "no Lp/100x/256-bit claim",
        ],
    }
    out["all_pass"] = all(out["checks"].values())
    if args.write_json:
        Path(args.write_json).write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps(out, indent=2, sort_keys=True))
    if temp is not None:
        temp.cleanup()
    return 0 if out["all_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
