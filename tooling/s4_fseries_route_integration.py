#!/usr/bin/env python3
"""Integrate formal Fseries label sums into the accepted 4db063b full route.

The accepted route `_scalable_route` ordinarily calls `_eval_labels_batch`.
This adapter (installed into `s3_b_full_route` for the candidate tree, or used
as a context manager in the parity worker) replaces that one label-sum stage
with a formal provider that must return all three label sums (c, gcomp, g1)
for the full [0,r)^2 box.  All other route stages, including the structural
D/dD law, K, B/plane extraction, To/rank, recovery and checks, stay unchanged.

The current executable provider is the verified 70f9cfa full-box Fseries table
(`formal_fseries_full_box.full_box_table`), which still traverses r^2 points.
The provider interface is kept separate so a later K4/terminal recursion can
replace the provider without changing the route.
"""
from __future__ import annotations

import argparse
import contextlib
import hashlib
import importlib.metadata
import json
import os
import platform
import resource
import shlex
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time
from pathlib import Path

import numpy as np

BASELINE_REV = "4db063b8dc1576adcc02ea3759137819d7f728f1"
PROVIDER_REV = "70f9cfa3c637945bdad5395dde522cb0e662cd02"
FIXTURES = [
    {"name": "canonical_p19_r13", "p": 19, "A": 0, "B": 2,
     "P": [4, 3], "Q": [8, 1], "r": 13, "t": 7},
    {"name": "larger_p37_r31", "p": 37, "A": 5, "B": 11,
     "P": [0, 14], "Q": [21, 33], "r": 31, "t": 12},
    {"name": "larger_p67_r73", "p": 67, "A": 0, "B": 2,
     "P": [2, 12], "Q": [25, 4], "r": 73, "t": 3},
    {"name": "larger_p313_r349", "p": 313, "A": 0, "B": 10,
     "P": [1, 18], "Q": [299, 205], "r": 349, "t": 17},
    {"name": "blind_p19_r13_t11", "p": 19, "A": 0, "B": 2,
     "P": [4, 3], "Q": [18, 1], "r": 13, "t": 11},
]
KEYS = (
    "zeros", "simple", "multi", "ratio_groups", "B_zero_ok", "norm_ok",
    "shift_ok", "ratio_cols", "t_hat", "eq_ok", "ok", "rank_To",
    "To_symmetric", "K_bad_pairs", "derivative_bad_pairs",
    "derivative_pairs_checked", "etale_psi3_squarefree", "etale_x_roots_Fp2",
    "etale_geometric_points", "etale_rational_points", "frame_y",
)
PINNED_ENV = {
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "RAYON_NUM_THREADS": "1",
    "LEAN_NUM_THREADS": "1",
}


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_json(value) -> str:
    return sha256_bytes(
        json.dumps(value, sort_keys=True, separators=(",", ":")).encode("utf-8")
    )


def file_sha(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def tool_versions():
    out = {"python": platform.python_version(), "platform": platform.platform()}
    for key, dist in (("numpy", "numpy"), ("python_flint", "python-flint"),
                      ("sympy", "sympy")):
        try:
            out[key] = importlib.metadata.version(dist)
        except importlib.metadata.PackageNotFoundError:
            out[key] = "unavailable"
    return out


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


def _provider_full_box(ctx):
    """70f9cfa full-box Fseries table, returning the three route label sums."""
    import formal_fseries_full_box as ffbox
    import geom_e2e_prototype as base

    r = ctx["r"]
    F = base.make_F2(ctx["p"])
    box = ffbox.full_box_table(
        F, ctx["y"], ctx["C"], ctx["dC"], ctx["hs"],
        ctx["vmod"], ctx["wmod"], r, ctx["specs"],
    )
    if box["points"] != r * r:
        raise ValueError("full-box provider did not cover r^2 points")
    if not box["r2_traversed"]:
        raise ValueError("full-box provider unexpectedly claims sub-r^2 traversal")
    return [box["cval"], box["gcomp"], box["g1"]], {
        "provider": "formal_fseries_full_box.full_box_table",
        "full_box": True,
        "points_covered": box["points"],
        "support_keys": box["support_keys"],
        "r2_traversed": bool(box["r2_traversed"]),
        "sub_r2_work": bool(box["sub_r2_work"]),
    }


def _provider_k4_full_box(ctx):
    """Setup-based full-box c/gcomp/g1 provider from brine's K4 module.

    Uses the route's already-computed frames/plane (including any negative
    mutation) via a scoped setup override, and passes only public (p,A,B,P,Q,r)
    to the provider.  No `formal_fseries_full_box.full_box_table` fallback is
    permitted while this provider runs.
    """
    import s4_k4_full_derivative_box as k4
    import geom_e2e_prototype as base
    import s3_b_full_route as route
    import s3_scalable_b as sb

    call = ctx.get("call_context")
    if call is None:
        raise RuntimeError("K4 provider has no captured route call context")
    p, A, B, P, Q, r = (
        call["p"], call["A"], call["B"], call["P"], call["Q"], call["r"]
    )
    ex = sb.extract_B(p, A, P, Q, r)
    if ex["q"] is None or not ex["q_in_plane"]:
        raise RuntimeError("public B extraction failed inside K4 provider")

    original_setup = k4.old._plane_label_setup

    def route_setup(_p, _A, _B, _P, _Q, _r):
        return (
            base.make_F2(_p),
            ctx["y"], ctx["C"], ctx["dC"], ctx["hs"],
            ctx["vmod"], ctx["wmod"], ex["q"], ex["cols"], ex,
        )

    k4.old._plane_label_setup = route_setup
    try:
        res = k4.full_box_provider(
            p, A, B, P, Q, r, weights=None, expanded_weights=False
        )
    finally:
        k4.old._plane_label_setup = original_setup

    if res.get("full_box_table_fallback_used") is not False:
        raise RuntimeError("K4 full_box_provider reports a full_box_table fallback")
    values = [res.get("cval", res.get("c")), res["gcomp"], res["g1"]]
    if any(v is None for v in values):
        raise RuntimeError("K4 full_box_provider did not return c/gcomp/g1")
    support_points = int(res.get("support_points", 0))
    box_points = int(res.get("box_points", r * r))
    if box_points != r * r:
        raise RuntimeError(
            f"K4 full-box provider box {box_points} != r^2 {r * r}"
        )
    if support_points <= 0 or support_points > box_points:
        raise RuntimeError(
            f"K4 full-box provider evaluated support {support_points} outside 0..{box_points}"
        )
    return values, {
        "provider": "s4_k4_full_derivative_box.full_box_provider",
        "full_box": True,
        "points_covered": box_points,
        "support_points": support_points,
        "box_points": box_points,
        "evaluated_points": support_points,
        "r2_traversed": bool(res.get("r2_traversed")),
        "orbit_mode": bool(res.get("orbit_mode", False)),
        "weights_source": res.get("weights_source", "unknown"),
        "weights_info": res.get("interval_weight_info", {}),
        "point_label_terms_formula": int(
            res.get("point_label_terms_total", 5 * 81 * r * r)
        ),
        "f2_tensor_muls_formula": int(
            res.get("f2_tensor_muls_formula", 5 * r * r * 117)
        ),
        "full_box_table_fallback_used": bool(
            res.get("full_box_table_fallback_used")
        ),
        "k4_recursion_table_used": bool(res.get("k4_recursion_table_used", False)),
    }


@contextlib.contextmanager
def _forbid_full_box_fallback():
    """Make an accidental r^2 full_box_table fallback fail loudly."""
    import formal_fseries_full_box as ffbox

    original = ffbox.full_box_table
    def forbidden(*_args, **_kwargs):
        raise RuntimeError("r^2 formal_fseries_full_box.full_box_table fallback invoked")

    ffbox.full_box_table = forbidden
    try:
        yield
    finally:
        ffbox.full_box_table = original


PROVIDERS = {
    "full-box": _provider_full_box,
    "k4-full-box": _provider_k4_full_box,
    "k4-subquadratic": _provider_k4_full_box,
}


def _apply_provider(route_ns, provider_kind):
    """Install provider wrappers into a route module namespace."""
    if provider_kind not in PROVIDERS:
        raise ValueError(f"unknown provider {provider_kind!r}")
    if route_ns.get("_s4_formal_state") is not None:
        return route_ns["_s4_formal_state"]

    orig_precompute = route_ns["_precompute_eval_tables"]
    orig_eval = route_ns["_eval_labels_batch"]
    orig_scalable = route_ns.get("_scalable_route")
    state = {
        "provider_kind": provider_kind,
        "originals": {"_precompute_eval_tables": orig_precompute,
                      "_eval_labels_batch": orig_eval,
                      "_scalable_route": orig_scalable},
        "setup": None,
        "call_context": None,
        "calls": 0,
        "provider_wall_seconds": 0.0,
        "provider_points": 0,
        "last_metadata": None,
    }

    def capture_precompute(p, y, C, dC, hs, r):
        state["setup"] = {"p": p, "y": y, "C": C, "dC": dC, "hs": hs, "r": r}
        return orig_precompute(p, y, C, dC, hs, r)

    def capture_scalable(p, A, B, P, Q, r, *a, **kw):
        state["call_context"] = {
            "p": p, "A": A, "B": B, "P": P, "Q": Q, "r": r
        }
        return orig_scalable(p, A, B, P, Q, r, *a, **kw)

    def formal_eval_labels(p, nr, y, r, vmod, wmod, vals, dvals,
                           fac_table, specs, dtype=None, chunk=128):
        setup = state["setup"]
        if setup is None or setup["p"] != p or setup["r"] != r:
            raise RuntimeError("formal provider called without matching setup")
        ctx = {
            **setup,
            "call_context": state.get("call_context"),
            "nr": nr,
            "vmod": vmod,
            "wmod": wmod,
            "vals": vals,
            "dvals": dvals,
            "fac_table": fac_table,
            "specs": specs,
        }
        t0 = time.perf_counter()
        if provider_kind.startswith("k4"):
            with _forbid_full_box_fallback():
                values, metadata = PROVIDERS[provider_kind](ctx)
            metadata = dict(metadata)
            metadata["no_r2_fallback"] = True
        else:
            values, metadata = PROVIDERS[provider_kind](ctx)
        elapsed = time.perf_counter() - t0
        if not (isinstance(values, (list, tuple)) and len(values) == 3):
            raise ValueError("formal provider must return all three label sums")
        if not metadata.get("full_box"):
            raise ValueError("formal provider must cover the full-box instance")
        state["calls"] += 1
        state["provider_wall_seconds"] += elapsed
        state["provider_points"] += int(metadata.get("points_covered", 0))
        state["last_metadata"] = metadata
        return list(values)

    route_ns["_precompute_eval_tables"] = capture_precompute
    route_ns["_eval_labels_batch"] = formal_eval_labels
    if orig_scalable is not None:
        route_ns["_scalable_route"] = capture_scalable
    route_ns["_s4_formal_state"] = state
    return state


def install(route_ns, provider_kind="full-box"):
    """Apply permanently to the candidate route module (used in gate tree)."""
    return _apply_provider(route_ns, provider_kind)


@contextlib.contextmanager
def formal_label_context(route_ns, provider_kind="full-box"):
    """Temporarily apply provider wrappers to an unpatched route module."""
    previous_pre = route_ns["_precompute_eval_tables"]
    previous_eval = route_ns["_eval_labels_batch"]
    previous_scalable = route_ns.get("_scalable_route")
    previous_state = route_ns.get("_s4_formal_state")
    route_ns.pop("_s4_formal_state", None)
    state = _apply_provider(route_ns, provider_kind)
    try:
        yield state
    finally:
        route_ns["_precompute_eval_tables"] = previous_pre
        route_ns["_eval_labels_batch"] = previous_eval
        if previous_scalable is not None:
            route_ns["_scalable_route"] = previous_scalable
        if previous_state is None:
            route_ns.pop("_s4_formal_state", None)
        else:
            route_ns["_s4_formal_state"] = previous_state


def _counted_call(base, fn, *args, **kwargs):
    keys = ("mul", "add", "sub", "inv", "scale")
    original = {k: getattr(base.F2, k) for k in keys}
    counts = {k: 0 for k in keys}
    for k, orig in original.items():
        def wrapped(self, *a, _k=k, _o=orig):
            counts[_k] += 1
            return _o(self, *a)
        setattr(base.F2, k, wrapped)
    t0 = time.perf_counter()
    result = fn(*args, **kwargs)
    wall = time.perf_counter() - t0
    for k, orig in original.items():
        setattr(base.F2, k, orig)
    return result, counts, wall


def _worker(args):
    root = Path(args.root).resolve()
    sys.path[:0] = [
        str(root / "prototypes"),
        str(root / "artifacts" / "prime-field-formal-source"),
        str(root / "scripts"),
        str(root / "src"),
    ]
    import geom_e2e_prototype as base
    import geom_e2e_full as full
    import deep_compress_probe as deep
    import s3_b_full_route as route
    import s3_scalable_b as sb

    p, A, B = args.p, args.A, args.B
    P, Q, r = tuple(args.P), tuple(args.Q), args.r
    negative = None if args.negative == "none" else args.negative

    def call():
        if args.mode == "baseline":
            return full.solve_public(
                p, A, B, P, Q, r,
                negative_nonisotropic=(negative == "nonisotropic"),
                negative_mu=(negative == "mu"),
            )
        if args.mode == "reference":
            return route._scalable_route(
                p, A, B, P, Q, r,
                negative_nonisotropic=(negative == "nonisotropic"),
                negative_mu=(negative == "mu"),
            )
        raise ValueError(args.mode)

    provider_state = None
    if args.mode == "integrated":
        with formal_label_context(route.__dict__, args.provider) as provider_state:
            call_fn = lambda: route._scalable_route(
                p, A, B, P, Q, r,
                negative_nonisotropic=(negative == "nonisotropic"),
                negative_mu=(negative == "mu"),
            )
            out, counts, wall = _counted_call(base, call_fn)
        provider_state = dict(provider_state)
        provider_state.pop("originals", None)
    else:
        out, counts, wall = _counted_call(base, call)

    q = None
    b_orth = None
    plane_witness = None
    if args.mode != "baseline" and "B_extract" in out:
        q = out["B_extract"].get("q")
        if q is not None:
            cols = full._basis_cols(q)
            b_orth = all(sum(int(x) * int(x) for x in col) == r for col in cols) and all(
                sum(int(cols[i][j]) * int(cols[k][j]) for j in range(4)) == 0
                for i in range(4) for k in range(4) if i != k
            )
            ex = sb.extract_B(p, A, P, Q, r)
            plane_witness = sb.plane_membership_witness(
                ex["q"], ex["vmod"], ex["wmod"], r
            ) is not None

    result = {
        "mode": args.mode,
        "provider": args.provider if args.mode == "integrated" else None,
        "negative": args.negative,
        "rc": 0,
        "wall_seconds_counted": wall,
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "f2_counts": counts,
        "f2_total": sum(counts.values()),
        "outputs": {k: canonicalize(out[k]) for k in KEYS},
        "output_sha256": sha256_json({k: canonicalize(out[k]) for k in KEYS}),
        "D_sha256": sha256_json(out.get("_D")) if "_D" in out else None,
        "dD_sha256": sha256_json(out.get("_dD")) if "_dD" in out else None,
        "K_sha256": sha256_json(out.get("_K")) if "_K" in out else None,
        "B_extract": canonicalize(out.get("B_extract")),
        "B_orthogonal": b_orth,
        "plane_witness": plane_witness,
        "no_q_index": out.get("point_table_q_index", "absent") is None,
        "t_hat": out.get("t_hat"),
        "eq_ok": out.get("eq_ok"),
        "ok": out.get("ok"),
        "zeros": out.get("zeros"),
        "simple": out.get("simple"),
        "multi": out.get("multi"),
        "K_bad_pairs": out.get("K_bad_pairs"),
        "derivative_bad_pairs": out.get("derivative_bad_pairs"),
        "provider_state": provider_state,
        "deep_K_sha256": None,
    }
    if args.mode != "baseline":
        K_indep, krank, krows, _ = deep.fast_k(p, A, B)
        result["deep_K_sha256"] = sha256_json(K_indep)
        result["K_indep_equal"] = result["K_sha256"] == result["deep_K_sha256"]
        result["K_rank"] = krank
        result["K_rows"] = krows
    print(json.dumps(result, sort_keys=True))
    return 0


def _run_worker(root: Path, mode: str, fixture: dict, provider: str,
                negative: str = "none") -> dict:
    cmd = [
        sys.executable, str(Path(__file__).resolve()), "--worker",
        "--root", str(root), "--mode", mode, "--provider", provider,
        "--p", str(fixture["p"]), "--A", str(fixture["A"]),
        "--B", str(fixture["B"]),
        "--P", str(fixture["P"][0]), str(fixture["P"][1]),
        "--Q", str(fixture["Q"][0]), str(fixture["Q"][1]),
        "--r", str(fixture["r"]), "--negative", negative,
    ]
    proc = subprocess.run(
        cmd, text=True, capture_output=True,
        env=dict(os.environ, **PINNED_ENV),
    )
    if proc.returncode != 0:
        return {"rc": proc.returncode, "error": proc.stderr[-4000:], "command": cmd}
    out = json.loads(proc.stdout)
    out["command"] = cmd
    return out


def materialize_archive(repo: Path, rev: str, dest: Path) -> None:
    raw = subprocess.check_output(["git", "archive", rev], cwd=repo)
    with tarfile.open(fileobj=__import__("io").BytesIO(raw), mode="r:") as arc:
        arc.extractall(dest, filter="data")


def prepare_gate_tree(source_root: Path, dest: Path, provider: str) -> dict:
    """Copy the candidate tree and append the integration overlay to route."""
    shutil.copytree(source_root, dest, dirs_exist_ok=True)
    module_dest = dest / "scripts" / "s4_fseries_route_integration.py"
    shutil.copy2(Path(__file__).resolve(), module_dest)
    route_path = dest / "scripts" / "s3_b_full_route.py"
    with route_path.open("a") as fh:
        fh.write(
            "\n\n# S4 formal Fseries label integration overlay\n"
            "import s4_fseries_route_integration as _s4fi\n"
            f"_s4fi.install(globals(), {provider!r})\n"
        )
    return {
        "route_path": str(route_path),
        "route_sha256": file_sha(route_path),
        "integration_module_sha256": file_sha(module_dest),
        "provider": provider,
    }


def _parity_compare(ref: dict, got: dict, fixture: dict) -> dict:
    if ref.get("rc") != 0 or got.get("rc") != 0:
        return {"both_ran": False, "error": [ref.get("error"), got.get("error")]}
    keys = {k: ref["outputs"][k] == got["outputs"][k] for k in KEYS}
    state = got.get("provider_state") or {}
    return {
        "both_ran": True,
        "all_21_keys_equal": all(keys.values()),
        "key_equality": keys,
        "D_equal": ref["D_sha256"] == got["D_sha256"],
        "dD_equal": ref["dD_sha256"] == got["dD_sha256"],
        "K_equal": ref["K_sha256"] == got["K_sha256"],
        "B_extract_equal": ref["B_extract"] == got["B_extract"],
        "B_orthogonal": got.get("B_orthogonal") is True,
        "plane_witness": got.get("plane_witness") is True,
        "t_hat_expected": got.get("t_hat") == fixture["t"],
        "eq_ok": got.get("eq_ok") is True,
        "ok": got.get("ok") is True,
        "no_q_index": got.get("no_q_index") is True,
        "K_indep_equal": got.get("K_indep_equal") is True,
        "K_rank": got.get("K_rank"),
        "K_rows": got.get("K_rows"),
        "provider_calls": state.get("calls"),
        "provider_points": state.get("provider_points"),
        "provider_metadata": state.get("last_metadata"),
        "provider_full_box": bool(
            state.get("last_metadata", {}).get("full_box")
        ),
        "provider_points_full_box": bool(
            state.get("last_metadata", {}).get("points_covered") == fixture["r"] ** 2
        ),
        "provider_box_points": state.get("last_metadata", {}).get("box_points"),
        "provider_evaluated_points": state.get("last_metadata", {}).get(
            "evaluated_points"
        ),
        "provider_r2_traversed": state.get("last_metadata", {}).get("r2_traversed"),
        "provider_orbit_mode": state.get("last_metadata", {}).get("orbit_mode"),
        "provider_no_r2_fallback": bool(
            state.get("last_metadata", {}).get("no_r2_fallback")
        ),
        "provider_weights_source": state.get("last_metadata", {}).get("weights_source"),
        "provider_terms_formula": state.get("last_metadata", {}).get(
            "point_label_terms_formula"
        ),
        "provider_k4_recursion_table_used": state.get("last_metadata", {}).get(
            "k4_recursion_table_used"
        ),
    }


def run_integration(args):
    repo = Path(__file__).resolve().parents[1]
    temps = []
    if args.candidate_root:
        candidate_root = Path(args.candidate_root).resolve()
    else:
        tmp = tempfile.TemporaryDirectory(prefix="owf-s4-integration-cand-")
        temps.append(tmp)
        candidate_root = Path(tmp.name)
        materialize_archive(repo, args.candidate_rev, candidate_root)

    fixtures = FIXTURES
    if args.curves:
        fixtures = [f for f in fixtures if f["name"] in args.curves]

    rows = []
    for fixture in fixtures:
        ref = _run_worker(candidate_root, "reference", fixture, args.provider)
        got = _run_worker(candidate_root, "integrated", fixture, args.provider)
        checks = _parity_compare(ref, got, fixture)
        rows.append({
            "fixture": fixture,
            "reference": ref,
            "integrated": got,
            "checks": checks,
        })

    # Canonical blind scalar negatives (reference and integrated).
    canonical = next(
        (f for f in FIXTURES if f["name"] == "canonical_p19_r13"), FIXTURES[0]
    )
    negatives = {}
    for negative in ("nonisotropic", "mu"):
        ref_neg = _run_worker(candidate_root, "reference", canonical,
                              args.provider, negative=negative)
        got_neg = _run_worker(candidate_root, "integrated", canonical,
                              args.provider, negative=negative)
        negatives[negative] = {
            "reference_ok": ref_neg.get("ok"),
            "integrated_ok": got_neg.get("ok"),
            "reference_outputs": ref_neg.get("outputs"),
            "integrated_outputs": got_neg.get("outputs"),
            "outputs_equal": (
                ref_neg.get("outputs") == got_neg.get("outputs")
                if ref_neg.get("rc") == 0 and got_neg.get("rc") == 0 else False
            ),
            "pass": (
                ref_neg.get("rc") == 0 and got_neg.get("rc") == 0
                and ref_neg.get("ok") is False and got_neg.get("ok") is False
                and ref_neg.get("outputs") == got_neg.get("outputs")
            ),
        }

    # Exact 100x gate on a clean overlay tree (only if requested).
    gate_info = None
    if args.run_gate:
        gate_tree = Path(tempfile.mkdtemp(prefix="owf-s4-integration-gate-"))
        temps.append(_Cleanup(gate_tree))
        overlay = prepare_gate_tree(candidate_root, gate_tree, args.provider)
        gate_json = args.gate_write_json or str(
            repo / "reports" / "s4-fseries-route-integration-gate.json"
        )
        gate_cmd = [
            sys.executable, str(repo / "tooling" / "s3_100x_acceptance_gate.py"),
            "--baseline-rev", args.baseline_rev,
            "--candidate-rev", args.candidate_rev,
            "--candidate-root", str(gate_tree),
            "--wall-repeats", str(args.gate_wall_repeats),
            "--write-json", gate_json,
        ]
        proc = subprocess.run(
            gate_cmd, text=True, capture_output=True,
            env=dict(os.environ, **PINNED_ENV),
        )
        if proc.returncode != 0:
            gate_info = {
                "rc": proc.returncode,
                "error": proc.stderr[-4000:],
                "command": gate_cmd,
            }
        else:
            gate_data = json.loads(Path(gate_json).read_text())
            gate_info = {
                "rc": proc.returncode,
                "command": gate_cmd,
                "receipt": gate_json,
                "receipt_sha256": file_sha(Path(gate_json)),
                "overlay": overlay,
                "verdict": gate_data.get("verdict"),
                "checks": gate_data.get("checks"),
                "thresholds": gate_data.get("thresholds"),
                "fixture_ratios": {
                    name: row.get("ratios", {})
                    for name, row in gate_data.get("fixture_results", {}).items()
                },
                "fixture_f2": {
                    name: {
                        "baseline": row.get("baseline", {}).get("f2_counts", {}),
                        "candidate": row.get("candidate", {}).get("f2_counts", {}),
                    }
                    for name, row in gate_data.get("fixture_results", {}).items()
                },
                "source_sha256": gate_data.get("candidate", {}).get("source_sha256", {}),
            }

    require_no_fallback = args.provider.startswith("k4")

    def row_ok(row):
        checks = row["checks"]
        ok = (
            checks.get("both_ran")
            and checks.get("all_21_keys_equal")
            and checks.get("D_equal")
            and checks.get("dD_equal")
            and checks.get("K_equal")
            and checks.get("B_extract_equal")
            and checks.get("B_orthogonal")
            and checks.get("plane_witness")
            and checks.get("t_hat_expected")
            and checks.get("eq_ok")
            and checks.get("ok")
            and checks.get("no_q_index")
            and checks.get("K_indep_equal")
            and checks.get("provider_full_box")
            and checks.get("provider_points_full_box")
        )
        if require_no_fallback:
            ok = ok and checks.get("provider_no_r2_fallback") is True
        return bool(ok)

    all_rows = all(row_ok(r) for r in rows)
    out = {
        "gate": "s4-fseries-route-integration",
        "schema": "owf-s4-route-integration-v1",
        "created_utc_epoch": time.time(),
        "invocation": shlex.join([sys.executable, *sys.argv]),
        "candidate_revision": args.candidate_rev,
        "baseline_revision": args.baseline_rev,
        "provider": args.provider,
        "tool_versions": tool_versions(),
        "environment": dict(PINNED_ENV),
        "source_sha256": {
            "tooling/s4_fseries_route_integration.py": file_sha(Path(__file__).resolve()),
            "candidate/scripts/s3_b_full_route.py": file_sha(
                candidate_root / "scripts" / "s3_b_full_route.py"
            ),
            "candidate/prototypes/formal_fseries_full_box.py": (
                file_sha(candidate_root / "prototypes" / "formal_fseries_full_box.py")
                if (candidate_root / "prototypes" / "formal_fseries_full_box.py").is_file()
                else "absent"
            ),
            "candidate/prototypes/s4_k4_full_derivative_box.py": (
                file_sha(candidate_root / "prototypes" / "s4_k4_full_derivative_box.py")
                if (candidate_root / "prototypes" / "s4_k4_full_derivative_box.py").is_file()
                else "absent"
            ),
        },
        "provider_sources": {
            "route": str(candidate_root / "scripts" / "s3_b_full_route.py"),
            "full_box": str(candidate_root / "prototypes" / "formal_fseries_full_box.py"),
            "k4_full_box": str(
                candidate_root / "prototypes" / "s4_k4_full_derivative_box.py"
            ),
        },
        "rows": rows,
        "negatives": negatives,
        "all_parity_checks": all_rows,
        "negatives_pass": all(v["pass"] for v in negatives.values()),
        "no_r2_fallback_required": require_no_fallback,
        "provider_no_r2_fallback_all": all(
            r["checks"].get("provider_no_r2_fallback") is True for r in rows
        ),
        "gate": gate_info,
        "limits": [
            "finite curves only; no asymptotic/256-bit claim",
            "full-box 70f9cfa provider still traverses r^2 points; K4/terminal recursion is a later provider",
            "wall/F2 counts include only the current provider/route work; use the exact gate receipt for 100x verdict",
        ],
    }
    if args.write_json:
        Path(args.write_json).write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps(out, indent=2, sort_keys=True))
    for item in temps:
        if hasattr(item, "cleanup"):
            item.cleanup()
    return 0 if all_rows and out["negatives_pass"] else 1


class _Cleanup:
    def __init__(self, path):
        self.path = Path(path)

    def cleanup(self):
        shutil.rmtree(self.path, ignore_errors=True)


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--worker", action="store_true")
    parser.add_argument("--root")
    parser.add_argument("--mode", choices=("baseline", "reference", "integrated"))
    parser.add_argument("--provider", default="full-box")
    parser.add_argument("--p", type=int)
    parser.add_argument("--A", type=int)
    parser.add_argument("--B", type=int)
    parser.add_argument("--P", nargs=2, type=int)
    parser.add_argument("--Q", nargs=2, type=int)
    parser.add_argument("--r", type=int)
    parser.add_argument("--negative", default="none",
                        choices=("none", "nonisotropic", "mu"))
    parser.add_argument("--candidate-rev", default=PROVIDER_REV)
    parser.add_argument("--candidate-root")
    parser.add_argument("--baseline-rev", default=BASELINE_REV)
    parser.add_argument("--curves", nargs="*")
    parser.add_argument("--run-gate", action="store_true")
    parser.add_argument("--gate-wall-repeats", type=int, default=3)
    parser.add_argument("--gate-write-json")
    parser.add_argument("--write-json")
    args = parser.parse_args(argv)
    if args.worker:
        return _worker(args)
    return run_integration(args)


if __name__ == "__main__":
    raise SystemExit(main())
