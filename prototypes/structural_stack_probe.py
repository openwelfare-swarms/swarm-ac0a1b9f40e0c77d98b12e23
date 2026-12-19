#!/usr/bin/env python3
"""Structural stack ledger: main ee65077d + structural route + runtime probe."""
from __future__ import annotations
import hashlib, json, resource, sys, time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "prototypes"), str(ROOT / "artifacts/prime-field-formal-source")]
import geom_e2e_prototype as base
import deep_compress_probe as deep
import structural_probe as structural

P, A, B, P0, Q0, R = 19, 0, 2, (4, 3), (8, 1), 13


def counted(fn, *args, **kwargs):
    counts = {k: 0 for k in ("mul", "add", "sub", "inv", "scale")}
    originals = {k: getattr(base.F2, k) for k in counts}
    for k, original in originals.items():
        def wrap(self, *a, _k=k, _o=original):
            counts[_k] += 1
            return _o(self, *a)
        setattr(base.F2, k, wrap)
    t0 = time.perf_counter(); result = fn(*args, **kwargs); wall = time.perf_counter() - t0
    for k, o in originals.items(): setattr(base.F2, k, o)
    return result, counts, wall


def main() -> int:
    # Structural route and deep reference on the canonical instance.
    args = (P, A, B, P0, Q0, R)
    deep_res, deep_counts, deep_wall = counted(deep.solve_deep, *args)
    struct_res, struct_counts, struct_wall = counted(structural.solve_structural, *args)
    min_res, min_counts, min_wall = counted(structural.minimal_plane_lattice_route, *args)
    assert deep_res["ok"] and struct_res["ok"] and min_res["eq_ok"]
    keys = deep.KEYS
    equal_21 = all(deep_res[k] == struct_res[k] for k in keys)
    assert equal_21
    assert struct_res["_D"] == deep_res["_D"] and struct_res["_dD"] == deep_res["_dD"] and struct_res["_K"] == deep_res["_K"]
    out = {
        "gate": "s3-structural-stack",
        "canonical_instance": {"p": P, "A": A, "B": B, "P": list(P0), "Q": list(Q0), "r": R, "t": 7},
        "seed": 7,
        "status": "Verified exact stacked structural finite route on canonical p=19/r=13; no 100x/256-bit claim",
        "components": {
            "deep_compress_probe": {"counts": deep_counts, "wall_seconds": deep_wall},
            "structural_route": {"counts": struct_counts, "wall_seconds": struct_wall},
            "minimal_no_K_no_DL_route": {"counts": min_counts, "wall_seconds": min_wall,
                                         "result": min_res},
        },
        "equality": {
            "all_21_keys_equal": equal_21,
            "D_dD_K_exact_equal_structural_vs_deep": (
                struct_res["_D"] == deep_res["_D"]
                and struct_res["_dD"] == deep_res["_dD"]
                and struct_res["_K"] == deep_res["_K"]
            ),
            "zeros": struct_res["zeros"], "simple": struct_res["simple"],
            "multi": struct_res["multi"], "ratio_groups": struct_res["ratio_groups"],
            "rank_To": struct_res["rank_To"], "K_bad_pairs": struct_res["K_bad_pairs"],
            "derivative_bad_pairs": struct_res["derivative_bad_pairs"],
            "t_hat": struct_res["t_hat"], "eq_ok": struct_res["eq_ok"], "ok": struct_res["ok"],
        },
        "ratios": {
            "structural_over_deep_all_five": sum(deep_counts.values()) / sum(struct_counts.values()),
            "structural_over_deep_mul": deep_counts["mul"] / struct_counts["mul"],
            "minimal_over_deep_all_five": sum(deep_counts.values()) / sum(min_counts.values()),
            "minimal_over_baseline_all_five": 440167 / sum(min_counts.values()),
            "structural_over_baseline_all_five": 440167 / sum(struct_counts.values()),
            "wall_struct_over_deep": deep_wall / struct_wall,
        },
        "runtimes": {
            "runtime_probe_script": "scripts/s3_runtime_architecture.py",
            "runtime_report": "reports/s3_runtime_architecture.json",
            "runtime_status": "Verified exact equality; p50 ~9.18x in committed run, host-dependent, no consistent >=10x whole-route claim",
        },
        "limits": [
            "finite canonical p=19/r=13 only; no asymptotic/256-bit claim",
            "plane_lattice_basis uses bounded exact norm-r search and a point-table scan that exposes q_index=7 on this small instance",
            "F2 counts are adapter-boundary counts; Python/FLINT/NumPy dispatch and machine bits are separate/unmeasured",
            "runtime vectorization is small-p int64 guarded and host-dependent",
        ],
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "input_sha256": {
            "prototypes/structural_probe.py": hashlib.sha256((ROOT / "prototypes/structural_probe.py").read_bytes()).hexdigest(),
            "prototypes/deep_compress_probe.py": hashlib.sha256((ROOT / "prototypes/deep_compress_probe.py").read_bytes()).hexdigest(),
            "scripts/s3_runtime_architecture.py": hashlib.sha256((ROOT / "scripts/s3_runtime_architecture.py").read_bytes()).hexdigest(),
        },
        "reproduce": "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python prototypes/structural_stack_probe.py",
    }
    assert out["equality"]["D_dD_K_exact_equal_structural_vs_deep"]
    path = ROOT / "reports/s3-structural-stack.json"
    path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps({k: out[k] for k in ("status", "equality", "ratios", "peak_rss_kib")}, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
