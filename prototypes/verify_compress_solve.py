#!/usr/bin/env python3
"""Compare full solve_public against compressed D_L on p=19/r=13 and count calls."""
from __future__ import annotations
import hashlib, json, resource, sys, time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "prototypes"), str(ROOT / "artifacts/prime-field-formal-source")]
import geom_e2e_prototype as base
import geom_e2e_full_93 as full
import compress_solve_public as comp

P, A, B, P0, Q0, R = 19, 0, 2, (4, 3), (8, 1), 13
KEYS = (
    "zeros", "simple", "multi", "ratio_groups", "B_zero_ok", "norm_ok",
    "shift_ok", "ratio_cols", "t_hat", "eq_ok", "ok", "rank_To",
    "To_symmetric", "K_bad_pairs", "derivative_bad_pairs",
    "derivative_pairs_checked", "etale_psi3_squarefree", "etale_x_roots_Fp2",
    "etale_geometric_points", "etale_rational_points", "frame_y",
)


def counted(fn, **kwargs):
    counts = {k: 0 for k in ("mul", "add", "sub", "inv", "scale")}
    originals = {k: getattr(base.F2, k) for k in counts}
    wrappers = {}
    for k, original in originals.items():
        def wrapper(self, *args, _k=k, _orig=original):
            counts[_k] += 1
            return _orig(self, *args)
        wrappers[k] = wrapper
        setattr(base.F2, k, wrapper)
    try:
        t0 = time.perf_counter()
        result = fn(P, A, B, P0, Q0, R, **kwargs)
        wall = time.perf_counter() - t0
    finally:
        for k, original in originals.items():
            setattr(base.F2, k, original)
    return result, counts, wall


def main() -> int:
    # Warm imports outside timing so the comparison measures run paths, not
    # one-time NumPy import. Both functions still execute in-process.
    base.make_F2(P).one()
    base_res, base_counts, base_wall = counted(full.solve_public)
    comp_res, comp_counts, comp_wall = counted(comp.solve_compressed)
    equal = {k: base_res[k] == comp_res[k] for k in KEYS}
    assert all(equal.values()), {k: (base_res[k], comp_res[k]) for k, v in equal.items() if not v}
    neg = {}
    for name, kwargs in (
        ("negative_nonisotropic", {"negative_nonisotropic": True}),
        ("negative_mu", {"negative_mu": True}),
    ):
        b, bc, bw = counted(full.solve_public, **kwargs)
        c, cc, cw = counted(comp.solve_compressed, **kwargs)
        assert all(b[k] == c[k] for k in KEYS), name
        neg[name] = {
            "equal": True,
            "baseline_mul": bc["mul"], "compressed_mul": cc["mul"],
            "baseline_add": bc["add"], "compressed_add": cc["add"],
            "baseline_wall": bw, "compressed_wall": cw,
            "baseline_ok": b["ok"], "compressed_ok": c["ok"],
        }
    out = {
        "instance": {"p": P, "A": A, "B": B, "P": list(P0), "Q": list(Q0), "r": R, "t": 7},
        "seed": 20261218,
        "status": "Verified for finite p=19/r=13 equality; no 100x or asymptotic claim",
        "baseline_commit": "93d31dd",
        "keys_compared": list(KEYS),
        "equal": equal,
        "baseline": {"counts": base_counts, "wall_seconds": base_wall, "result": {k: base_res[k] for k in KEYS}},
        "compressed": {"counts": comp_counts, "wall_seconds": comp_wall, "result": {k: comp_res[k] for k in KEYS}},
        "mul_ratio": base_counts["mul"] / comp_counts["mul"],
        "add_ratio": base_counts["add"] / comp_counts["add"],
        "negative_checks": neg,
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "inputs_sha256": {
            str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in (
                ROOT / "prototypes/geom_e2e_full_93.py",
                ROOT / "prototypes/compress_solve_public.py",
                ROOT / "prototypes/geom_e2e_prototype.py",
            )
        },
    }
    out_path = ROOT / "reports/s2-tensor-compress-full.json"
    out_path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "equal": all(equal.values()),
        "baseline_mul": base_counts["mul"], "compressed_mul": comp_counts["mul"],
        "mul_ratio": out["mul_ratio"],
        "baseline_wall": base_wall, "compressed_wall": comp_wall,
        "negative_equal": all(v["equal"] for v in neg.values()),
        "peak_rss_kib": out["peak_rss_kib"],
    }, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
