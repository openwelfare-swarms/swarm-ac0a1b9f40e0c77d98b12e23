#!/usr/bin/env python3
"""One homogeneous total-work ledger for the integrated exact stack on p=19/r=13."""
from __future__ import annotations
import hashlib, json, resource, sys, time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "prototypes"), str(ROOT / "artifacts/prime-field-formal-source")]
import geom_e2e_prototype as base
import geom_e2e_full_93 as full93
import integrated_stack as integ

KEYS = (
    "zeros", "simple", "multi", "ratio_groups", "B_zero_ok", "norm_ok",
    "shift_ok", "ratio_cols", "t_hat", "eq_ok", "ok", "rank_To",
    "To_symmetric", "K_bad_pairs", "derivative_bad_pairs",
    "derivative_pairs_checked", "etale_psi3_squarefree", "etale_x_roots_Fp2",
    "etale_geometric_points", "etale_rational_points", "frame_y",
)


def counted(fn, *args, **kwargs):
    counts = {k: 0 for k in ("mul", "add", "sub", "inv", "scale")}
    originals = {k: getattr(base.F2, k) for k in counts}
    for k, original in originals.items():
        def wrap(self, *a, _k=k, _o=original):
            counts[_k] += 1
            return _o(self, *a)
        setattr(base.F2, k, wrap)
    t0 = time.perf_counter()
    result = fn(*args, **kwargs)
    wall = time.perf_counter() - t0
    for k, o in originals.items():
        setattr(base.F2, k, o)
    return result, counts, wall


def main() -> int:
    # Warm module imports outside the timed/counted sections.
    base.make_F2(19).one()
    args = (19, 0, 2, (4, 3), (8, 1), 13)
    base_res, base_counts, base_wall = counted(full93.solve_public, *args)
    int_res, int_counts, int_wall = counted(integ.solve_integrated, *args)
    equal = {k: base_res[k] == int_res[k] for k in KEYS}
    assert all(equal.values()), {k: (base_res[k], int_res[k]) for k, v in equal.items() if not v}
    # Negative mutations must preserve equality of failure signatures.
    neg = {}
    for name, kw in (("nonisotropic", {"negative_nonisotropic": True}), ("corrupted_mu", {"negative_mu": True})):
        a = full93.solve_public(*args, **kw)
        b = integ.solve_integrated(*args, **kw)
        eq = all(a[k] == b[k] for k in KEYS)
        assert eq, name
        neg[name] = {"equal": eq, "baseline_ok": a["ok"], "integrated_ok": b["ok"]}
    out = {
        "gate": "S2 integrated stack",
        "canonical_instance": {
            "p": 19, "E": "y^2=x^3+2", "A": 0, "B": 2,
            "P": [4, 3], "Q": [8, 1], "r": 13, "t": 7,
            "W": [1, 1, 2], "n": [2, 3, 5], "shifts": [4, 1, -2], "cutoff": 20,
        },
        "status": "Verified finite canonical instance; no 256-bit/asymptotic claim",
        "baseline": {"commit": "93d31dd", "counts": base_counts, "wall_seconds": base_wall, "result": {k: base_res[k] for k in KEYS}},
        "integrated": {"stages": ["pair_prefix_D_L", "FLINT_K_RREF", "algebraic_E3", "sign_orbit_D_L"], "counts": int_counts, "wall_seconds": int_wall, "result": {k: int_res[k] for k in KEYS}},
        "equality": equal,
        "negative_checks": neg,
        "ratios": {
            "mul_baseline_over_integrated": base_counts["mul"] / int_counts["mul"],
            "add_baseline_over_integrated": base_counts["add"] / int_counts["add"],
            "sub_baseline_over_integrated": base_counts["sub"] / int_counts["sub"],
            "inv_baseline_over_integrated": base_counts["inv"] / int_counts["inv"],
            "scale_baseline_over_integrated": base_counts["scale"] / int_counts["scale"],
            "wall_baseline_over_integrated": base_wall / int_wall,
        },
        "counted_primitives": "one exact F2 adapter call is one unit (add/sub/mul/inv/scale); Fp/Python/FLINT/NumPy internal work and machine bits are separate/unmeasured below the F2 boundary",
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "seed": 20261218,
        "inputs_sha256": {
            "prototypes/integrated_stack.py": hashlib.sha256((ROOT/"prototypes/integrated_stack.py").read_bytes()).hexdigest(),
            "prototypes/geom_e2e_full_93.py": hashlib.sha256((ROOT/"prototypes/geom_e2e_full_93.py").read_bytes()).hexdigest(),
        },
    }
    path = ROOT / "reports/s2-integrated-stack.json"
    path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "equality": all(equal.values()),
        "base_mul": base_counts["mul"], "int_mul": int_counts["mul"],
        "base_add": base_counts["add"], "int_add": int_counts["add"],
        "mul_ratio": out["ratios"]["mul_baseline_over_integrated"],
        "add_ratio": out["ratios"]["add_baseline_over_integrated"],
        "base_wall": base_wall, "int_wall": int_wall,
        "negative_equal": all(v["equal"] for v in neg.values()),
    }, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
