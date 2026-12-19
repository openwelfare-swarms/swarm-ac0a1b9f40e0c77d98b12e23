#!/usr/bin/env python3
"""Same-task canonical adapter count for integrated scalable-B full route."""
import json, resource, sys, time
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "prototypes"), str(ROOT / "artifacts" / "prime-field-formal-source"), str(ROOT / "scripts")]
import geom_e2e_prototype as base
import geom_e2e_full as full
import deep_compress_probe as deep
import s3_b_full_route as route

P, A, B, P0, Q0, R = 19, 0, 2, (4, 3), (8, 1), 13
KEYS = deep.KEYS

def counted(fn, *args, **kw):
    c = {k: 0 for k in ("mul", "add", "sub", "inv", "scale")}
    orig = {k: getattr(base.F2, k) for k in c}
    for k, o in orig.items():
        def w(self, *a, _k=k, _o=o):
            c[_k] += 1
            return _o(self, *a)
        setattr(base.F2, k, w)
    t = time.perf_counter(); res = fn(*args, **kw); wall = time.perf_counter() - t
    for k, o in orig.items(): setattr(base.F2, k, o)
    return res, c, wall

b, bc, bw = counted(full.solve_public, P, A, B, P0, Q0, R)
r, rc, rw = counted(route._scalable_route, P, A, B, P0, Q0, R)
deep_ref = deep.solve_deep(P, A, B, P0, Q0, R)
assert all(b[k] == r[k] for k in route.KEYS) and r["eq_ok"] and r["ok"] and r["t_hat"] == 7
assert r["_D"] == deep_ref["_D"] and r["_dD"] == deep_ref["_dD"] and r["_K"] == deep_ref["_K"]
assert r["point_table_q_index"] is None
out = {
  "gate": "s3-b-full-route-account",
  "instance": {"p": P, "A": A, "B": B, "P": list(P0), "Q": list(Q0), "r": R, "t": 7},
  "all_21_equal": True,
  "D_dD_exact_vs_deep": r["_D"] == deep_ref["_D"] and r["_dD"] == deep_ref["_dD"],
  "K_exact_vs_deep": r["_K"] == deep_ref["_K"],
  "no_q_index": True,
  "baseline_f2": bc, "baseline_f2_total": sum(bc.values()), "baseline_wall_seconds": bw,
  "route_f2": rc, "route_f2_total": sum(rc.values()), "route_wall_seconds": rw,
  "f2_ratio": sum(bc.values()) / sum(rc.values()),
  "wall_ratio": bw / rw,
  "mul_ratio": bc["mul"] / rc["mul"], "add_ratio": bc["add"] / rc["add"],
  "sub_ratio": bc["sub"] / rc["sub"], "inv_ratio": bc["inv"] / rc["inv"],
  "scale_ratio": bc["scale"] / rc["scale"],
  "route_helper_counts": {"K_rows": r["K_rows_built"], "K_rank": r["K_rank_flint"],
                          "point_table_ec_add_calls": r["point_table_ec_add_calls"]},
  "operation_model": "one exact F2 adapter call (mul/add/sub/inv/scale) per primary unit; same process, same inputs, single thread; wall includes Python/NumPy/FLINT",
  "limits": ["finite canonical p=19/r=13 only", "no 100x/asymptotic/256-bit claim",
             "public O(r) P table retained", "3 label sums and K coherence remain Theta(r^2) F2/coordinate work"],
  "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
}
print(json.dumps(out, indent=2, sort_keys=True))
