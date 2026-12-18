"""Measured S2 ledger probe on one identical small instance.

Instance: p=19, E: y^2=x^3+2, P=(4,3) order r=13, Q=(8,1)=[7]P.
The upstream route is pinned check_formal.py (0b7fffa1); the candidate route
is Track 2 commit ee4fb1f.  This direct probe reports source-level loop counts,
primitive F2 operation counts, table dimensions, wall time and process RSS.
No asymptotic or 256-bit claim is made.
"""
from __future__ import annotations

import importlib.util
import json
import os
import resource
import subprocess
import sys
import tarfile
import tempfile
import time
from itertools import product
from math import isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CANDIDATE_COMMIT = "ee4fb1f"
INSTANCE = {"p": 19, "A": 0, "B": 2, "P": [4, 3], "Q": [8, 1], "r": 13, "t": 7}
W = (1, 1, 2)
NFORM = (2, 3, 5)
SHIFTS = (4, 1, -2)
CUTOFF = 20


def candidate_root(arg: str | None) -> tuple[Path, tempfile.TemporaryDirectory | None]:
    if arg:
        return Path(arg), None
    tmp = tempfile.TemporaryDirectory(prefix="s2-ee4fb1f-")
    data = subprocess.check_output(
        ["git", "-C", str(ROOT), "archive", CANDIDATE_COMMIT], stderr=subprocess.DEVNULL
    )
    import io
    with tarfile.open(fileobj=io.BytesIO(data)) as tf:
        tf.extractall(tmp.name)
    return Path(tmp.name), tmp


def instrument_upstream(tmpdir: Path):
    src = (ROOT / "artifacts" / "prime-field-formal-source" / "check_formal.py").read_text()
    src = src.replace(
        "import numpy as np\n",
        "import numpy as np\nfrom collections import defaultdict\nSTATS = defaultdict(int)\n",
    )
    replacements = [
        (
            "        for u in product(*ranges):\n            i=sum(w*x*x for x,w in zip(u,W))-mu[mask]\n            if i>limit:\n                continue",
            "        for u in product(*ranges):\n            STATS['direct_candidates'] += 1\n            i=sum(w*x*x for x,w in zip(u,W))-mu[mask]\n            if i>limit:\n                continue\n            STATS['direct_included'] += 1",
        ),
        (
            "            tab[key]=(tab.get(key,0)+raw(u,D)*pow(phase,q*D,p))%p",
            "            STATS['raw_eval'] += 1\n            STATS['phase_pow'] += 1\n            tab[key]=(tab.get(key,0)+raw(u,D)*pow(phase,q*D,p))%p",
        ),
        (
            "        def reduce_value(V):\n            # Solve",
            "        def reduce_value(V):\n            STATS['reduce_value'] += 1\n            STATS['reduce_outer_products'] += 4\n            # Solve",
        ),
        (
            "        for k in range(1,limit+1):\n            row=",
            "        for k in range(1,limit+1):\n            STATS['sqrt_orders'] += 1\n            row=",
        ),
        (
            "                for (l,h),v in X.items():\n                    if i+l==k:",
            "                for (l,h),v in X.items():\n                    STATS['sqrt_X_pairs'] += 1\n                    if i+l==k:",
        ),
        (
            "                    if i==0:\n                        subtract(h-top+j,termwise(U,Y)+termwise(Y,U))",
            "                    if i==0:\n                        STATS['sqrt_leading_pairs'] += 2\n                        subtract(h-top+j,termwise(U,Y)+termwise(Y,U))",
        ),
        (
            "            for c in masks:\n                a=tuple",
            "            for c in masks:\n                STATS[f'D{D}_mask_pairs'] += 1\n                a=tuple",
        ),
        (
            "                        M=termwise(U,V).reshape(2,-1) @ tensor.T % p",
            "                        STATS['build_termwise'] += 1\n                        STATS[f'D{D}_build_termwise'] += 1\n                        M=termwise(U,V).reshape(2,-1) @ tensor.T % p",
        ),
        (
            "            seen+=len(tab)\n            max_pow=max(D,max_pow)",
            "            STATS[f'D{D}_seen'] += len(tab)\n            STATS[f'D{D}_nonzero_mask'] += 1\n            seen+=len(tab)\n            max_pow=max(D,max_pow)",
        ),
    ]
    for old, new in replacements:
        if old not in src:
            raise RuntimeError(f"instrumentation anchor missing: {old[:60]!r}")
        src = src.replace(old, new, 1)
    path = tmpdir / "check_formal_cost.py"
    path.write_text(src)
    spec = importlib.util.spec_from_file_location("check_formal_cost", path)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


def labels_count(d: int, a: int = 3) -> int:
    return (d + 2) * (d + 1) // 2 if a == 3 else 0


def upstream_proven_matrix_counts() -> dict:
    # Exact multiply-add counts from the pinned source's dense loops.
    out = {}
    for d in (2, 4):
        g = labels_count(2 * d)          # grid size = labels(2d)
        b = labels_count(d)              # pairs per degree-d monomial
        pairs_sq = b * b
        data_mul = 3 * 3 * g * 6 * 6 + 3 * 3 * g * g * 6
        val_scale_mul = pairs_sq * d * g * g
        f_matmul_mul = pairs_sq * 2 * g**3
        inner_inv_mul = 2 * g**3 + 2 * g**2  # Gauss-Jordan row loop in inner_inverse
        out[str(d)] = {
            "grid_size": g, "b_D": b, "pairs_squared": pairs_sq,
            "data_mul_adds": data_mul,
            "value_scale_muls": val_scale_mul,
            "F_val_Ft_mul_adds": f_matmul_mul,
            "inner_inverse_mul_sub_calls": inner_inv_mul,
            "total_lift_mul_adds": data_mul + val_scale_mul + f_matmul_mul + inner_inv_mul,
        }
    return out


def run_upstream() -> dict:
    with tempfile.TemporaryDirectory(prefix="s2-upstream-") as td:
        mod = instrument_upstream(Path(td))
        t0 = time.perf_counter()
        # Suppress the printed baseline line; the stats are retained.
        import contextlib, io
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            mod.check((19, 0, 2, (4, 3), 13), W, 2, NFORM, SHIFTS, CUTOFF)
        wall = time.perf_counter() - t0
        stats = dict(mod.STATS)
        baseline_line = buf.getvalue().strip()
    return {
        "baseline_line": baseline_line,
        "wall_seconds": wall,
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "source_loop_counts": stats,
    }


def run_candidate(kroot: Path) -> dict:
    sys.path.insert(0, str(kroot / "artifacts" / "prime-field-formal-source"))
    sys.path.insert(0, str(kroot / "prototypes"))
    import geom_e2e_prototype as base
    import geom_e2e_full as full

    counts = {k: 0 for k in (
        "F2_add", "F2_sub", "F2_mul", "F2_inv", "F2_scale",
        "ec_add", "ec_mul", "find_E3_points", "compute_W", "norm_W", "frames",
    )}
    OrigF2 = base.F2

    class CF2(OrigF2):
        def add(self, a, b): counts["F2_add"] += 1; return super().add(a, b)
        def sub(self, a, b): counts["F2_sub"] += 1; return super().sub(a, b)
        def mul(self, a, b): counts["F2_mul"] += 1; return super().mul(a, b)
        def inv(self, a): counts["F2_inv"] += 1; return super().inv(a)
        def scale(self, a, b): counts["F2_scale"] += 1; return super().scale(a, b)

    base.F2 = CF2
    base.make_F2 = lambda p: CF2(
        p, next(x for x in range(2, p) if pow(x, (p - 1) // 2, p) == p - 1)
    )
    for name in ("find_E3_points", "compute_W", "norm_W"):
        orig = getattr(base, name)
        def wrapper(*args, _orig=orig, _name=name, **kwargs):
            counts[_name] += 1
            return _orig(*args, **kwargs)
        setattr(base, name, wrapper)
    orig_ec_add, orig_ec_mul = base.ec_add, base.ec_mul
    def ec_add_w(*args, **kwargs):
        counts["ec_add"] += 1
        return orig_ec_add(*args, **kwargs)
    def ec_mul_w(*args, **kwargs):
        counts["ec_mul"] += 1
        return orig_ec_mul(*args, **kwargs)
    base.ec_add, base.ec_mul = ec_add_w, ec_mul_w
    orig_frames = full.frames
    def frames_w(*args, **kwargs):
        counts["frames"] += 1
        return orig_frames(*args, **kwargs)
    full.frames = frames_w

    t0 = time.perf_counter()
    result = full.solve_public(19, 0, 2, (4, 3), (8, 1), 13)
    wall = time.perf_counter() - t0
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    r = 13
    # Exact source-loop subtotal inside the dominant D_L loop in solve_public:
    # 169 (h,j) pairs * 81 labels * 4 factors * (1 moment + 4 derivatives).
    r2 = r * r
    label_count = 81
    main_mul = r2 * label_count * 4 * (1 + 4)
    main_add = r2 * label_count * (1 + 4)
    ev_calls = r2 * 4 * 3 * 2  # 4 coordinate sets x 3 h_j, moments + derivatives
    ev_mul = ev_calls * 3
    ev_add = ev_calls * 2
    return {
        "commit": CANDIDATE_COMMIT,
        "result": result,
        "wall_seconds": wall,
        "peak_rss_kib": rss,
        "primitive_counts": counts,
        "main_D_L_subtotal": {
            "hj_pairs": r2, "labels": label_count, "factor_muls": main_mul,
            "moment_derivative_adds": main_add, "ev_calls": ev_calls,
            "ev_muls": ev_mul, "ev_adds": ev_add,
        },
        "residual_after_subtotals": {
            "F2_mul": counts["F2_mul"] - main_mul - ev_mul,
            "F2_add": counts["F2_add"] - main_add - ev_add,
        },
    }


def main():
    arg = sys.argv[1] if len(sys.argv) > 1 else None
    kroot, tmp = candidate_root(arg)
    try:
        out = {
            "status": "measured finite instance ledger; not asymptotic or 256-bit",
            "instance": INSTANCE,
            "parameters": {"W": list(W), "n": list(NFORM), "shifts": list(SHIFTS),
                           "cutoff": CUTOFF},
            "operation_model": "exact integer/F_p/F_p2 primitive calls; one call is the unit; hardware bit cost not reduced",
            "upstream": run_upstream(),
            "upstream_proven_matrix_counts": upstream_proven_matrix_counts(),
            "candidate": run_candidate(kroot),
            "unmeasured_terms": [
                "per-call machine bit cost and Python/C dispatch overhead",
                "exact per-table byte allocation (only process RSS observed)",
                "upstream numpy int64 overflow exposure cost is not operation-counted; at p=19 no overflow occurs",
                "candidate residual primitive calls outside the D_L loop are aggregated by the exact wrapper total minus proven source subtotals",
            ],
            "comparison": {
                "identical_curve_point_order_instance": True,
                "route_tasks_differ": "upstream validates formal tables; candidate runs end-to-end geometric recovery",
                "100x_claim": "absent/not proved; native operation models differ and bit costs are unmeasured",
                "asymptotic_claim": "none",
            },
        }
        print(json.dumps(out, indent=2, sort_keys=True))
    finally:
        if tmp is not None:
            tmp.cleanup()


if __name__ == "__main__":
    main()
