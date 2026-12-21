#!/usr/bin/env python3
"""Open-row telescoping certificate test (s4-open-row-telescoping).

Tests the advisor's no-division finite-ring difference certificate:

  F_x(y) = a_y (F_{x+1}(y) - F_x(y)) + b_y (F_{x+2}(y) - F_{x+1}(y))
           for 0 <= x < r-2,

where F_x(y) in F_p^405 is the actual four-factor 405-output contribution at
grid point (x,y).  If it held, summation would give

  sum_x F_x(y) = a_y(F_{r-2}-F_0) + b_y(F_{r-1}-F_1) + F_{r-2} + F_{r-1},

leaving four boundary sites per row.  The advisor's operation estimate is
19*405*r = 7695*r ring operations.

Exact results:
  * The certificate is inconsistent already at p19 row 0 on the actual frame
    (original (h,j) grid, both row orientations, and slot-order (s1,s3) grid);
    log2 equations are inconsistent: rank(A)=2 < rank([A|R])=3.
  * Boundary formula mismatches and exact 405 direct parity are counted on
    p19..p313; p15 uses a bounded 6-output probe plus row-0 consistency.
  * Synthetic valid sequence: four-boundary identity is exact.
  * Controls: interior unit impulse with zero boundaries fails; constant 2
    over Z/4 fails the recurrence despite passing mod 2.
  * Operation target: 7695*r < r^2 fails for every tested r <= 1087; at
    p15 r=16693, 7695*r=128,452,635 < r^2=278,656,249, leaving H<150,203,614,
    but 7695*r already exceeds the 108,676,212.51 100x threshold.

No 100x/256-bit/Lp claim.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
import resource
import sys
import time
from itertools import product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [
    str(ROOT / "prototypes"),
    str(ROOT / "scripts"),
    str(ROOT / "artifacts" / "prime-field-formal-source"),
    str(ROOT / "src"),
]

import s4_delta_optimized_circuit as opt

ADVISOR_SESSION = (
    "/home/majorplayer/.codex/sessions/2026/12/22/"
    "rollout-2026-12-22T04-14-28-01a2992b-1ac0-7633-ac88-ce35ecfe01eb.jsonl"
)
SPECS = []
for _c in product(range(3), repeat=4):
    SPECS.append((None, _c))
for _ds in range(4):
    for _c in product(range(3), repeat=4):
        SPECS.append((_ds, _c))
assert len(SPECS) == 405


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _out_label(k: int, slot_order: bool = False) -> str:
    if k < 81:
        t = k
        coords = (t // 27, (t // 9) % 3, (t // 3) % 3, t % 3)
        return ("slot_" if slot_order else "") + f"value{coords}"
    q = k - 81
    ds, t = divmod(q, 81)
    coords = (t // 27, (t // 9) % 3, (t // 3) % 3, t % 3)
    return ("slot_" if slot_order else "") + f"deriv_s{ds}{coords}"


def solve_recurrence(F: np.ndarray, p: int, slot_order: bool = False) -> dict:
    """Exact consistency of a*D0 + b*D1 = R for 2 unknowns over F_p."""
    r = F.shape[0]
    D0 = (F[1:r - 1] - F[0:r - 2]) % p
    D1 = (F[2:r] - F[1:r - 1]) % p
    R = F[0:r - 2] % p
    d0 = D0.reshape(-1)
    d1 = D1.reshape(-1)
    rhs = R.reshape(-1)
    n = len(rhs)
    nz = np.flatnonzero((d0 != 0) | (d1 != 0))
    if len(nz) == 0:
        bad = np.flatnonzero(rhs != 0)
        return {
            "consistent": bool(len(bad) == 0), "rank_A": 0,
            "rank_aug": 0 if len(bad) == 0 else 1,
            "a": 0, "b": 0,
            "first_bad": None if len(bad) == 0 else {
                "flat_index": int(bad[0]), "x": int(bad[0] // 405),
                "output_index": int(bad[0] % 405),
                "output_label": _out_label(int(bad[0] % 405), slot_order),
            },
            "equations": int(n),
        }
    i0 = int(nz[0])
    det = (int(d0[i0]) * d1 - int(d1[i0]) * d0) % p
    nz2 = np.flatnonzero(det != 0)
    if len(nz2) == 0:
        # rank(A)=1: R must lie in the span of the common column direction.
        u = d0 if d0[i0] != 0 else d1
        ui = int(u[i0])
        inv = pow(ui, -1, p)
        c = int(rhs[i0]) * inv % p
        lhs = c * u % p
        bad = np.flatnonzero(lhs != rhs)
        consistent = bool(len(bad) == 0)
        if d0[i0] != 0:
            a, b = c, 0
        else:
            a, b = 0, c
        return {
            "consistent": consistent, "rank_A": 1,
            "rank_aug": 1 if consistent else 2, "a": int(a), "b": int(b),
            "first_bad": None if consistent else {
                "flat_index": int(bad[0]), "x": int(bad[0] // 405),
                "output_index": int(bad[0] % 405),
                "output_label": _out_label(int(bad[0] % 405), slot_order),
            },
            "equations": int(n),
        }
    i1 = int(nz2[0])
    detv = int(det[i1])
    inv = pow(detv, -1, p)
    a = (int(rhs[i0]) * int(d1[i1]) - int(rhs[i1]) * int(d1[i0])) * inv % p
    b = (int(d0[i0]) * int(rhs[i1]) - int(d0[i1]) * int(rhs[i0])) * inv % p
    lhs = (a * d0 + b * d1) % p
    bad = np.flatnonzero(lhs != rhs)
    consistent = bool(len(bad) == 0)
    return {
        "consistent": consistent, "rank_A": 2,
        "rank_aug": 2 if consistent else 3,
        "a": int(a), "b": int(b), "pivot_indices": [i0, i1],
        "first_bad": None if consistent else {
            "flat_index": int(bad[0]), "x": int(bad[0] // 405),
            "output_index": int(bad[0] % 405),
            "output_label": _out_label(int(bad[0] % 405), slot_order),
        },
        "equations": int(n),
    }


def boundary_formula(F: np.ndarray, a: int, b: int, p: int) -> np.ndarray:
    r = F.shape[0]
    return (
        int(a) * (F[r - 2] - F[0])
        + int(b) * (F[r - 1] - F[1])
        + F[r - 2] + F[r - 1]
    ) % p


def _row_original(info: dict, y: int, vary: str = "h") -> np.ndarray:
    p, r = info["p"], info["r"]
    C, dC = info["C"], info["dC"]
    v, w = info["vmod"], info["wmod"]
    xs = np.arange(r, dtype=np.int64)
    if vary == "h":
        h_arr, j_arr = xs, np.full(r, y, dtype=np.int64)
    else:
        h_arr, j_arr = np.full(r, y, dtype=np.int64), xs
    V = np.empty((4, 3, r), dtype=np.int64)
    D = np.empty((4, 3, r), dtype=np.int64)
    for f in range(4):
        u = (h_arr * int(v[f]) + j_arr * int(w[f])) % r
        for c in range(3):
            V[f, c] = C[u, c] % p
            D[f, c] = dC[u, c] % p
    F = np.empty((r, 405), dtype=np.int64)
    for k, (ds, coords) in enumerate(SPECS):
        prod = np.ones(r, dtype=np.int64)
        for f in range(4):
            arr = D[f, coords[f]] if ds == f else V[f, coords[f]]
            prod = prod * arr % p
        F[:, k] = prod
    return F


def _row_slot(info: dict, y: int, basis: str = "s1s3") -> np.ndarray:
    p, r, t, n = info["p"], info["r"], info["t_norm"], info["n"]
    tabs = info["tabs"]
    inv_t = pow(int(t), -1, r)
    F = np.empty((r, 405), dtype=np.int64)
    for x in range(r):
        if basis == "s1s3":
            s1, s3 = x, y
            s0 = (s3 + t * s1) % r
            s2 = (s3 - n * s1) % r
        elif basis == "s0s3":
            s0, s3 = x, y
            s1 = ((s0 - s3) * inv_t) % r
            s2 = (s3 - n * s1) % r
        else:
            raise ValueError(basis)
        addrs = (s0, s1, s2, s3)
        for k, (ds, coords) in enumerate(SPECS):
            prod = 1
            for sl in range(4):
                comp = 3 + coords[sl] if ds == sl else coords[sl]
                prod = prod * int(tabs[sl][comp][addrs[sl]]) % p
            F[x, k] = prod
    return F


def _reference_direct_405(info: dict) -> np.ndarray:
    S_val, Sd = opt.direct_405(
        info["C"], info["dC"], info["vmod"], info["wmod"], info["r"], info["p"]
    )
    return np.concatenate(
        [np.asarray(S_val, dtype=np.int64).reshape(81)]
        + [np.asarray(x, dtype=np.int64).reshape(81) for x in Sd]
    ) % info["p"]


def run_original_orientation(curve: dict, vary: str = "h", collect_total: bool = True) -> dict:
    t0 = time.perf_counter()
    info = opt.curve_setup(curve)
    p, r = info["p"], info["r"]
    total = np.zeros(405, dtype=np.int64)
    inconsistent_rows = 0
    consistent_rows = 0
    first_inconsistent = None
    boundary_mismatch_rows = 0
    boundary_mismatch_outputs = 0
    row_results = []
    for y in range(r):
        F = _row_original(info, y, vary=vary)
        res = solve_recurrence(F, p, slot_order=False)
        direct_sum = F.sum(axis=0) % p
        bform = boundary_formula(F, res["a"], res["b"], p)
        mism = int(np.count_nonzero((bform - direct_sum) % p))
        if mism:
            boundary_mismatch_rows += 1
            boundary_mismatch_outputs += mism
        if res["consistent"]:
            consistent_rows += 1
        else:
            inconsistent_rows += 1
            if first_inconsistent is None:
                first_inconsistent = {
                    "row_y": int(y),
                    "rank_A": res["rank_A"],
                    "rank_aug": res["rank_aug"],
                    "a": res["a"],
                    "b": res["b"],
                    "first_bad": res["first_bad"],
                    "boundary_mismatch_outputs_on_row": mism,
                }
        if collect_total:
            total = (total + direct_sum) % p
        row_results.append({
            "y": y, "consistent": res["consistent"],
            "rank_A": res["rank_A"], "rank_aug": res["rank_aug"],
            "a": res["a"], "b": res["b"],
            "first_bad": res["first_bad"],
            "boundary_mismatches": mism,
        })
    parity = None
    if collect_total:
        ref = _reference_direct_405(info)
        parity = {
            "exact": bool(np.array_equal(total, ref)),
            "mismatches": int(np.count_nonzero((total - ref) % p)),
            "checked_outputs": 405,
        }
    return {
        "curve": curve["name"], "p": p, "r": r, "vary": vary,
        "consistent_rows": int(consistent_rows),
        "inconsistent_rows": int(inconsistent_rows),
        "total_rows": int(r),
        "first_inconsistent": first_inconsistent,
        "boundary_mismatch_rows": int(boundary_mismatch_rows),
        "boundary_mismatch_outputs": int(boundary_mismatch_outputs),
        "direct_405_parity": parity,
        "rows": row_results if r <= 73 else None,
        "wall_seconds": round(time.perf_counter() - t0, 3),
    }


def run_slot_orientation(curve: dict, basis: str = "s1s3") -> dict:
    t0 = time.perf_counter()
    info = opt.curve_setup(curve)
    p, r = info["p"], info["r"]
    inconsistent_rows = 0
    consistent_rows = 0
    first_inconsistent = None
    boundary_mismatch_outputs = 0
    for y in range(r):
        F = _row_slot(info, y, basis=basis)
        res = solve_recurrence(F, p, slot_order=True)
        direct_sum = F.sum(axis=0) % p
        bform = boundary_formula(F, res["a"], res["b"], p)
        mism = int(np.count_nonzero((bform - direct_sum) % p))
        boundary_mismatch_outputs += mism
        if res["consistent"]:
            consistent_rows += 1
        else:
            inconsistent_rows += 1
            if first_inconsistent is None:
                first_inconsistent = {
                    "row_y": int(y), "rank_A": res["rank_A"],
                    "rank_aug": res["rank_aug"], "a": res["a"], "b": res["b"],
                    "first_bad": res["first_bad"],
                }
    return {
        "curve": curve["name"], "p": p, "r": r, "basis": basis,
        "consistent_rows": int(consistent_rows),
        "inconsistent_rows": int(inconsistent_rows),
        "total_rows": int(r),
        "first_inconsistent": first_inconsistent,
        "boundary_mismatch_outputs": int(boundary_mismatch_outputs),
        "wall_seconds": round(time.perf_counter() - t0, 3),
    }


def open_row_telescoping_check(curve: dict, vary: str = "h", collect_total: bool = True) -> dict:
    """Public brine interface: recurrence consistency, boundary sums and 405 parity."""
    return run_original_orientation(curve, vary=vary, collect_total=collect_total)


def open_row_recurrence_check(F: np.ndarray, p: int) -> dict:
    """Public brine interface: solve/check a_y,b_y for one 405-vector row."""
    return solve_recurrence(F, p, slot_order=False)


def synthetic_controls() -> dict:
    # Valid synthetic sequence over F_p: check the exact four-boundary identity.
    p, r, a, b = 19, 13, 3, 5
    invb = pow(b, -1, p)
    F = np.zeros((r, 405), dtype=np.int64)
    F[0] = np.array([(i * i + 1) % p for i in range(405)], dtype=np.int64)
    F[1] = np.array([(3 * i + 2) % p for i in range(405)], dtype=np.int64)
    for x in range(r - 2):
        rhs = (F[x] - a * (F[x + 1] - F[x])) % p
        F[x + 2] = (F[x + 1] + invb * rhs) % p
    recurrence_ok = True
    for x in range(r - 2):
        if not np.array_equal(
            F[x] % p, (a * (F[x + 1] - F[x]) + b * (F[x + 2] - F[x + 1])) % p
        ):
            recurrence_ok = False
            break
    direct_sum = F.sum(axis=0) % p
    bform = boundary_formula(F, a, b, p)
    sol = solve_recurrence(F, p)
    valid = {
        "p": p, "r": r, "a": a, "b": b,
        "recurrence_exact": bool(recurrence_ok),
        "four_boundary_identity_exact": bool(np.array_equal(direct_sum, bform)),
        "solver_consistent": bool(sol["consistent"]),
        "solver_rank_A": sol["rank_A"],
        "solver_rank_aug": sol["rank_aug"],
    }
    # Negative control 1: interior unit impulse with zero boundaries.
    p2, r2 = 101, 13
    Imp = np.zeros((r2, 405), dtype=np.int64)
    Imp[5, 0] = 1
    imp_sol = solve_recurrence(Imp, p2)
    imp_boundary = boundary_formula(Imp, imp_sol["a"], imp_sol["b"], p2)
    imp_sum = Imp.sum(axis=0) % p2
    impulse = {
        "p": p2, "r": r2, "impulse_position": 5,
        "boundaries_zero": bool(np.all(Imp[[0, 1, r2 - 2, r2 - 1]] == 0)),
        "solver_consistent": bool(imp_sol["consistent"]),
        "rank_A": imp_sol["rank_A"], "rank_aug": imp_sol["rank_aug"],
        "first_bad": imp_sol["first_bad"],
        "boundary_formula_sum": int(imp_boundary[0]),
        "direct_sum": int(imp_sum[0]),
        "invalidated": bool(not imp_sol["consistent"] and imp_boundary[0] != imp_sum[0]),
    }
    # Negative control 2: constant 2 over Z/4; passes mod 2, fails mod 4.
    r4 = 13
    mod4_solutions = []
    for aa in range(4):
        for bb in range(4):
            ok = True
            for x in range(r4 - 2):
                if (2 - (aa * (2 - 2) + bb * (2 - 2))) % 4 != 0:
                    ok = False
                    break
            if ok:
                mod4_solutions.append((aa, bb))
    mod2_sol = []
    for aa in range(2):
        for bb in range(2):
            ok = True
            for x in range(r4 - 2):
                if (2 - (aa * (2 - 2) + bb * (2 - 2))) % 2 != 0:
                    ok = False
                    break
            if ok:
                mod2_sol.append((aa, bb))
    sum_mod4 = (2 * r4) % 4
    boundary_mod4 = (2 + 2) % 4  # differences vanish for constant 2
    z4 = {
        "r": r4,
        "constant": 2,
        "solutions_mod4": mod4_solutions,
        "consistent_mod4": bool(len(mod4_solutions) > 0),
        "solutions_mod2": mod2_sol,
        "consistent_mod2": bool(len(mod2_sol) > 0),
        "direct_sum_mod4": int(sum_mod4),
        "boundary_formula_mod4": int(boundary_mod4),
        "boundary_mismatch_mod4": bool(sum_mod4 != boundary_mod4),
        "control_pass": bool(
            len(mod4_solutions) == 0 and len(mod2_sol) > 0 and sum_mod4 != boundary_mod4
        ),
    }
    return {"valid_synthetic": valid, "interior_impulse": impulse,
            "constant_2_mod4": z4}


def cost_table() -> list[dict]:
    rows = []
    for curve in opt.CURVES:
        r = curve["r"]
        r2 = r * r
        cost = 19 * 405 * r
        row = {
            "name": curve["name"], "r": r, "r2": r2,
            "boundary_formula_ops_19_405_r": int(cost),
            "below_r2": bool(cost < r2),
            "H_max_for_r2": int(r2 - cost),
        }
        if r == 16693:
            direct81_total = 39 * r2 + 27540
            threshold_100x = direct81_total / 100.0
            row["direct81_total_6837dcc"] = int(direct81_total)
            row["threshold_100x"] = float(threshold_100x)
            row["cost_below_100x_threshold"] = bool(cost < threshold_100x)
            row["excess_over_100x_threshold"] = (
                round(cost - threshold_100x, 2) if cost > threshold_100x else 0.0
            )
            row["two_point_seven_six_one_pct_direct81"] = float(0.02761 * direct81_total)
            row["cost_below_2p761pct"] = bool(cost < 0.02761 * direct81_total)
            row["frac_of_r2"] = float(cost / r2)
        rows.append(row)
    return rows


def p15_bounded_parity() -> dict:
    info = opt.curve_setup(opt.CURVES[-1])
    p, r, n, t = info["p"], info["r"], info["n"], info["t_norm"]
    tabs = info["tabs"]
    D_variants = [(c3, ("slot3", c3)) for c3 in range(6)]
    dvals, _ = opt.direct_p15_multi_D(
        tabs, (0, 0, 0), D_variants, info["perm"], info["coeffs"], r, p, t, n
    )
    direct = [int(dvals[("slot3", c3)]) for c3 in range(6)]
    sums = [0] * 6
    X = np.arange(r, dtype=np.int64)[None, :]
    for y0 in range(0, r, 128):
        Y = np.arange(y0, min(r, y0 + 128), dtype=np.int64)[:, None]
        W = (X - (t + n) * Y) % r
        Z = (X - t * Y) % r
        base = tabs[0][0][X] * tabs[1][0][Y] % p
        base = base * tabs[2][0][W] % p
        for c3 in range(6):
            sums[c3] = (sums[c3] + int((base * tabs[3][c3][Z] % p).sum() % p)) % p
    return {
        "probe": "slot triple (0,0,0) x 6 slot3 variants",
        "direct": direct, "block": sums,
        "parity": [bool(a == b) for a, b in zip(sums, direct)],
        "all_exact": bool(sums == direct),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-json", default=str(ROOT / "reports" / "s4-open-row-telescoping.json"))
    ap.add_argument("--out-md", default=str(ROOT / "reports" / "s4-open-row-telescoping.md"))
    args = ap.parse_args()
    started = time.perf_counter()

    # Primary orientation: x=h, y=j on actual frames p19..p313.
    orig_rows = []
    for curve in opt.CURVES[:4]:
        t0 = time.perf_counter()
        res = run_original_orientation(curve, vary="h", collect_total=True)
        res["wall_seconds"] = round(time.perf_counter() - t0, 3)
        orig_rows.append(res)
        print("orig h", curve["name"], "inconsistent_rows", res["inconsistent_rows"],
              "first", res["first_inconsistent"], "parity", res["direct_405_parity"],
              "wall", res["wall_seconds"], flush=True)

    # Secondary orientations on p19..p67.
    orientations = []
    for curve in opt.CURVES[:3]:
        res_j = run_original_orientation(curve, vary="j", collect_total=False)
        res_slot = run_slot_orientation(curve, basis="s1s3")
        orientations.append(res_j)
        orientations.append(res_slot)
        print("orient", curve["name"], "vary j", res_j["inconsistent_rows"],
              "slot s1s3", res_slot["inconsistent_rows"], flush=True)

    # p15 row-0 consistency + bounded 6-output parity.
    info15 = opt.curve_setup(opt.CURVES[-1])
    F15 = _row_original(info15, 0, vary="h")
    t0 = time.perf_counter()
    sol15 = solve_recurrence(F15, info15["p"])
    p15_row0 = {
        "curve": "p15_p16477_r16693", "row_y": 0,
        "consistent": sol15["consistent"], "rank_A": sol15["rank_A"],
        "rank_aug": sol15["rank_aug"], "a": sol15["a"], "b": sol15["b"],
        "first_bad": sol15["first_bad"],
        "wall_seconds": round(time.perf_counter() - t0, 3),
    }
    p15_bounded = p15_bounded_parity()

    controls = synthetic_controls()
    costs = cost_table()
    wall = time.perf_counter() - started
    peak_rss = int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)

    p19 = orig_rows[0]
    p19_first = p19["first_inconsistent"]
    out = {
        "gate": "s4-open-row-telescoping",
        "status": "Refuted on actual p19 row 0 (exact rank certificate); independent replay pending",
        "certificate": {
            "equation": "F_x = a_y(F_{x+1}-F_x) + b_y(F_{x+2}-F_{x+1}) for 0<=x<r-2",
            "boundary_identity": "sum_x F_x = a_y(F_{r-2}-F_0)+b_y(F_{r-1}-F_1)+F_{r-2}+F_{r-1}",
            "F": "405-output four-factor contribution at grid (x,y) over F_p",
            "certificate_condition": "rank(A)=rank([A|R]) for A=[D0,D1], R=F_{0..r-3}",
        },
        "primary_orientation_results": orig_rows,
        "secondary_orientations": orientations,
        "p15_row0": p15_row0,
        "p15_bounded_parity": p15_bounded,
        "synthetic_controls": controls,
        "cost_table": costs,
        "verdict": {
            "certificate_refuted_at_p19": bool(not p19_first is None),
            "p19_first_inconsistent": p19_first,
            "all_primary_rows_inconsistent_p19_to_p313": bool(
                all(x["inconsistent_rows"] == x["total_rows"] for x in orig_rows)
            ),
            "direct_405_parity_exact_p19_to_p313": bool(
                all(x["direct_405_parity"]["exact"] for x in orig_rows)
            ),
            "p15_bounded_6_exact": bool(p15_bounded["all_exact"]),
            "boundary_identity_valid_on_synthetic": bool(
                controls["valid_synthetic"]["four_boundary_identity_exact"]
            ),
            "interior_impulse_control_pass": bool(
                controls["interior_impulse"]["invalidated"]
            ),
            "constant_2_mod4_control_pass": bool(
                controls["constant_2_mod4"]["control_pass"]
            ),
            "cost_below_r2_on_p15_only": bool(
                costs[-1]["below_r2"] and not any(x["below_r2"] for x in costs[:-1])
            ),
            "p15_7695r_below_100x_threshold": bool(
                costs[-1]["cost_below_100x_threshold"]
            ),
            "no_100x_claim": True,
            "reason": (
                "p19 row 0 has consistent-equation rank A=2 versus augmented rank 3, "
                "so no shared (a_y,b_y) exists even before other rows. The four-boundary "
                "identity itself is exact on synthetic recurrence sequences, but the "
                "actual frame rows do not satisfy the constant-coefficient recurrence. "
                "At p15 7695r=128,452,635<r^2=278,656,249, leaving H<150,203,614, "
                "but 7695r already exceeds the 108,676,212.51 100x threshold."
            ),
        },
        "advisor_preflight": {
            "session": "after-preaggregation-partition",
            "session_file": ADVISOR_SESSION,
            "session_sha256": _sha256(Path(ADVISOR_SESSION)) if Path(ADVISOR_SESSION).exists() else None,
        },
        "provider": {
            "module": "scripts/s4_open_row_telescoping.py",
            "callable": "open_row_telescoping_check(curve, vary='h', collect_total=True)",
            "recurrence_callable": "open_row_recurrence_check(F,p)",
            "note": "returns per-row a_y,b_y, rank A/Aug, first inconsistent equation, boundary mismatches and 405 parity; no division used",
        },
        "command": (
            "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 "
            "LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python "
            "scripts/s4_open_row_telescoping.py"
        ),
        "tool_versions": {"python": platform.python_version(), "numpy": np.__version__},
        "peak_rss_kib": peak_rss,
        "wall_seconds": round(wall, 3),
    }
    out["script_sha256"] = _sha256(Path(__file__))
    Path(args.out_json).write_text(json.dumps(out, indent=2) + "\n")

    md = ["# s4-open-row-telescoping", "",
          f"Status: **{out['status']}**", "",
          "## Primary actual-frame rows (x=h, y=j)", "",
          "| curve | p/r | rows inconsistent | first row | rank A | rank [A|R] | first bad (x, output) | direct 405 parity |",
          "|---|---:|---:|---:|---:|---:|---|---|"]
    for x in orig_rows:
        fi = x["first_inconsistent"] or {}
        fb = fi.get("first_bad") or {}
        par = x["direct_405_parity"]
        md.append(
            f"| {x['curve']} | {x['p']}/{x['r']} | {x['inconsistent_rows']}/{x['total_rows']} | "
            f"{fi.get('row_y')} | {fi.get('rank_A')} | {fi.get('rank_aug')} | "
            f"x={fb.get('x')}, {fb.get('output_label')} | "
            f"{par['exact']} |"
        )
    md += ["", "## Secondary orientations (p19..p67)", "",
           "| curve | orientation | rows inconsistent | first row | first bad |",
           "|---|---|---:|---:|---|"]
    for x in orientations:
        fi = x["first_inconsistent"] or {}
        fb = fi.get("first_bad") or {}
        ori = f"orig vary {x['vary']}" if "vary" in x else f"slot {x['basis']}"
        md.append(
            f"| {x['curve']} | {ori} | {x['inconsistent_rows']}/{x['total_rows']} | "
            f"{fi.get('row_y')} | x={fb.get('x')}, {fb.get('output_label')} |"
        )
    md += ["", "## Boundary identity / controls", "",
           f"- Synthetic valid recurrence (p=19,r=13,a=3,b=5): recurrence exact=`{controls['valid_synthetic']['recurrence_exact']}`, "
           f"four-boundary identity exact=`{controls['valid_synthetic']['four_boundary_identity_exact']}`.",
           f"- Interior unit impulse (p=101,r=13,x=5): consistent=`{controls['interior_impulse']['solver_consistent']}`, "
           f"rank A/Aug={controls['interior_impulse']['rank_A']}/{controls['interior_impulse']['rank_aug']}, "
           f"boundary/direct={controls['interior_impulse']['boundary_formula_sum']}/{controls['interior_impulse']['direct_sum']}.",
           f"- Constant 2 over Z/4: mod4 solutions={controls['constant_2_mod4']['solutions_mod4']}, "
           f"mod2 solutions={controls['constant_2_mod4']['solutions_mod2']}, "
           f"sum/boundary mod4={controls['constant_2_mod4']['direct_sum_mod4']}/{controls['constant_2_mod4']['boundary_formula_mod4']}.",
           f"- p15 row-0 consistency: `{p15_row0['consistent']}` (rank A/Aug={p15_row0['rank_A']}/{p15_row0['rank_aug']}).",
           f"- p15 bounded 6/6 probe exact=`{p15_bounded['all_exact']}`.",
           "", "## Cost", "",
           "| curve | r | 7695r | r^2 | 7695r<r^2 | H_max |",
           "|---|---:|---:|---:|---|---:|"]
    for c in costs:
        md.append(f"| {c['name']} | {c['r']} | {c['boundary_formula_ops_19_405_r']:,} | {c['r2']:,} | {c['below_r2']} | {c['H_max_for_r2']:,} |")
    md += ["", "## Verdict", "",
           f"- **Refuted at p19 row 0**: rank(A)=2, rank([A|R])=3; first bad equation x=0, output `{(p19_first or {}).get('first_bad', {}).get('output_label')}`. No shared a_y,b_y over F_p satisfies the recurrence.",
           "- All primary rows p19..p313 are inconsistent, while direct 405 parity of the F construction is exact; p15 bounded 6/6 probe is exact.",
           "- The four-boundary identity is exact for synthetic sequences satisfying the recurrence, but actual rows do not satisfy it.",
           "- p15 cost 7695r=128,452,635<r^2=278,656,249 (H<150,203,614), but 7695r exceeds the 108,676,212.51 100x threshold by 19,776,422.49. No 100x claim.",
           "- p15 7695r=128,452,635 is below 2.761% of Direct81 (300,055,022.74), but the 100x threshold 108,676,212.51 is stricter and already missed.",
           "- Provider: `open_row_telescoping_check(curve,vary='h',collect_total=True)` / `open_row_recurrence_check(F,p)`.",
           "", f"Advisor preflight: `after-preaggregation-partition` (`{ADVISOR_SESSION}`).",
           "", f"Peak RSS: {peak_rss} KiB; wall: {wall:.3f}s.", ""]
    Path(args.out_md).write_text("\n".join(md).rstrip("\n") + "\n")


if __name__ == "__main__":
    main()
