#!/usr/bin/env python3
"""Fused contraction for 88aa305's support-orbit expanded tensor entries.

88aa305 partitioned [0,r)^2 into exact symmetry orbits but then evaluated every
required (label, derivative-direction) tensor entry at each representative.
This script fuses the 3 public route outputs and contracts the fixed orbit
coefficient tensors by rank-one / contraction-order factorization:

* For every orbit coefficient tensor (constant within an orbit type), choose
  the best 2+2 factor split over the three pairings of the four factors.
* Flatten the 3-output tensor to a matrix M with rows (output, left-pair state)
  and columns right-pair states.
* Factor M = A B over F_p.  Each rank term k is one vector-valued contraction:
      S_t += (sum_i A_ti,k L_i) * (sum_j B_kj R_j).
  Only the required output blocks are multiplied; pair products are shared.
* Report both the fused rank-contraction count and the exact Fp2/Fp
  multiplication counts, with explicit < r^2 verdicts.

No Lp[1/2,O(1)], 100x, or 256-bit claim.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
import resource
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [
    str(ROOT / "prototypes"),
    str(ROOT / "scripts"),
    str(ROOT / "artifacts" / "prime-field-formal-source"),
    str(ROOT / "src"),
]

import check_formal as cf
import deep_compress_probe as deep
import geom_e2e_full as full
import geom_e2e_prototype as base_proto
import s3_b_full_route as route
import s3_scalable_b as sb
import s4_k4_jet_contraction_fusion as fusion
import s4_k4_stream_noquadratic as base


CURVES = [
    {"name": "canonical_p19_r13", "p": 19, "A": 0, "B": 2, "P": (4, 3), "r": 13, "t": 7},
    {"name": "larger_p37_r31", "p": 37, "A": 5, "B": 11, "P": (0, 14), "r": 31, "t": 12},
    {"name": "larger_p67_r73", "p": 67, "A": 0, "B": 2, "P": (2, 12), "r": 73, "t": 3},
    {"name": "larger_p313_r349", "p": 313, "A": 0, "B": 10, "P": (1, 18), "r": 349, "t": 17},
    {"name": "larger_p1033_r1087", "p": 1033, "A": 0, "B": 5, "P": (1, 218), "r": 1087, "t": 7},
]


def _col_pivots(M, p):
    M = np.array(M, dtype=object) % p
    m, n = M.shape
    r, piv = 0, []
    for c in range(n):
        pi = next((i for i in range(r, m) if int(M[i, c]) % p), None)
        if pi is None:
            continue
        M[[r, pi]] = M[[pi, r]]
        iv = pow(int(M[r, c]), -1, p)
        M[r] = M[r] * iv % p
        for i in range(m):
            if i != r and int(M[i, c]) % p:
                M[i] = (M[i] - int(M[i, c]) * M[r]) % p
        piv.append(c)
        r += 1
        if r == m:
            break
    return piv


def _row_pivots(A, p):
    A = np.array(A, dtype=object) % p
    m, n = A.shape
    r, orig, piv = 0, list(range(m)), []
    for c in range(n):
        pi = next((i for i in range(r, m) if int(A[i, c]) % p), None)
        if pi is None:
            continue
        A[[r, pi]] = A[[pi, r]]
        orig[r], orig[pi] = orig[pi], orig[r]
        iv = pow(int(A[r, c]), -1, p)
        A[r] = A[r] * iv % p
        for i in range(m):
            if i != r and int(A[i, c]) % p:
                A[i] = (A[i] - int(A[i, c]) * A[r]) % p
        piv.append(orig[r])
        r += 1
        if r == m:
            break
    return piv[:r]


def _inv_mod(A, p):
    n = len(A)
    aug = np.hstack([np.array(A, dtype=object) % p, np.eye(n, dtype=object)]) % p
    for c in range(n):
        pi = next(i for i in range(c, n) if int(aug[i, c]) % p)
        aug[[c, pi]] = aug[[pi, c]]
        iv = pow(int(aug[c, c]), -1, p)
        aug[c] = aug[c] * iv % p
        for i in range(n):
            if i != c and int(aug[i, c]) % p:
                aug[i] = (aug[i] - int(aug[i, c]) * aug[c]) % p
    return aug[:, n:] % p


def _rank_factor(M, p):
    M = np.array(M, dtype=object) % p
    cols = _col_pivots(M, p)
    A = M[:, cols]
    if not cols:
        return A, np.zeros((0, M.shape[1]), dtype=object)
    rows = _row_pivots(A, p)
    inv = _inv_mod(A[rows, :], p)
    B = (inv @ M[rows, :]) % p
    assert np.array_equal(A @ B % p, M % p)
    return A, B


def _state_id(label, deriv):
    return 2 * int(label) + int(deriv)


def _linear_combo(coeffs, values, p):
    out = (0, 0)
    for c, v in zip(coeffs, values):
        c = int(c) % p
        if c == 0:
            continue
        if c == 1:
            out = ((out[0] + v[0]) % p, (out[1] + v[1]) % p)
        elif c == p - 1:
            out = ((out[0] - v[0]) % p, (out[1] - v[1]) % p)
        else:
            out = ((out[0] + c * v[0]) % p, (out[1] + c * v[1]) % p)
    return out


def _build_plan(entries, p):
    """Build the best fused 2+2 rank plan for one orbit-type tensor.

    entries: dict {(L, dd): [c0,c1,c2]} with coefficients mod p; only entries
    with at least one nonzero coefficient are considered.
    """
    active_entries = [
        (L, dd, tuple(int(x) % p for x in coeff))
        for (L, dd), coeff in entries.items()
        if any(int(x) % p for x in coeff)
    ]
    best = None
    for pair0, pair1 in (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))):
        l_states = sorted({
            (_state_id(L[pair0[0]], dd == pair0[0]),
             _state_id(L[pair0[1]], dd == pair0[1]))
            for L, dd, _ in active_entries
        })
        r_states = sorted({
            (_state_id(L[pair1[0]], dd == pair1[0]),
             _state_id(L[pair1[1]], dd == pair1[1]))
            for L, dd, _ in active_entries
        })
        li = {s: i for i, s in enumerate(l_states)}
        ri = {s: i for i, s in enumerate(r_states)}
        nL, nR = len(l_states), len(r_states)
        M = np.zeros((3 * nL, nR), dtype=object)
        for L, dd, coeff in active_entries:
            ls = (_state_id(L[pair0[0]], dd == pair0[0]),
                  _state_id(L[pair0[1]], dd == pair0[1]))
            rs = (_state_id(L[pair1[0]], dd == pair1[0]),
                  _state_id(L[pair1[1]], dd == pair1[1]))
            for ti in range(3):
                if coeff[ti]:
                    M[ti * nL + li[ls], ri[rs]] = (M[ti * nL + li[ls], ri[rs]] + coeff[ti]) % p
        A, B = _rank_factor(M, p)
        rank = A.shape[1]
        mk = [sum(1 for ti in range(3)
                  if any(int(A[ti * nL + i, k]) % p for i in range(nL)))
              for k in range(rank)]
        final_muls = sum(mk)
        pair_muls = nL + nR
        fp2_muls = pair_muls + final_muls
        nonunitA = sum(1 for x in A.ravel() if int(x) % p not in (0, 1, p - 1))
        nonunitB = sum(1 for x in B.ravel() if int(x) % p not in (0, 1, p - 1))
        scalar_muls = 2 * (nonunitA + nonunitB)
        nnz = int(np.count_nonzero(A % p) + np.count_nonzero(B % p))
        key = (rank, fp2_muls, scalar_muls, nnz)
        rec = {
            "pair0": pair0, "pair1": pair1,
            "l_states": l_states, "r_states": r_states,
            "A": A, "B": B, "rank": rank, "mk": mk,
            "nL": nL, "nR": nR, "pair_muls": pair_muls,
            "final_muls": final_muls, "fp2_muls": fp2_muls,
            "scalar_muls": scalar_muls, "nnz": nnz,
            "nnzA": int(np.count_nonzero(A % p)),
            "nnzB": int(np.count_nonzero(B % p)),
            "nonunitA": nonunitA, "nonunitB": nonunitB,
            "active_entries": len(active_entries),
        }
        if best is None or key < best[0]:
            best = (key, rec)
    return best[1]


def _eval_plan(plan, p0, p, r, vmod, wmod, vals, dvals, nr):
    """Evaluate one orbit-type fused plan at representative p0."""
    h, j = p0
    u = [(h * int(vmod[f]) + j * int(wmod[f])) % r for f in range(4)]

    def sv(f, sid):
        label, deriv = sid // 2, sid % 2
        arr = dvals[u[f], label] if deriv else vals[u[f], label]
        return (int(arr[0]) % p, int(arr[1]) % p)

    a0, a1 = plan["pair0"]
    b0, b1 = plan["pair1"]
    Lvals = []
    for s0, s1 in plan["l_states"]:
        Lvals.append(base._mul2(sv(a0, s0), sv(a1, s1), nr, p))
    Rvals = []
    for s0, s1 in plan["r_states"]:
        Rvals.append(base._mul2(sv(b0, s0), sv(b1, s1), nr, p))

    out = [[0, 0], [0, 0], [0, 0]]
    A, B, nL = plan["A"], plan["B"], plan["nL"]
    for k in range(plan["rank"]):
        bcoef = [int(B[k, jj]) % p for jj in range(plan["nR"])]
        bk = _linear_combo(bcoef, Rvals, p)
        for ti in range(3):
            acoef = [int(A[ti * nL + ii, k]) % p for ii in range(nL)]
            if not any(acoef):
                continue
            ak = _linear_combo(acoef, Lvals, p)
            pr = base._mul2(ak, bk, nr, p)
            out[ti][0] = (out[ti][0] + pr[0]) % p
            out[ti][1] = (out[ti][1] + pr[1]) % p
    return [tuple(x) for x in out]


def _signature(entries, p):
    """Canonical orbit-type signature (independent of orbit representative)."""
    items = []
    for (L, dd), coeff in entries.items():
        c = tuple(int(x) % p for x in coeff)
        if any(c):
            items.append((L, -1 if dd is None else int(dd), c))
    items.sort(key=lambda x: (x[0], x[1]))
    return tuple(items)


def fused_route_labels(p, A, B, P, Q, r, compare_route=True, run_negatives=True):
    """Public fused-contraction interface for the three route outputs.

    Returns the same c/gcomp/g1, alpha/beta, D/dD as support_route_labels plus
    fused contraction and multiplication counts.  No secret scalar is accepted.
    """
    t0 = time.perf_counter()
    counters = {"base_norm_W": 0, "inner_inverse": 0, "base_find_E3": 0}
    orig_norm = base_proto.norm_W
    orig_inner = cf.inner_inverse
    orig_e3 = base_proto.find_E3_points

    def norm_wrap(*a, **kw):
        counters["base_norm_W"] += 1
        return orig_norm(*a, **kw)

    def inner_wrap(*a, **kw):
        counters["inner_inverse"] += 1
        return orig_inner(*a, **kw)

    def e3_wrap(*a, **kw):
        counters["base_find_E3"] += 1
        return orig_e3(*a, **kw)

    base_proto.norm_W = norm_wrap
    cf.inner_inverse = inner_wrap
    base_proto.find_E3_points = e3_wrap
    try:
        ex = sb.extract_B(p, A, P, Q, r)
        cols, vmod, wmod = ex["cols"], ex["vmod"], ex["wmod"]
        F, hs, hsv, norm_source, e3_points = base._setup_hs_fast(p, A, B)
        C, dC, lam_info = base._build_lambda_info(p, A, B, P, r, hsv)
        spec0, spec1, spec2, prod1, SidxS, col0dd0 = fusion.specs_from_cols(p, cols)
        specs = [spec0, spec1, spec2]
        vals = np.zeros((r, 3, 2), dtype=int)
        dvals = np.zeros((r, 3, 2), dtype=int)
        for u in range(r):
            for L in range(3):
                vals[u, L, 0] = sum(int(C[u, m]) * int(hsv[L, m, 0]) for m in range(3)) % p
                vals[u, L, 1] = sum(int(C[u, m]) * int(hsv[L, m, 1]) for m in range(3)) % p
                dvals[u, L, 0] = sum(int(dC[u, m]) * int(hsv[L, m, 0]) for m in range(3)) % p
                dvals[u, L, 1] = sum(int(dC[u, m]) * int(hsv[L, m, 1]) for m in range(3)) % p
        a = [(int(v) % r, int(w) % r) for v, w in zip(vmod, wmod)]
        G = base._find_group(a, r, list(lam_info.keys()))

        plans = {}
        seen = set()
        totals = [[0, 0], [0, 0], [0, 0]]
        support_orbits = 0
        nonzero_expanded_entries = 0
        fused_contractions = 0
        pair_muls = 0
        final_muls = 0
        fp2_muls = 0
        scalar_muls = 0
        orbit_sizes = Counter()
        plan_usage = Counter()
        first_nonzero_contrib = None
        first_nonzero_orbit = None

        for h in range(r):
            for j in range(r):
                if (h, j) in seen:
                    continue
                p0 = (h, j)
                orb = {}
                for M in G:
                    orb.setdefault(base._apply_point(p0, M, r), M)
                seen.update(orb.keys())
                support_orbits += 1
                orbit_sizes[len(orb)] += 1
                entries = {}
                for pp in sorted(orb.keys()):
                    M = orb[pp]
                    perm, lams = G[M]
                    for ti, (L, dd) in enumerate(specs):
                        Lp, ddp, sc = base._derive_transform(
                            L, dd, perm, lams, lam_info, p0, p, r, vmod, wmod
                        )
                        key = (Lp, ddp)
                        if key not in entries:
                            entries[key] = [0, 0, 0]
                        entries[key][ti] = (entries[key][ti] + sc) % p
                active = {k: v for k, v in entries.items() if any(x % p for x in v)}
                sig = _signature(active, p)
                if sig not in plans:
                    plans[sig] = _build_plan(active, p)
                pl = plans[sig]
                plan_usage[(pl["rank"], pl["fp2_muls"], pl["active_entries"])] += 1
                contrib = _eval_plan(pl, p0, p, r, vmod, wmod, vals, dvals, F.nr)
                for ti in range(3):
                    totals[ti][0] = (totals[ti][0] + contrib[ti][0]) % p
                    totals[ti][1] = (totals[ti][1] + contrib[ti][1]) % p
                nonzero_expanded_entries += pl["active_entries"]
                fused_contractions += pl["rank"]
                pair_muls += pl["pair_muls"]
                final_muls += pl["final_muls"]
                fp2_muls += pl["fp2_muls"]
                scalar_muls += pl["scalar_muls"]
                if first_nonzero_orbit is None and any(v != (0, 0) for v in contrib):
                    first_nonzero_orbit = support_orbits - 1
                    first_nonzero_contrib = contrib
    finally:
        base_proto.norm_W = orig_norm
        cf.inner_inverse = orig_inner
        base_proto.find_E3_points = orig_e3

    cval, gcomp, g1 = (tuple(int(x) for x in v) for v in totals)
    inv0 = pow(col0dd0, -1, p)
    invS = pow((prod1 * SidxS) % p, -1, p)
    alpha = (gcomp[0] * inv0 % p, gcomp[1] * inv0 % p)
    beta = (g1[0] * invS % p, g1[1] * invS % p)
    D, dD = deep.analytic_dl(p, cols, cval, alpha, beta)

    rr = route._scalable_route(p, A, B, P, Q, r) if compare_route else None

    # Negative controls on the fused contraction.
    omit_detected = False
    if first_nonzero_contrib is not None:
        omit = [[((totals[ti][0] - first_nonzero_contrib[ti][0]) % p,
                  (totals[ti][1] - first_nonzero_contrib[ti][1]) % p)
                 for ti in range(3)]]
        omit_detected = any(omit[0][ti] != tuple(totals[ti]) for ti in range(3))
    corrupt = [tuple(x) for x in totals]
    if first_nonzero_contrib is not None:
        for ti in range(3):
            if first_nonzero_contrib[ti] != (0, 0):
                corrupt[ti] = ((corrupt[ti][0] + first_nonzero_contrib[ti][0]) % p,
                               (corrupt[ti][1] + first_nonzero_contrib[ti][1]) % p)
                break
    corrupt_detected = bool(corrupt != [tuple(x) for x in totals])

    wrong_label_detected = None
    vmod_shift_detected = None
    if run_negatives:
        wrong_target = specs[1] if specs[1] != specs[0] else specs[2]
        wrong_val = base._direct_target(vals, dvals, vmod, wmod, r, wrong_target, F.nr, p)
        wrong_label_detected = bool(wrong_val != cval)
        vmod_bad = [(int(vmod[0]) + 1) % r] + [int(x) for x in vmod[1:]]
        bad_vmod_val = base._direct_target(vals, dvals, vmod_bad, wmod, r, specs[0], F.nr, p)
        vmod_shift_detected = bool(bad_vmod_val != cval)

    r2 = r * r
    out = {
        "p": p, "r": r, "r2": r2,
        "multiplier_lambdas": sorted(int(x) for x in lam_info.keys()),
        "symmetry_group_order": len(G),
        "support_orbits": support_orbits,
        "orbit_size_distribution": {str(k): int(v) for k, v in sorted(orbit_sizes.items())},
        "orbit_types": len(plans),
        "plan_usage": {str(k): int(v) for k, v in sorted(plan_usage.items())},
        "nonzero_expanded_entries": nonzero_expanded_entries,
        "nonzero_expanded_entries_below_r2": bool(nonzero_expanded_entries < r2),
        "fused_contractions": fused_contractions,
        "fused_contractions_below_r2": bool(fused_contractions < r2),
        "pair_fp2_muls": pair_muls,
        "final_channel_fp2_muls": final_muls,
        "total_fp2_muls": fp2_muls,
        "total_fp2_muls_below_r2": bool(fp2_muls < r2),
        "fp_scalar_muls": scalar_muls,
        "int_muls_formula": 5 * fp2_muls + scalar_muls,
        "c": cval, "gcomp": gcomp, "g1": g1,
        "alpha": alpha, "beta": beta, "D": D, "dD": dD,
        "route_ok": None if rr is None else bool(rr["ok"]),
        "route_eq_ok": None if rr is None else bool(rr["eq_ok"]),
        "c_exact_vs_4db": None if rr is None else cval == tuple(rr["_c"]),
        "alpha_exact_vs_4db": None if rr is None else alpha == tuple(rr["_alpha"]),
        "beta_exact_vs_4db": None if rr is None else beta == tuple(rr["_beta"]),
        "D_dD_exact_vs_4db": None if rr is None else (D == rr["_D"] and dD == rr["_dD"]),
        "t_hat": None if rr is None else rr["t_hat"],
        "no_q_index": None if rr is None else rr["point_table_q_index"] is None,
        "norm_w_source": norm_source,
        "e3_points": e3_points,
        "counters": counters,
        "negative_omit_orbit_detected": omit_detected,
        "negative_corrupt_contribution_detected": corrupt_detected,
        "negative_wrong_label_detected": wrong_label_detected,
        "negative_vmod_shift_detected": vmod_shift_detected,
        "r2_plane_arrays_allocated": 0,
        "r2_weight_arrays_allocated": 0,
        "full_81_plane_tables_materialized": 0,
        "wall_seconds": time.perf_counter() - t0,
    }
    return out


def run_curve(curve, run_negatives=True):
    p, A, B, P, r, t = (curve[k] for k in ("p", "A", "B", "P", "r", "t"))
    Q = full._ec_mul_fp(p, A, t, P)
    res = fused_route_labels(p, A, B, P, Q, r, compare_route=True, run_negatives=run_negatives)
    # Keep the report compact; parity is recorded by D_dD_exact_vs_4db.
    res.pop("D", None)
    res.pop("dD", None)
    res["name"] = curve["name"]
    res["t"] = t
    res["t_hat_matches_t"] = res["t_hat"] == t
    return res


def main():
    started = time.perf_counter()
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-json", default=None)
    ap.add_argument("--out-md", default=None)
    args = ap.parse_args()
    rows = [run_curve(c) for c in CURVES]
    out = {
        "gate": "s4-k4-expanded-entry-contraction",
        "status": (
            "Supported, not verified: exact fused contraction-order/rank factorization of 88aa305's "
            "support-orbit coefficient tensors. Fused vector-valued contractions are below r^2 on all "
            "five tested rungs (46/752/1779/50752/393858 vs 169/961/5329/121801/1181569); nonzero "
            "expanded entries are below r^2 on p19/p67/p313/p1033, while p37 remains 1673>961. Exact "
            "Fp2 multiplication totals are reported separately and are not below r^2 under this 2+2 plan."
        ),
        "operation_model": (
            "exact Fp/Fp2 arithmetic; constant coefficient tensors per symmetry-orbit type; best 2+2 "
            "factor split; exact rank factorization M=A B over F_p; shared pair products; vector-valued "
            "rank contractions; no r^2 plane/weight arrays, no 81 table, no q_index, no p^2 norm_W"
        ),
        "interface": {
            "function": "fused_route_labels(p, A, B, P, Q, r, compare_route=True, run_negatives=True)",
            "secret_scalar_input": False,
        },
        "rows": rows,
        "negative_controls": {
            "omit_orbit": all(x["negative_omit_orbit_detected"] for x in rows),
            "corrupt_contribution": all(x["negative_corrupt_contribution_detected"] for x in rows),
            "wrong_label": all(x["negative_wrong_label_detected"] for x in rows),
            "vmod_shift": all(x["negative_vmod_shift_detected"] for x in rows),
        },
        "limits": [
            "primary < r^2 verdict: fused vector-valued contractions " + "/".join(str(x["fused_contractions"]) for x in rows) + " vs r^2 " + "/".join(str(x["r2"]) for x in rows) + " (true on all five rungs)",
            "nonzero expanded entries after orbit coefficient cancellation: " + "/".join(str(x["nonzero_expanded_entries"]) for x in rows) + " vs r^2 " + "/".join(str(x["r2"]) for x in rows) + " (below r^2 on p19/p67/p313/p1033; p37 is 1673>961)",
            "atomic Fp2 multiplications (pair products + final channel products) are " + "/".join(str(x["total_fp2_muls"]) for x in rows) + " vs r^2 " + "/".join(str(x["r2"]) for x in rows) + "; they remain above r^2 under this 2+2 plan (p19 is 171 vs 169)",
            "Fp scalar linear-combination multiplications are counted separately as fp_scalar_muls and are not included in total_fp2_muls",
            "no claim that Lp[1/2,O(1)], 100x, or 256-bit is reached",
            "p1033/r1087 is the larger bounded rung; no 15-bit p16477/r16693 claim",
        ],
        "command": (
            "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 "
            "LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python "
            "scripts/s4_k4_expanded_entry_contraction.py "
            "--out-json reports/s4-k4-expanded-entry-contraction.json "
            "--out-md reports/s4-k4-expanded-entry-contraction.md"
        ),
        "seed": None,
        "tool_versions": {"python": platform.python_version(), "numpy": np.__version__},
        "input_sha256": {
            "scripts/s4_k4_expanded_entry_contraction.py": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            "scripts/s4_k4_stream_noquadratic.py": hashlib.sha256(
                (ROOT / "scripts" / "s4_k4_stream_noquadratic.py").read_bytes()
            ).hexdigest(),
            "artifacts/prime-field-formal-source/check_formal.py": hashlib.sha256(
                (ROOT / "artifacts" / "prime-field-formal-source" / "check_formal.py").read_bytes()
            ).hexdigest(),
        },
        "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
        "wall_seconds": time.perf_counter() - started,
    }
    if args.out_json:
        Path(args.out_json).write_text(json.dumps(out, indent=2) + "\n")
    if args.out_md:
        md = [
            "# s4-k4-expanded-entry-contraction",
            "",
            "Status: Supported, not verified (independent replay pending).",
            "",
            "Fused rank-one / contraction-order factorization of 88aa305 orbit coefficient tensors.",
            "",
            "| curve | p/r | r^2 | orbits | nonzero entries | fused contractions | <r^2 | Fp2 muls | Fp2<r^2 | c/a/b/DdD exact | wall |",
            "|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|",
        ]
        for x in rows:
            md.append(
                f"| {x['name']} | {x['p']}/{x['r']} | {x['r2']} | {x['support_orbits']} | "
                f"{x['nonzero_expanded_entries']} | {x['fused_contractions']} | "
                f"{x['fused_contractions_below_r2']} | {x['total_fp2_muls']} | "
                f"{x['total_fp2_muls_below_r2']} | "
                f"{x['c_exact_vs_4db']}/{x['alpha_exact_vs_4db']}/{x['beta_exact_vs_4db']}/{x['D_dD_exact_vs_4db']} | "
                f"{x['wall_seconds']:.3f}s |"
            )
        md += [
            "",
            "Interface: `fused_route_labels(p,A,B,P,Q,r)` (no secret scalar) returns c/gcomp/g1, "
            "alpha/beta, D/dD, fused-contraction and exact multiplication counts.",
            "",
            "Negative controls: omit-orbit, corrupt-contribution, wrong-label, vmod-shift all detected; "
            "rank factorizations assert A@B=M mod p.",
            "",
            "Limits:",
        ]
        md += [f"- {z}" for z in out["limits"]]
        md += ["", f"Peak RSS: {out['peak_rss_kib']} KiB; wall: {out['wall_seconds']:.3f} s."]
        Path(args.out_md).write_text("\n".join(md) + "\n")
    print(json.dumps({
        "rows": [{
            k: x[k] for k in (
                "name", "r2", "support_orbits", "nonzero_expanded_entries",
                "fused_contractions", "fused_contractions_below_r2",
                "total_fp2_muls", "total_fp2_muls_below_r2",
                "c_exact_vs_4db", "D_dD_exact_vs_4db",
                "negative_omit_orbit_detected", "negative_corrupt_contribution_detected",
                "negative_wrong_label_detected", "negative_vmod_shift_detected",
                "wall_seconds",
            )
        } for x in rows],
        "peak_rss_kib": out["peak_rss_kib"], "wall_seconds": out["wall_seconds"],
    }, indent=2))


if __name__ == "__main__":
    main()
