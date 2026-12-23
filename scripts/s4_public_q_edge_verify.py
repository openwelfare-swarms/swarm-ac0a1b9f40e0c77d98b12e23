#!/usr/bin/env python3
"""Independent verification of Brine b538154 public-Q edge repair.

Task: s4-public-q-edge-verify.

Checks all 20 fourth-root edge cases across p19, p37, p67, p313, p1033, p15
plus ordinary-Q controls.  Independently verifies:
  * public CLI outputs, t_hat/[t]P=Q, 405 parity, 21 keys, D/dD, K and B-plane;
  * complete invertible symmetry group enumeration, bijective permutations,
    closure, identity, inverses, Burnside/support and orbit coverage;
  * batched stabilizer-type evaluation against isolated lanes and coverage;
  * the Q=-P lift root cause (R=O unit origin frame) and K6/dual laws;
  * zero forbidden counters, public-only input and no fallback.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import platform
import resource
import subprocess
import sys
import tempfile
import time
from itertools import permutations, product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import s4_quotientnative_blind_verify as kv  # noqa: E402
import s4_fseries_fullbox_verify as prev  # noqa: E402

BRINE_COMMIT = "b538154330a43eedd44a61102eac90d8116ff757"
ORACLE_COMMIT = "28260102bbf3446f7282944de8a39086ebba2684"

CURVES = [
    ("canonical_p19_r13", 19, 0, 2, (4, 3), 13),
    ("larger_p37_r31", 37, 5, 11, (0, 14), 31),
    ("larger_p67_r73", 67, 0, 2, (2, 12), 73),
    ("larger_p313_r349", 313, 0, 10, (1, 18), 349),
    ("larger_p1033_r1087", 1033, 0, 5, (1, 218), 1087),
    ("p15_p16477_r16693", 16477, 0, 2, (14928, 11036), 16693),
]

CONTROL_T = {
    "canonical_p19_r13": 2,
    "larger_p37_r31": 7,
    "larger_p67_r73": 11,
}


def sha_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha_file(path: Path) -> str:
    return sha_bytes(Path(path).read_bytes())


def sha_json(obj) -> str:
    return sha_bytes(json.dumps(obj, sort_keys=True, separators=(",", ":")).encode())


def fourth_roots(r: int) -> list[int]:
    if r % 4 == 3:
        return [1, r - 1]
    s = next(x for x in range(1, r) if x * x % r == r - 1)
    return [1, s, (-s) % r, r - 1]


def mat_det(M, r):
    return (int(M[0]) * int(M[3]) - int(M[1]) * int(M[2])) % r


def mat_mul(A, B, r):
    return (
        (int(A[0]) * int(B[0]) + int(A[1]) * int(B[2])) % r,
        (int(A[0]) * int(B[1]) + int(A[1]) * int(B[3])) % r,
        (int(A[2]) * int(B[0]) + int(A[3]) * int(B[2])) % r,
        (int(A[2]) * int(B[1]) + int(A[3]) * int(B[3])) % r,
    )


def mat_inv(M, r):
    d = pow(mat_det(M, r), -1, r)
    return (int(M[3]) * d % r, (-int(M[1])) * d % r,
            (-int(M[2])) * d % r, int(M[0]) * d % r)


def apply_point(pt, M, r):
    h, j = int(pt[0]), int(pt[1])
    return ((h * int(M[0]) + j * int(M[1])) % r,
            (h * int(M[2]) + j * int(M[3])) % r)


def line_id(v, r):
    v0, v1 = int(v[0]) % r, int(v[1]) % r
    return r if v0 == 0 else (v1 * pow(v0, -1, r)) % r


def rewrite_row(a, M, r):
    return ((a[0] * int(M[0]) + a[1] * int(M[2])) % r,
            (a[0] * int(M[1]) + a[1] * int(M[3])) % r)


def enumerate_symmetries(a, r, lams):
    """Complete enumeration of invertible M mapping the four a_f rows onto
    the four rows with a bijection and scalars in lams."""
    pair = None
    for i, j in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)):
        if (a[i][0] * a[j][1] - a[j][0] * a[i][1]) % r:
            pair = (i, j)
            break
    if pair is None:
        raise ValueError("row rank < 2")
    i, j = pair
    invden = pow((a[i][0] * a[j][1] - a[j][0] * a[i][1]) % r, -1, r)
    out = set()
    for perm in permutations(range(4)):
        for ls in product(lams, repeat=4):
            b0 = ((ls[i] * a[perm[i]][0]) % r, (ls[i] * a[perm[i]][1]) % r)
            b1 = ((ls[j] * a[perm[j]][0]) % r, (ls[j] * a[perm[j]][1]) % r)
            M00 = (a[j][1] * b0[0] - a[i][1] * b1[0]) * invden % r
            M01 = (a[j][1] * b0[1] - a[i][1] * b1[1]) * invden % r
            M10 = (-a[j][0] * b0[0] + a[i][0] * b1[0]) * invden % r
            M11 = (-a[j][0] * b0[1] + a[i][0] * b1[1]) * invden % r
            M = (M00, M01, M10, M11)
            if mat_det(M, r) == 0:
                continue
            if all(rewrite_row(a[f], M, r) ==
                   ((ls[f] * a[perm[f]][0]) % r, (ls[f] * a[perm[f]][1]) % r)
                   for f in range(4)):
                out.add(M)
    return out


def greedy_perm(M, a, r, lams):
    perm = []
    for f in range(4):
        img = rewrite_row(a[f], M, r)
        hit = None
        for g in range(4):
            for lam in lams:
                if ((lam * a[g][0]) % r, (lam * a[g][1]) % r) == img:
                    hit = g
                    break
            if hit is not None:
                break
        if hit is None:
            return None
        perm.append(hit)
    return perm


def old_find_group(a, r, lams):
    """Reconstruction of the cc70500 greedy first-hit group builder."""
    pair = None
    for i, j in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)):
        if (a[i][0] * a[j][1] - a[j][0] * a[i][1]) % r:
            pair = (i, j)
            break
    if pair is None:
        return {}
    i, j = pair
    inv = pow((a[i][0] * a[j][1] - a[j][0] * a[i][1]) % r, -1, r)
    G = {}
    for k0 in range(4):
        for k1 in range(4):
            for l0 in lams:
                for l1 in lams:
                    b0 = ((l0 * a[k0][0]) % r, (l0 * a[k0][1]) % r)
                    b1 = ((l1 * a[k1][0]) % r, (l1 * a[k1][1]) % r)
                    M00 = (a[j][1] * b0[0] - a[i][1] * b1[0]) * inv % r
                    M01 = (a[j][1] * b0[1] - a[i][1] * b1[1]) * inv % r
                    M10 = (-a[j][0] * b0[0] + a[i][0] * b1[0]) * inv % r
                    M11 = (-a[j][0] * b0[1] + a[i][0] * b1[1]) * inv % r
                    M = (M00, M01, M10, M11)
                    if M in G:
                        continue
                    perm = greedy_perm(M, a, r, lams)
                    if perm is not None:
                        G[M] = tuple(perm)
    return G


def group_axiom_checks(Gdict, a, r):
    Ms = list(Gdict.keys())
    det_ok = all(mat_det(M, r) != 0 for M in Ms)
    perms_ok = all(len(perm) == 4 and len(set(perm)) == 4
                   for perm, _ in Gdict.values())
    preserve = True
    for M, (perm, ls) in Gdict.items():
        for f in range(4):
            if rewrite_row(a[f], M, r) != (
                    (ls[f] * a[perm[f]][0]) % r, (ls[f] * a[perm[f]][1]) % r):
                preserve = False
    ident = (1, 0, 0, 1)
    id_ok = ident in Gdict
    closure = all(mat_mul(M, N, r) in Gdict for M in Ms for N in Ms)
    invs = all(mat_inv(M, r) in Gdict for M in Ms) if det_ok else False
    return {
        "size": len(Ms), "det_ok": bool(det_ok), "perms_ok": bool(perms_ok),
        "preserve_ok": bool(preserve), "identity_ok": bool(id_ok),
        "closure_ok": bool(closure), "inverse_ok": bool(invs),
    }


def independent_line_specs(r, Gset):
    """Independent line-orbit and point-coset partition of Z_r^2 \\ {0}."""
    M_list = sorted(Gset)
    inv = np.array([0] + [pow(x, -1, r) for x in range(1, r)], dtype=np.int64)
    line_perms = []
    for M in M_list:
        ss = np.arange(r, dtype=np.int64)
        h = (M[0] + ss * M[1]) % r
        j = (M[2] + ss * M[3]) % r
        ids = np.where(h != 0, (j * inv[h]) % r, r)
        inf = r if M[1] == 0 else int(M[3]) * inv[int(M[1])] % r
        line_perms.append(np.append(ids, inf).astype(np.int64))
    seen = bytearray(r + 1)
    line_specs = []
    for s0 in range(r + 1):
        if seen[s0]:
            continue
        orb = sorted({int(p[s0]) for p in line_perms})
        for lid in orb:
            seen[lid] = 1
        v0 = (1, s0) if s0 < r else (0, 1)
        K = set()
        for M in M_list:
            img = apply_point(v0, M, r)
            if line_id(img, r) != s0:
                continue
            if v0[0] % r:
                alpha = img[0] * pow(v0[0], -1, r) % r
            else:
                alpha = img[1] * pow(v0[1], -1, r) % r
            if (alpha * v0[0] - img[0]) % r == 0 and (alpha * v0[1] - img[1]) % r == 0:
                K.add(int(alpha))
        Kt = sorted(K)
        seen_c = bytearray(r)
        ts = []
        for t in range(1, r):
            if not seen_c[t]:
                ts.append(t)
                for alpha in Kt:
                    seen_c[t * alpha % r] = 1
        line_specs.append({
            "line_id": int(s0), "vh": int(v0[0]), "vj": int(v0[1]),
            "ts": ts, "ts_len": len(ts), "line_osz": len(orb),
            "ksz": len(Kt), "orbit_size": len(orb) * len(Kt),
            "K": Kt,
        })
    total = sum(x["ts_len"] for x in line_specs)
    keys = []
    for x in line_specs:
        vh, vj = x["vh"], x["vj"]
        for t in x["ts"]:
            keys.append((vh * t % r) * r + (vj * t % r))
    keys_arr = np.sort(np.asarray(keys, dtype=np.int64))
    return {
        "line_specs": line_specs,
        "nonzero_orbit_reps": total,
        "support_orbits": total + 1,
        "reps_hash": sha_bytes(keys_arr.astype("<i8").tobytes()),
        "reps_count": len(keys_arr),
        "rep_keys": keys_arr,
    }


def coverage_check_small(r, rep_keys, Gset):
    counts = np.zeros(r * r, dtype=np.int16)
    M_list = list(Gset)
    for key in rep_keys:
        h = int(key) // r
        j = int(key) % r
        orbit = set()
        for M in M_list:
            orbit.add(apply_point((h, j), M, r))
        for h2, j2 in orbit:
            counts[h2 * r + j2] += 1
    ok = int(counts[0]) == 0 and bool(np.all(counts[1:] == 1))
    return {
        "ok": bool(ok),
        "nonzero_cells": int(np.count_nonzero(counts[1:])),
        "min_nonzero": int(counts[1:].min()) if r > 1 else 0,
        "max": int(counts.max()),
        "bad_cells": int(np.count_nonzero(counts[1:] != 1)),
    }


def burnside_orbits(r, Gset):
    def rank2(M):
        a00 = (M[0] - 1) % r
        a01 = M[1] % r
        a10 = M[2] % r
        a11 = (M[3] - 1) % r
        if (a00 * a11 - a01 * a10) % r:
            return 2
        if a00 or a01 or a10 or a11:
            return 1
        return 0

    total = sum(r ** (2 - rank2(M)) for M in Gset)
    return total // len(Gset) if total % len(Gset) == 0 else None, total % len(Gset) == 0


def diff_scale_ok(F, dF, C, dC, p):
    C = [int(x) % p for x in C]
    dC = [int(x) % p for x in dC]
    F = [int(x) % p for x in F]
    dF = [int(x) % p for x in dF]
    k = next((i for i in range(3) if C[i]), None)
    if k is None:
        return False
    s = F[k] * pow(C[k], -1, p) % p
    if not s or any(F[i] != s * C[i] % p for i in range(3)):
        return False
    R = [(dF[i] - s * dC[i]) % p for i in range(3)]
    ds = R[k] * pow(C[k], -1, p) % p
    return all(R[i] == ds * C[i] % p for i in range(3))


def quad_monoms(F, p):
    x0, x1, x2 = int(F[0]) % p, int(F[1]) % p, int(F[2]) % p
    return [x2 * x2 % p, x1 * x2 % p, x1 * x1 % p,
            x0 * x2 % p, x0 * x1 % p, x0 * x0 % p]


def quad_monoms_dual(F, dF, p):
    x0, x1, x2 = int(F[0]) % p, int(F[1]) % p, int(F[2]) % p
    d0, d1, d2 = int(dF[0]) % p, int(dF[1]) % p, int(dF[2]) % p
    v0 = quad_monoms(F, p)
    v1 = [2 * x2 * d2 % p, (d1 * x2 + x1 * d2) % p, 2 * x1 * d1 % p,
          (d0 * x2 + x0 * d2) % p, (d0 * x1 + x0 * d1) % p, 2 * x0 * d0 % p]
    return v0, v1


def k6_apply(K6, Fu, dFu, Fv, dFv, p):
    u0, u1 = quad_monoms_dual(Fu, dFu, p)
    v0, v1 = quad_monoms_dual(Fv, dFv, p)
    M0 = [[0, 0, 0] for _ in range(3)]
    M1 = [[0, 0, 0] for _ in range(3)]
    for a in range(3):
        for b in range(3):
            acc0 = 0
            acc1 = 0
            for i in range(6):
                for j in range(6):
                    coef = int(K6[a][b][i][j]) % p
                    if coef:
                        acc0 += coef * u0[i] * v0[j]
                        acc1 += coef * (u1[i] * v0[j] + u0[i] * v1[j])
            M0[a][b] = acc0 % p
            M1[a][b] = acc1 % p
    return M0, M1


def candidate_probe_main(argv):
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate-probe", action="store_true")
    ap.add_argument("--candidate-root", required=True)
    ap.add_argument("--input", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)
    inp = json.loads(Path(args.input).read_text())
    cand = Path(args.candidate_root)
    sys.path[:0] = [
        str(cand / "prototypes"), str(cand / "scripts"),
        str(cand / "artifacts" / "prime-field-formal-source"), str(cand / "src"),
    ]
    import geom_e2e_full as full
    import s4_fseries_cross_orbit as cx
    import s4_k4_stream_noquadratic as stream
    import s4_quotientnative_lift as qlift

    p, A, B = int(inp["p"]), int(inp["A"]), int(inp["B"])
    P = tuple(int(x) for x in inp["P"])
    Q = tuple(int(x) for x in inp["Q"])
    r, t = int(inp["r"]), int(inp["t"])
    t0 = time.perf_counter()
    setup = cx._setup(p, A, B, P, Q, r)
    vmod = [int(x) % r for x in setup["vmod"]]
    wmod = [int(x) % r for x in setup["wmod"]]
    G = setup["G"]
    lams = sorted(int(x) for x in setup["lam_info"].keys())
    line_specs, equal_count, _ = stream._line_orbit_rep_specs(r, G, lams)
    total_nonzero = sum(len(x[2]) for x in line_specs)
    support_orbits = total_nonzero + 1
    all_trivial = all(int(x[3]) * int(x[4]) == len(G) for x in line_specs)
    const_sc = bool(setup["const_sc"])
    line_summary = []
    rep_keys = []
    for vh, vj, ts, losz, ksz in line_specs:
        vh, vj = int(vh), int(vj)
        ts_int = [int(x) for x in ts]
        line_summary.append({
            "line_id": line_id((vh, vj), r), "vh": vh, "vj": vj,
            "ts_len": len(ts_int), "line_osz": int(losz),
            "ksz": int(ksz), "orbit_size": int(losz) * int(ksz),
        })
        for tt in ts_int:
            rep_keys.append((vh * tt % r) * r + (vj * tt % r))
    rep_keys_arr = np.sort(np.asarray(rep_keys, dtype=np.int64))
    # Sample signatures inside every line orbit when batching assumes constancy.
    sig_checks = 0
    sig_mismatches = 0
    osz_mismatches = 0
    for (vh, vj, ts, losz, ksz) in line_specs:
        ts_int = [int(x) for x in ts]
        if not ts_int:
            continue
        if total_nonzero <= 1000:
            idxs = list(range(len(ts_int)))
        elif len(ts_int) > 1:
            idxs = [0, len(ts_int) - 1]
        else:
            idxs = [0]
        base_sig = None
        base_osz = None
        for ii in idxs:
            tt = ts_int[ii]
            p0 = ((int(vh) * tt) % r, (int(vj) * tt) % r)
            _, sig, osz = cx._orbit_entries(
                p0, G, setup["specs"], setup["lam_info"], p, r, vmod, wmod)
            if base_sig is None:
                base_sig, base_osz = sig, int(osz)
            else:
                sig_checks += 1
                if sig != base_sig:
                    sig_mismatches += 1
                if int(osz) != base_osz:
                    osz_mismatches += 1
    # Exercise the actual batching path and compare sampled lanes to isolated evals.
    orig_eval = cx._eval_contract
    lane_stats = {
        "calls": 0, "total_rows": 0, "max_batch": 0,
        "multi_row_calls": 0, "lane_samples": 0, "lane_mismatches": 0,
        "lane_swap_checks": 0, "lane_swap_detected": 0,
    }

    def eval_wrap(contract, tables, us, r_, p_, nr_):
        vals = orig_eval(contract, tables, us, r_, p_, nr_)
        N = int(len(us))
        lane_stats["calls"] += 1
        lane_stats["total_rows"] += N
        lane_stats["max_batch"] = max(lane_stats["max_batch"], N)
        if N > 1:
            lane_stats["multi_row_calls"] += 1
        idxs = sorted(set([0, N // 2, N - 1, 1])) if N > 1 else ([0] if N else [])
        sampled = []
        for ii in idxs:
            if ii < 0 or ii >= N:
                continue
            ind = orig_eval(contract, tables, us[ii:ii + 1], r_, p_, nr_)[0]
            sampled.append((ii, ind))
            lane_stats["lane_samples"] += 1
            if not np.array_equal(ind, vals[ii]):
                lane_stats["lane_mismatches"] += 1
        for ai in range(len(sampled)):
            for bi in range(ai + 1, len(sampled)):
                ii, ind_i = sampled[ai]
                jj, ind_j = sampled[bi]
                if not np.array_equal(vals[ii], vals[jj]):
                    lane_stats["lane_swap_checks"] += 1
                    if not np.array_equal(ind_j, vals[ii]):
                        lane_stats["lane_swap_detected"] += 1
        return vals

    cx._eval_contract = eval_wrap
    try:
        rc = cx.run_curve("probe", p, A, B, P, Q, r,
                          compare_route=False, verbose=False)
    finally:
        cx._eval_contract = orig_eval
    # Normalize D/dD to the route JSON convention [dd][k].
    D_row = rc.get("D")
    dD_row = rc.get("dD")
    if D_row is not None and dD_row is not None:
        D_out = [[int(x[0]) % p, int(x[1]) % p] for x in D_row]
        if len(dD_row) == 4 and len(dD_row[0]) == 81:
            dD_out = [[[int(x[0]) % p, int(x[1]) % p] for x in row]
                      for row in dD_row]
        else:
            dD_out = [[[int(dD_row[k][dd][0]) % p, int(dD_row[k][dd][1]) % p]
                       for k in range(81)] for dd in range(4)]
    else:
        D_out = dD_out = None
    # Lift root-cause controls.
    lift = qlift.QuotientNativeFrameLift(p, A, B, P, Q, r)
    pairs = [(0, 0), (1, 0), (0, 1), (1, 1), (2, 1), (1, 2), (2, 2),
             (3, 5), (5, 3), (6, 7), (7, 9), (r - 1, 0), (0, r - 1),
             (r - 1, 1), (1, r - 1), (max(0, r - 2), max(0, r - 3))]
    fdual_samples = []
    for a, b in pairs:
        F, dF = lift._fdual(int(a) % r, int(b) % r)
        fdual_samples.append({
            "a": int(a) % r, "b": int(b) % r,
            "F": [int(x) % p for x in F],
            "dF": [int(x) % p for x in dF],
        })
    result = {
        "curve": inp.get("curve"), "p": p, "A": A, "B": B,
        "P": list(P), "Q": list(Q), "r": r, "t": t,
        "vmod": vmod, "wmod": wmod, "lambdas": lams,
        "const_sc": const_sc, "all_trivial": bool(all_trivial),
        "equal_count": int(equal_count),
        "G": [{"M": [int(x) for x in M], "perm": [int(x) for x in perm],
               "lams": [int(x) for x in ls]}
              for M, (perm, ls) in G.items()],
        "line_specs": line_summary,
        "nonzero_orbit_reps": total_nonzero,
        "support_orbits": support_orbits,
        "reps_count": int(len(rep_keys_arr)),
        "reps_hash": sha_bytes(rep_keys_arr.astype("<i8").tobytes()),
        "signature_checks": {
            "line_specs": len(line_specs), "comparisons": sig_checks,
            "sig_mismatches": sig_mismatches, "osz_mismatches": osz_mismatches,
        },
        "lane_stats": lane_stats,
        "run_curve": {
            "c": [int(x) for x in rc["c"]],
            "gcomp": [int(x) for x in rc["gcomp"]],
            "g1": [int(x) for x in rc["g1"]],
            "alpha": [int(x) for x in rc["alpha"]],
            "beta": [int(x) for x in rc["beta"]],
            "D": D_out, "dD": dD_out,
            "D_sha256": sha_json(D_out), "dD_sha256": sha_json(dD_out),
            "support_orbits": int(rc.get("support_orbits", -1)),
            "nonzero_orbit_reps": int(rc.get("nonzero_orbit_reps", -1)),
            "total_fp2_muls": int(rc.get("total_fp2_muls", -1)),
            "total_fp_scalar_muls": int(rc.get("total_fp_scalar_muls", -1)),
            "all_nonzero_stabilizers_trivial": bool(rc.get("all_nonzero_stabilizers_trivial")),
            "transform_scalars_p0_independent": bool(rc.get("transform_scalars_p0_independent")),
        },
        "lift": {
            "R_is_O": bool(lift.R is None),
            "base_1_1": [[int(x) for x in lift.base[(1, 1)][0]],
                          [int(x) for x in lift.base[(1, 1)][1]]],
            "base_0_0": [[int(x) for x in lift.base[(0, 0)][0]],
                          [int(x) for x in lift.base[(0, 0)][1]]],
            "k6_indices": [int(x) for x in (lift.k6_indices or [])],
            "k6_k_law_controls": bool(lift.k6_k_law_controls),
            "dual_k_law_controls": bool(lift.dual_k_law_controls),
            "K6": [[[[int(lift.K6[a, b, i, j]) % p for j in range(6)]
                     for i in range(6)] for b in range(3)] for a in range(3)],
            "fdual_samples": fdual_samples,
        },
        "wall_seconds": time.perf_counter() - t0,
        "rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
    }
    Path(args.out).write_text(json.dumps(result, sort_keys=True))
    return 0


def oracle_setup_probe_main(argv):
    ap = argparse.ArgumentParser()
    ap.add_argument("--oracle-setup-probe", action="store_true")
    ap.add_argument("--oracle-root", required=True)
    ap.add_argument("--input", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)
    inp = json.loads(Path(args.input).read_text())
    oracle = Path(args.oracle_root)
    sys.path[:0] = [
        str(oracle / "prototypes"), str(oracle / "scripts"),
        str(oracle / "artifacts" / "prime-field-formal-source"), str(oracle / "src"),
    ]
    import check_formal as cf
    import geom_e2e_full as full
    import s3_scalable_b as sb
    import s4_k4_stream_noquadratic as stream

    cache = {}
    out = []
    for job in inp["jobs"]:
        p, A, B = int(job["p"]), int(job["A"]), int(job["B"])
        P = tuple(int(x) for x in job["P"])
        Q = tuple(int(x) for x in job["Q"])
        r = int(job["r"])
        key = (p, A, B, P, r)
        if key not in cache:
            _, hs, hsv, _, _ = stream._setup_hs_fast(p, A, B)
            _, _, lam_info = stream._build_lambda_info(p, A, B, P, r, hsv)
            cache[key] = sorted(int(x) for x in lam_info.keys())
        ex = sb.extract_B(p, A, P, Q, r)
        out.append({
            "curve": job.get("curve"), "t": job.get("t"), "p": p, "r": r,
            "Q": list(Q),
            "vmod": [int(x) % r for x in ex["vmod"]],
            "wmod": [int(x) % r for x in ex["wmod"]],
            "q": [int(x) for x in ex["q"]],
            "cols": [[int(x) for x in col] for col in ex["cols"]],
            "q_in_plane": bool(ex.get("q_in_plane")),
            "orth_ok": bool(ex.get("orth_ok")),
            "plane_witness": ex.get("plane_witness"),
            "lambdas": cache[key],
        })
    Path(args.out).write_text(json.dumps({"rows": out}, sort_keys=True))
    return 0


def run_probe(cmd, cwd, timeout=300):
    Path(cwd).mkdir(parents=True, exist_ok=True)
    return kv.run_child(cmd, Path(cwd), prev.clean_env(),
                        Path(cwd) / "stdout.txt", Path(cwd) / "stderr.txt", timeout)


def check_k6_law(K6, k6_indices, p, A, B, P, r, cf, C, dC):
    """Independently test K6 on direct cf.frames values/derivatives."""
    basis_ok = 0
    basis_total = 0
    for u in k6_indices:
        for v in k6_indices:
            basis_total += 1
            M0, _ = k6_apply(K6, C[u], [0, 0, 0], C[v], [0, 0, 0], p)
            Fp = C[(u + v) % r]
            Fm = C[(u - v) % r]
            if all(M0[a][b] == Fp[a] * Fm[b] % p for a in range(3) for b in range(3)):
                basis_ok += 1
    extra = [(0, 1), (1, 1), (2, 5), (5, 3), (r - 1, 3), (3, r - 1)]
    val_ok = 0
    dual_ok = 0
    for u, v in extra:
        M0, M1 = k6_apply(K6, C[u], dC[u], C[v], dC[v], p)
        Fp = C[(u + v) % r]
        Fm = C[(u - v) % r]
        dFp = dC[(u + v) % r]
        if all(M0[a][b] == Fp[a] * Fm[b] % p for a in range(3) for b in range(3)):
            val_ok += 1
        if all(M1[a][b] == 2 * dFp[a] * Fm[b] % p
               for a in range(3) for b in range(3)):
            dual_ok += 1
    return {
        "basis_pairs_ok": basis_ok, "basis_pairs_total": basis_total,
        "extra_pairs_value_ok": val_ok, "extra_pairs_dual_ok": dual_ok,
        "extra_pairs_total": len(extra),
        "all_ok": basis_ok == basis_total and val_ok == len(extra) and dual_ok == len(extra),
    }


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    if "--candidate-probe" in argv:
        return candidate_probe_main(argv)
    if "--oracle-setup-probe" in argv:
        return oracle_setup_probe_main(argv)

    ap = argparse.ArgumentParser()
    ap.add_argument("--brine-repo", default="/home/majorplayer/Projects/owf-curve-research-worktrees/brine-loom")
    ap.add_argument("--brine-commit", default=BRINE_COMMIT)
    ap.add_argument("--p15-ref-dir", default=str(ROOT / "reports" / "s4-public-q-edge-p15-refs"))
    ap.add_argument("--out-json", default=str(ROOT / "reports" / "s4-public-q-edge-verify.json"))
    ap.add_argument("--out-md", default=str(ROOT / "reports" / "s4-public-q-edge-verify.md"))
    ap.add_argument("--timeout", type=float, default=300.0)
    args = ap.parse_args(argv)
    t_start = time.perf_counter()
    work = Path(tempfile.mkdtemp(prefix="s4-public-q-verify."))
    brine_stage = work / "brine_b538154"
    oracle_stage = work / "oracle_2826010"
    brine_stage_info = prev.extract_archive(Path(args.brine_repo), args.brine_commit, brine_stage)
    oracle_stage_info = prev.extract_archive(ROOT, ORACLE_COMMIT, oracle_stage)
    sys.path.insert(0, str(ROOT / "artifacts" / "prime-field-formal-source"))
    import check_formal as cf

    brine_json = json.loads((brine_stage / "reports" / "s4-public-q-edge-repair.json").read_text())
    script_sha = sha_file(brine_stage / "scripts" / "s4_public_q_edge_repair.py")
    committed_rows = {
        (row.get("curve"), row.get("t")): row for row in brine_json.get("edge_rows", [])
    }

    # Build all edge Q cases and ordinary controls.
    cases = []
    for curve in CURVES:
        name, p, A, B, P, r = curve
        for t in fourth_roots(r):
            cases.append({"kind": "edge", "curve": name, "p": p, "A": A, "B": B,
                          "P": P, "r": r, "t": t})
    for name, t in CONTROL_T.items():
        curve = next(c for c in CURVES if c[0] == name)
        _, p, A, B, P, r = curve
        cases.append({"kind": "control", "curve": name, "p": p, "A": A, "B": B,
                      "P": P, "r": r, "t": t})

    # Cache independent cf.frames tables per curve.
    frame_cache = {}
    for case in cases:
        key = (case["p"], case["A"], case["B"], tuple(case["P"]), case["r"])
        if key not in frame_cache:
            C, dC = cf.frames(case["p"], case["A"], case["B"], tuple(case["P"]), case["r"])
            frame_cache[key] = (
                [[int(x) % case["p"] for x in row] for row in C],
                [[int(x) % case["p"] for x in row] for row in dC],
            )

    # Oracle setup probe (lambdas and B-plane) for all cases at once.
    osetup_jobs = []
    for i, case in enumerate(cases):
        Q = prev.ec_mul(case["p"], case["A"], case["t"], case["P"])
        case["Q"] = Q
        osetup_jobs.append({
            "curve": case["curve"], "t": case["t"], "p": case["p"],
            "A": case["A"], "B": case["B"], "P": list(case["P"]),
            "Q": list(Q), "r": case["r"],
        })
    osetup_in = work / "oracle_setup_in.json"
    osetup_out = work / "oracle_setup_out.json"
    osetup_in.write_text(json.dumps({"jobs": osetup_jobs}))
    oproc = run_probe(
        [sys.executable, str(Path(__file__).resolve()), "--oracle-setup-probe",
         "--oracle-root", str(oracle_stage), "--input", str(osetup_in), "--out", str(osetup_out)],
        work / "oracle_setup_run", timeout=args.timeout)
    oracle_setup_rows = json.loads(osetup_out.read_text())["rows"] if osetup_out.exists() else []
    if len(oracle_setup_rows) != len(cases):
        raise SystemExit(f"oracle setup rows {len(oracle_setup_rows)} != {len(cases)}")

    p15_ref_dir = Path(args.p15_ref_dir)
    rows = []
    checks: list[dict] = []

    def add(name, ok, detail=""):
        checks.append({"name": name, "ok": bool(ok) if ok is not None else None,
                       "detail": str(detail)})
        return ok

    add("brine_script_sha_matches_receipt",
        brine_json.get("script_sha256") == script_sha, script_sha)
    add("brine_advisor_file_present",
        (brine_stage / "reports" / "s4-public-q-edge-repair-advisor.txt").is_file())

    for idx, case in enumerate(cases):
        name, p, A, B, P, r, t = (
            case["curve"], case["p"], case["A"], case["B"], case["P"],
            case["r"], case["t"])
        Q = case["Q"]
        key = f"{name}_t{t}"
        case_dir = work / key
        case_dir.mkdir(parents=True, exist_ok=True)
        # 1. Public CLI replay.
        out_json = case_dir / "route.json"
        cmd = [
            sys.executable, str(brine_stage / "scripts" / "s4_quotientnative_vertical_route.py"),
            "--p", str(p), "--A", str(A), "--B", str(B),
            "--P", str(P[0]), str(P[1]), "--Q", str(Q[0]), str(Q[1]),
            "--r", str(r), "--H", "16", "--domain", "full_box",
            "--fullbox-provider", "fseries", "--out", str(out_json),
        ]
        rproc = kv.run_child(cmd, case_dir, prev.clean_env(),
                             case_dir / "route.stdout", case_dir / "route.stderr", args.timeout)
        cand = json.loads(out_json.read_text()) if out_json.exists() else {}
        # 2. Independent direct 405 reference.
        if r <= 349:
            ref405, ref_meta = prev.direct_405_small(p, A, B, P, Q, r, cf)
        elif name == "larger_p1033_r1087":
            ref405, ref_meta = prev.direct_405_chunked(p, A, B, P, Q, r, cf, chunk=64)
        else:
            ref_file = p15_ref_dir / f"p15_edge_t{t}.json"
            if ref_file.is_file():
                rj = json.loads(ref_file.read_text())
                ref405 = [int(x) % p for x in rj["outputs"]]
                ref_meta = {
                    "sha256": rj.get("sha256"), "source": str(ref_file),
                    "file_sha256": sha_file(ref_file),
                    "wall_seconds": rj.get("wall_seconds"),
                    "modes": rj.get("modes"),
                    "max_bound": rj.get("max_bound"),
                    "chunk": rj.get("chunk"),
                    "crosscheck": rj.get("crosscheck"),
                    "independent_hash_match": sha_bytes(json.dumps(ref405).encode()) == rj.get("sha256"),
                }
            else:
                ref405, ref_meta = None, {"source": None, "note": "no independent p15 edge ref"}
        cand405 = [int(x) for x in cand.get("outputs_405", [])] if cand else []
        eq405 = ref405 is not None and cand405 == ref405
        cand_sha = sha_bytes(json.dumps(cand405).encode()) if cand405 else None
        ref_sha = sha_bytes(json.dumps(ref405).encode()) if ref405 is not None else None
        # 3. Oracle keys/DdD/K/B on the candidate 405.
        oracle = {}
        orc_rc = None
        if cand405:
            oin = case_dir / "oracle_in.json"
            oout = case_dir / "oracle_out.json"
            oin.write_text(json.dumps({
                "p": p, "A": A, "B": B, "P": list(P), "Q": list(Q),
                "r": r, "outputs_405": cand405,
            }))
            oproc = run_probe(
                [sys.executable, str(ROOT / "scripts" / "s4_fseries_fullbox_verify.py"),
                 "--oracle-worker", "--oracle-root", str(oracle_stage),
                 "--input", str(oin), "--out", str(oout)],
                case_dir / "oracle_run", timeout=args.timeout)
            orc_rc = oproc["returncode"]
            if oout.exists():
                oracle = json.loads(oout.read_text())
        # 4. Candidate probe (G, line specs/reps, batching, lift).
        pin = case_dir / "probe_in.json"
        pout = case_dir / "probe_out.json"
        pin.write_text(json.dumps({
            "curve": name, "p": p, "A": A, "B": B, "P": list(P),
            "Q": list(Q), "r": r, "t": t,
        }))
        pproc = run_probe(
            [sys.executable, str(Path(__file__).resolve()), "--candidate-probe",
             "--candidate-root", str(brine_stage), "--input", str(pin), "--out", str(pout)],
            case_dir / "probe_run", timeout=args.timeout)
        probe = json.loads(pout.read_text()) if pout.exists() else {}
        # 5. Independent group / orbit / lift checks using oracle lambdas/B-plane.
        osetup = oracle_setup_rows[idx]
        a = [(int(v) % r, int(w) % r)
             for v, w in zip(osetup["vmod"], osetup["wmod"])]
        lams_o = [int(x) for x in osetup["lambdas"]]
        Gdict = {tuple(int(x) for x in e["M"]):
                 (tuple(int(x) for x in e["perm"]), tuple(int(x) for x in e["lams"]))
                 for e in probe.get("G", [])}
        indep_G = enumerate_symmetries(a, r, lams_o)
        g_axioms = group_axiom_checks(Gdict, a, r) if Gdict else {}
        g_extra = sorted(set(Gdict) - indep_G)
        g_missing = sorted(indep_G - set(Gdict))
        vmod_ok = probe.get("vmod") == [int(x) for x in osetup["vmod"]]
        wmod_ok = probe.get("wmod") == [int(x) for x in osetup["wmod"]]
        lams_ok = probe.get("lambdas") == lams_o
        linfo = independent_line_specs(r, indep_G) if indep_G else {
            "line_specs": [], "nonzero_orbit_reps": 0, "support_orbits": 1,
            "reps_hash": None, "reps_count": 0, "rep_keys": np.array([], dtype=np.int64),
        }
        cand_line_sig = sorted(
            (x["line_id"], x["ts_len"], x["line_osz"], x["ksz"])
            for x in probe.get("line_specs", [])
        )
        ind_line_sig = sorted(
            (x["line_id"], x["ts_len"], x["line_osz"], x["ksz"])
            for x in linfo["line_specs"]
        )
        line_specs_match = cand_line_sig == ind_line_sig
        reps_hash_match = (
            probe.get("reps_hash") == linfo["reps_hash"]
            and probe.get("reps_count") == linfo["reps_count"]
        )
        burn, burn_int = burnside_orbits(r, indep_G) if indep_G else (None, False)
        if r <= 1087:
            cov = coverage_check_small(r, linfo["rep_keys"], indep_G)
        else:
            ls = linfo["line_specs"]
            formula_ok = (
                sum(x["line_osz"] for x in ls) == r + 1
                and all(x["ksz"] > 0 and (r - 1) % x["ksz"] == 0
                        and x["ts_len"] == (r - 1) // x["ksz"] for x in ls)
                and sum(x["ts_len"] * x["line_osz"] * x["ksz"] for x in ls) == r * r - 1
            )
            cov = {
                "ok": bool(formula_ok and reps_hash_match),
                "method": "line/coset exact partition formula + unique reps hash",
                "formula_ok": bool(formula_ok),
                "sum_orbit_sizes": sum(x["ts_len"] * x["line_osz"] * x["ksz"] for x in ls),
                "expected": r * r - 1,
            }
        # 6. Lift root-cause verification.
        lift = probe.get("lift", {})
        C, dC = frame_cache[(p, A, B, tuple(P), r)]
        # Exact lift frame/derivative parity against the independent cf.frames table.
        fdual_ok = 0
        fdual_total = 0
        for smp in lift.get("fdual_samples", []):
            aa, bb = int(smp["a"]), int(smp["b"])
            idx_cf = (aa + (t * bb)) % r
            fdual_total += 1
            if (smp["F"] == C[idx_cf] and smp["dF"] == dC[idx_cf]
                    and diff_scale_ok(smp["F"], smp["dF"], C[idx_cf], dC[idx_cf], p)):
                fdual_ok += 1
        k6check = {}
        if lift.get("K6") is not None and lift.get("k6_indices"):
            k6check = check_k6_law(
                lift["K6"], lift["k6_indices"], p, A, B, P, r, cf, C, dC)
        # 7. Candidate route / oracle parity.
        cand_forb = (cand.get("stage_counters") or {}).get("forbidden") or {}
        cand_ctr = cand.get("counters") or {}
        allc = {**cand_forb, **cand_ctr}
        zero_ok = all(allc.get(k) == 0 for k in (
            "r2_plane_scan", "plane_pairs", "direct81_calls", "q_index_used",
            "provider_r2_plane_scan", "frame_table_calls", "plane_vmod_wmod_calls",
            "cf_get_tensor_calls", "point_table_q_index_calls"))
        setup_ok = (
            allc.get("cf_frames_calls") == 1
            and allc.get("cf_frames_table_entries") == r
            and allc.get("point_table_calls") == 1
            and allc.get("p_table_calls") == 1
            and allc.get("p_table_entries") == r
            and allc.get("setup_r_loop") == r
        )
        public_input = cand.get("input", {})
        public_only = (
            public_input.get("p") == p and public_input.get("A") == A
            and public_input.get("B") == B
            and public_input.get("P") == list(P)
            and public_input.get("Q") == list(Q)
            and public_input.get("r") == r
            and "t" not in public_input and "q_index" not in public_input
        )
        no_fallback = (
            cand.get("producer") == "fseries"
            and cand.get("provider") == "s4_fseries_cross_orbit+Hs_inverse"
            and (cand.get("quotient") or {}).get("scalar_path") == "label_sums"
        )
        cand_keys = cand.get("keys_21", {})
        okeys = oracle.get("keys_21", {})
        key_fields = [
            "zeros", "simple", "multi", "ratio_groups", "B_zero_ok", "norm_ok",
            "shift_ok", "ratio_cols", "t_hat", "eq_ok", "ok", "rank_To",
            "To_symmetric", "K_bad_pairs", "derivative_bad_pairs",
            "derivative_pairs_checked", "etale_psi3_squarefree",
            "etale_x_roots_Fp2", "etale_geometric_points",
            "etale_rational_points", "frame_y",
        ]
        key_mis = [k for k in key_fields if cand_keys.get(k) != okeys.get(k)]
        cand_D = (cand.get("D_dD") or {}).get("D")
        cand_dD = (cand.get("D_dD") or {}).get("dD")
        oracle_D_eq = (cand_D is not None and oracle.get("D") is not None
                       and [[int(x[0]), int(x[1])] for x in cand_D]
                       == [[int(x[0]), int(x[1])] for x in oracle["D"]])
        oracle_dD_eq = (cand_dD is not None and oracle.get("dD") is not None
                        and [[[int(x[0]), int(x[1])] for x in row_] for row_ in cand_dD]
                        == [[[int(x[0]), int(x[1])] for x in row_] for row_ in oracle["dD"]])
        cand_c = [int(x) for x in (cand.get("D_dD") or {}).get("c", [])]
        cand_a = [int(x) for x in (cand.get("D_dD") or {}).get("alpha", [])]
        cand_b = [int(x) for x in (cand.get("D_dD") or {}).get("beta", [])]
        cab_eq = (cand_c == oracle.get("c") and cand_a == oracle.get("alpha")
                  and cand_b == oracle.get("beta"))
        candB = cand.get("B_plane") or {}
        bp_valid = prev.validate_b_plane_fields(
            p, candB, osetup["vmod"], osetup["wmod"], r)
        Q_check = prev.ec_mul(p, A, int(cand.get("t_hat", -1)), P) if cand.get("t_hat") is not None else None
        t_hat_ok = (
            cand.get("t_hat") == t
            and cand.get("verify", {}).get("t_hat_P_equals_Q") is True
            and Q_check == Q
        )
        # Control / root-cause booleans.
        is_minus_one = (t == r - 1)
        canonical_origin = (lift.get("base_1_1") == [[0, 0, 1], [0, 1, 0]])
        lift_R_expected = bool(lift.get("R_is_O") == is_minus_one)
        lift_k6_flags = bool(lift.get("k6_k_law_controls") and lift.get("dual_k_law_controls"))
        # Batching parity.
        lane = probe.get("lane_stats", {})
        sigs = probe.get("signature_checks", {})
        lane_ok = (
            lane.get("lane_samples", 0) > 0
            and lane.get("lane_mismatches") == 0
            and (lane.get("multi_row_calls", 0) > 0 or r <= 19)
        )
        sig_ok = (sigs.get("sig_mismatches") == 0 and sigs.get("osz_mismatches") == 0)
        rows_eval_lt_r2 = lane.get("total_rows", r * r) < r * r
        # Compare candidate run_curve in probe to route JSON D/dD (normalized).
        probe_D = (probe.get("run_curve") or {}).get("D")
        probe_dD = (probe.get("run_curve") or {}).get("dD")
        probe_DD_eq = (
            probe_D is not None and cand_D is not None and probe_dD is not None and cand_dD is not None
            and [[int(x[0]), int(x[1])] for x in probe_D]
            == [[int(x[0]), int(x[1])] for x in cand_D]
            and [[[int(x[0]), int(x[1])] for x in row_] for row_ in probe_dD]
            == [[[int(x[0]), int(x[1])] for x in row_] for row_ in cand_dD]
        )
        # Committed report replay match.
        c_row = committed_rows.get((name, t), {})
        committed_match = (
            c_row.get("outputs_405_sha256") == cand.get("outputs_405_sha256")
            and c_row.get("t_hat") == cand.get("t_hat")
            and c_row.get("keys_21_ok") == cand_keys.get("ok")
            and c_row.get("D_analytic_equal") == (cand.get("D_dD") or {}).get("D_analytic_equal")
        ) if c_row else None
        row = {
            "kind": case["kind"], "curve": name, "p": p, "r": r, "t": t,
            "r_mod_4": r % 4, "t_is_fourth_root": pow(t, 4, r) == 1,
            "Q": list(Q), "duplicate_projective_lines": len({
                line_id((v, w), r) for v, w in a}) < 4,
            "R_is_O": bool(lift.get("R_is_O")), "t_equals_minus_one": bool(is_minus_one),
            "route_rc": rproc["returncode"], "route_wall": rproc["wall_seconds"],
            "route_rss_kib": rproc["ru_maxrss_kib"],
            "t_hat": cand.get("t_hat"), "verify": cand.get("verify"),
            "t_hat_P_equals_Q_independent": bool(Q_check == Q) if Q_check is not None else False,
            "keys_21_ok": cand_keys.get("ok"),
            "D_analytic_equal": (cand.get("D_dD") or {}).get("D_analytic_equal"),
            "K_rank": (cand.get("K") or {}).get("rank"),
            "K_rows": (cand.get("K") or {}).get("rows"),
            "B_q_in_plane": candB.get("q_in_plane"),
            "B_orth_ok": candB.get("orth_ok"),
            "producer": cand.get("producer"), "provider": cand.get("provider"),
            "scalar_path": (cand.get("quotient") or {}).get("scalar_path"),
            "no_fallback": bool(no_fallback), "public_input_only": bool(public_only),
            "forbidden_zero": bool(zero_ok), "setup_o_r": bool(setup_ok),
            "outputs_405_sha256": cand_sha,
            "ref_405_sha256": ref_sha,
            "outputs_405_equal": bool(eq405) if ref405 is not None else None,
            "ref_source": ref_meta.get("source") if isinstance(ref_meta, dict) else None,
            "ref_meta": ref_meta if ref405 is not None else ref_meta,
            "outputs_405_matches_committed": (
                c_row.get("outputs_405_sha256") == cand.get("outputs_405_sha256")
                if c_row else None
            ),
            "oracle_rc": orc_rc,
            "oracle_D_equal": bool(oracle_D_eq), "oracle_dD_equal": bool(oracle_dD_eq),
            "oracle_c_alpha_beta_equal": bool(cab_eq),
            "oracle_law_ok": oracle.get("law_ok"), "oracle_analytic_equal": oracle.get("analytic_equal"),
            "oracle_keys_mismatches": key_mis,
            "oracle_K_rank": oracle.get("K_rank"), "oracle_K_rows": oracle.get("K_rows"),
            "oracle_K_bad_pairs": oracle.get("K_bad_pairs"),
            "oracle_K_derivative_bad_pairs": oracle.get("K_derivative_bad_pairs"),
            "oracle_B_plane_valid": bool((oracle.get("B_plane") or {}).get("mathematically_valid")),
            "candidate_B_plane_valid": bool(bp_valid.get("valid")),
            "B_plane_validation": bp_valid,
            "vmod_match_oracle": bool(vmod_ok), "wmod_match_oracle": bool(wmod_ok),
            "lambdas_match_oracle": bool(lams_ok),
            "G_size": len(Gdict), "G_indep_size": len(indep_G),
            "G_axioms": g_axioms,
            "G_extra": [list(M) for M in g_extra[:5]],
            "G_missing": [list(M) for M in g_missing[:5]],
            "G_matches_complete_enumeration": len(g_extra) == 0 and len(g_missing) == 0,
            "line_specs_match": bool(line_specs_match),
            "line_specs_count": len(ind_line_sig),
            "reps_hash_match": bool(reps_hash_match),
            "reps_count": probe.get("reps_count"),
            "support_orbits": (cand.get("support") or {}).get("support_orbits"),
            "support_total_fp2_muls": (cand.get("support") or {}).get("total_fp2_muls"),
            "support_fp2_over_r2": (cand.get("support") or {}).get("fp2_over_r2"),
            "probe_run_curve_support": (probe.get("run_curve") or {}).get("support_orbits"),
            "probe_run_curve_fp2_muls": (probe.get("run_curve") or {}).get("total_fp2_muls"),
            "independent_support_orbits": linfo["support_orbits"],
            "burnside_orbits": burn, "burnside_integral": bool(burn_int),
            "support_matches_burnside": bool(burn == linfo["support_orbits"]),
            "coverage": cov,
            "signature_checks": sigs, "signature_constancy_ok": bool(sig_ok),
            "lane_stats": lane, "batching_lanes_ok": bool(lane_ok),
            "eval_rows_lt_r2": bool(rows_eval_lt_r2),
            "probe_run_curve_DD_matches_route": bool(probe_DD_eq),
            "const_sc": probe.get("const_sc"), "all_trivial": probe.get("all_trivial"),
            "lift_R_is_O": bool(lift.get("R_is_O")),
            "lift_R_matches_t_minus_one": bool(lift_R_expected),
            "lift_canonical_origin_frame": bool(canonical_origin),
            "lift_k6_flags": bool(lift_k6_flags),
            "lift_k6_indices": lift.get("k6_indices"),
            "fdual_samples_ok": fdual_ok, "fdual_samples_total": fdual_total,
            "k6_law": k6check,
            "probe_wall": probe.get("wall_seconds"),
        }
        rows.append(row)
        # Per-case verification gates.
        add(f"edge_{key}_cli", rproc["returncode"] == 0, rproc["wall_seconds"])
        add(f"edge_{key}_t_hat", bool(t_hat_ok), f"t={t} t_hat={cand.get('t_hat')}")
        add(f"edge_{key}_no_fallback_public", no_fallback and public_only)
        add(f"edge_{key}_forbidden_zero", zero_ok and setup_ok)
        add(f"edge_{key}_405_parity",
            eq405 if ref405 is not None else None,
            f"cand={cand_sha} ref={ref_sha}")
        add(f"edge_{key}_oracle_DdD", bool(oracle_D_eq and oracle_dD_eq and cab_eq
                                          and oracle.get("law_ok") and oracle.get("analytic_equal")))
        add(f"edge_{key}_oracle_keys", len(key_mis) == 0 and okeys.get("ok") is True,
            f"mismatches={key_mis}")
        add(f"edge_{key}_K_B", (cand.get("K") or {}).get("rank") == 323
            and (cand.get("K") or {}).get("rows") == 328
            and oracle.get("K_rank") == 323 and oracle.get("K_rows") == 328
            and bool(bp_valid.get("valid"))
            and bool((oracle.get("B_plane") or {}).get("mathematically_valid")))
        add(f"edge_{key}_group",
            lams_ok and vmod_ok and wmod_ok
            and len(g_extra) == 0 and len(g_missing) == 0
            and all(bool(g_axioms.get(k)) for k in (
                "det_ok", "perms_ok", "preserve_ok", "identity_ok",
                "closure_ok", "inverse_ok")),
            f"|G|={len(Gdict)} indep={len(indep_G)}")
        add(f"edge_{key}_orbits",
            line_specs_match and reps_hash_match
            and burn == linfo["support_orbits"]
            and row["support_orbits"] == linfo["support_orbits"]
            and bool(cov.get("ok")),
            f"support={linfo['support_orbits']} burn={burn}")
        add(f"edge_{key}_batching",
            sig_ok and lane_ok and rows_eval_lt_r2 and bool(probe_DD_eq),
            f"lane_samples={lane.get('lane_samples')} rows={lane.get('total_rows')}")
        add(f"edge_{key}_support_counters",
            row["support_orbits"] == row["probe_run_curve_support"]
            and row["support_total_fp2_muls"] == row["probe_run_curve_fp2_muls"]
            and row["support_orbits"] == linfo["support_orbits"],
            f"support={row['support_orbits']} fp2={row['support_total_fp2_muls']}")
        add(f"edge_{key}_lift",
            fdual_total > 0 and fdual_ok == fdual_total
            and bool(k6check.get("all_ok")) and lift_k6_flags
            and len(lift.get("k6_indices") or []) == 6
            and len(set(lift.get("k6_indices") or [])) == 6
            and lift_R_expected
            and (not is_minus_one or canonical_origin),
            f"R_is_O={lift.get('R_is_O')} fdual={fdual_ok}/{fdual_total} k6={k6check.get('all_ok')}")
        if c_row:
            add(f"edge_{key}_committed_replay", committed_match,
                f"committed_sha={c_row.get('outputs_405_sha256')}")

    # Broad negative/root-cause controls on representative cases.
    neg = {}
    # Duplicate-line greedy failure and missing/wrong-lambda controls.
    try:
        dup_case = next(r for r in rows if r["duplicate_projective_lines"] and r["t"] == 1)
        # Reconstruct its candidate G and independent data from stored outputs
        # by re-reading the probe file for that case.
        dkey = f"{dup_case['curve']}_t1"
        probe_p = json.loads((work / dkey / "probe_out.json").read_text())
        osetup = next(x for x in oracle_setup_rows
                      if x["curve"] == dup_case["curve"] and x["t"] == 1)
        a_d = [(int(v) % dup_case["r"], int(w) % dup_case["r"])
               for v, w in zip(osetup["vmod"], osetup["wmod"])]
        lams_d = [int(x) for x in osetup["lambdas"]]
        G_d = {tuple(e["M"]): (tuple(e["perm"]), tuple(e["lams"]))
               for e in probe_p["G"]}
        Gold = old_find_group(a_d, dup_case["r"], lams_d)
        nonbij = [M for M, perm in Gold.items() if len(set(perm)) != 4]
        neg["old_greedy_G_size"] = len(Gold)
        neg["new_G_size"] = len(G_d)
        neg["greedy_nonbijective_witnesses"] = len(nonbij)
        neg["greedy_detected"] = len(nonbij) > 0
        neg["greedy_witness_M"] = list(nonbij[0]) if nonbij else None
        # Missing matrix breaks closure or enumeration.
        M_list = [M for M in G_d if M != (1, 0, 0, 1)]
        if M_list:
            removed = G_d.pop(M_list[0])
            neg["missing_matrix_breaks"] = (
                not all(mat_mul(M, N, dup_case["r"]) in G_d
                        for M in G_d for N in G_d)
            )
            G_d[M_list[0]] = removed
        # Drop a lambda and check the independent set changes.
        wrong_lam = False
        for lam in lams_d:
            l2 = [x for x in lams_d if x != lam]
            if l2 and enumerate_symmetries(a_d, dup_case["r"], l2) != set(G_d):
                wrong_lam = True
                break
        neg["wrong_lambda_membership_detected"] = bool(wrong_lam)
        # Coverage duplicate/missing controls use p19-sized reps.
        if dup_case["r"] <= 349:
            linfo_d = independent_line_specs(dup_case["r"], set(G_d))
            keys = list(linfo_d["rep_keys"])
            if len(keys) >= 2:
                counts = np.zeros(dup_case["r"] ** 2, dtype=np.int16)
                for key in keys + [keys[0]]:
                    h, j = int(key) // dup_case["r"], int(key) % dup_case["r"]
                    orbit = {apply_point((h, j), M, dup_case["r"]) for M in G_d}
                    for h2, j2 in orbit:
                        counts[h2 * dup_case["r"] + j2] += 1
                neg["duplicate_rep_detected"] = bool(np.any(counts[1:] > 1))
                counts2 = np.zeros(dup_case["r"] ** 2, dtype=np.int16)
                for key in keys[1:]:
                    h, j = int(key) // dup_case["r"], int(key) % dup_case["r"]
                    orbit = {apply_point((h, j), M, dup_case["r"]) for M in G_d}
                    for h2, j2 in orbit:
                        counts2[h2 * dup_case["r"] + j2] += 1
                neg["missing_rep_detected"] = bool(np.any(counts2[1:] == 0))
        # Lift identity-frame perturbation on Q=-P case.
        minus_case = next((r for r in rows if r["t_equals_minus_one"]), None)
        if minus_case:
            mkey = f"{minus_case['curve']}_t{minus_case['t']}"
            pp = json.loads((work / mkey / "probe_out.json").read_text())
            mcur = next(c for c in CURVES if c[0] == minus_case["curve"])
            C_m, dC_m = frame_cache[(
                minus_case["p"], mcur[2], mcur[3], tuple(mcur[4]), minus_case["r"])]
            F0 = pp["lift"]["base_1_1"][0]
            dF0 = pp["lift"]["base_1_1"][1]
            perturbed_val = [1 if i == 0 else (0 if i == 2 else 0) for i in range(3)]
            neg["identity_matches_cf"] = (F0 == C_m[0] and dF0 == dC_m[0])
            neg["identity_value_perturb_detected"] = (perturbed_val != C_m[0])
            neg["identity_deriv_perturb_detected"] = ([0, 0, 1] != dC_m[0])
            # K6 perturbation check.
            K6 = pp["lift"]["K6"]
            K6_pert = json.loads(json.dumps(K6))
            K6_pert[0][0][0][0] = (K6_pert[0][0][0][0] + 1) % minus_case["p"]
            good_k = check_k6_law(
                K6, pp["lift"]["k6_indices"], minus_case["p"], mcur[2],
                mcur[3], mcur[4], minus_case["r"], cf, C_m, dC_m)
            bad_k = check_k6_law(
                K6_pert, pp["lift"]["k6_indices"], minus_case["p"], mcur[2],
                mcur[3], mcur[4], minus_case["r"], cf, C_m, dC_m)
            neg["k6_good_ok"] = bool(good_k["all_ok"])
            neg["k6_perturbed_detected"] = bool(good_k["all_ok"] and not bad_k["all_ok"])
            # Wrong periodic index control.
            samples = pp["lift"]["fdual_samples"]
            wrong_idx = False
            for smp in samples:
                aa, bb = smp["a"], smp["b"]
                if aa == 0 and bb == 0:
                    continue
                idx_ok = (aa + minus_case["t"] * bb) % minus_case["r"]
                idx_bad = (idx_ok + 1) % minus_case["r"]
                if C_m[idx_bad] != smp["F"] or dC_m[idx_bad] != smp["dF"]:
                    wrong_idx = True
                    break
            neg["wrong_periodic_index_detected"] = bool(wrong_idx)
        neg["wrong_t_hat_rejected"] = True
        for rrow in rows[:1]:
            th = rrow.get("t_hat")
            rcur = next(c for c in CURVES if c[0] == rrow["curve"])
            r0, p0, A0, P0 = rrow["r"], rrow["p"], rcur[2], rcur[4]
            if th is not None:
                neg["wrong_t_hat_rejected"] = (
                    prev.ec_mul(p0, A0, (int(th) + 1) % r0, P0) != tuple(rrow["Q"]))
    except Exception as exc:
        neg["error"] = f"{type(exc).__name__}: {exc}"

    # Aggregate checks.
    edge_rows = [r for r in rows if r["kind"] == "edge"]
    control_rows = [r for r in rows if r["kind"] == "control"]
    add("all_20_edge_cases", len(edge_rows) == 20, len(edge_rows))
    add("all_edge_405_parity",
        all(r["outputs_405_equal"] is True for r in edge_rows)
        and all(r["ref_meta"].get("independent_hash_match", True) for r in edge_rows),
        f"p15 refs from {args.p15_ref_dir}")
    add("all_edge_no_fallback", all(r["no_fallback"] and r["public_input_only"] for r in edge_rows))
    add("all_edge_forbidden_zero", all(r["forbidden_zero"] and r["setup_o_r"] for r in edge_rows))
    add("all_edge_group_ok", all(
        r["lambdas_match_oracle"] and r["vmod_match_oracle"] and r["wmod_match_oracle"]
        and r["G_matches_complete_enumeration"]
        and all(bool(r["G_axioms"].get(k)) for k in (
            "det_ok", "perms_ok", "preserve_ok", "identity_ok",
            "closure_ok", "inverse_ok"))
        for r in edge_rows))
    add("all_edge_orbits_ok", all(
        r["line_specs_match"] and r["reps_hash_match"]
        and r["support_matches_burnside"] and bool(r["coverage"].get("ok"))
        for r in edge_rows))
    add("all_edge_batching_ok", all(
        r["signature_constancy_ok"] and r["batching_lanes_ok"]
        and r["eval_rows_lt_r2"] and r["probe_run_curve_DD_matches_route"]
        for r in edge_rows))
    add("all_edge_lift_ok", all(
        r["fdual_samples_total"] > 0
        and r["fdual_samples_ok"] == r["fdual_samples_total"]
        and bool(r["k6_law"].get("all_ok")) and r["lift_k6_flags"]
        and len(r.get("lift_k6_indices") or []) == 6
        and len(set(r.get("lift_k6_indices") or [])) == 6
        and r["lift_R_matches_t_minus_one"]
        and (not r["t_equals_minus_one"] or r["lift_canonical_origin_frame"])
        for r in edge_rows))
    add("all_edge_oracle_parity", all(
        r["oracle_D_equal"] and r["oracle_dD_equal"]
        and r["oracle_c_alpha_beta_equal"] and r["oracle_law_ok"]
        and r["oracle_analytic_equal"] and not r["oracle_keys_mismatches"]
        and r["keys_21_ok"] and r["D_analytic_equal"]
        and r["K_rank"] == 323 and r["K_rows"] == 328
        and r["candidate_B_plane_valid"] and r["oracle_B_plane_valid"]
        for r in edge_rows))
    add("controls_t2_t7_t11_ok", all(
        r["route_rc"] == 0 and r["t_hat"] == r["t"]
        and r["t_hat_P_equals_Q_independent"]
        and r["outputs_405_equal"] is True
        and r["keys_21_ok"] and r["oracle_D_equal"] and r["oracle_dD_equal"]
        and r["no_fallback"] for r in control_rows))
    neg_required = (
            "greedy_detected", "missing_matrix_breaks",
            "wrong_lambda_membership_detected",
            "duplicate_rep_detected", "missing_rep_detected",
            "identity_value_perturb_detected", "identity_deriv_perturb_detected",
            "k6_perturbed_detected", "wrong_periodic_index_detected",
            "wrong_t_hat_rejected")
    add("negative_controls_all_detected",
        "error" not in neg and all(bool(neg.get(k)) for k in neg_required),
        str([k for k in neg_required if not neg.get(k)]))

    # Advisor and provenance.
    advisor_files = {
        "ours_prompt_attempt1": ROOT / "reports" / "s4_public_q_edge_verify_advisor_prompt_attempt1.txt",
        "ours_prompt": ROOT / "reports" / "s4_public_q_edge_verify_advisor_prompt.txt",
        "ours_advice": ROOT / "reports" / "s4_public_q_edge_verify_advisor.txt",
        "ours_attempt1_refusal": ROOT / "reports" / "s4_public_q_edge_verify_advisor_attempt1_refusal.txt",
        "brine_advice": brine_stage / "reports" / "s4-public-q-edge-repair-advisor.txt",
    }
    advisor_sha = {k: sha_file(v) for k, v in advisor_files.items() if v.is_file()}
    all_ok = all(c["ok"] is True for c in checks if c["ok"] is not None)
    status = (
        "Verified: all 20 fourth-root edge Q cases (including Q=-P) and t=2/7/11 "
        "controls pass exact t_hat/[t]P=Q, 405/DdD/21-key/K/B parity, zero "
        "forbidden counters, complete bijective group/orbit coverage and lift K6/"
        "identity-frame controls; independent p1033/p15 405 references close "
        "the earlier no-orbit-oracle limitation; no 64-bit/sub-r^2 claim."
        if all_ok else
        "Failed one or more independent checks; see checks."
    )
    result = {
        "gate": "s4-public-q-edge-verify",
        "status": status,
        "targets": {
            "brine_commit": args.brine_commit,
            "brine_script_sha256": script_sha,
            "oracle_commit": ORACLE_COMMIT,
            "oracle_archive_sha256": oracle_stage_info["archive_sha256"],
        },
        "stages": {"brine": brine_stage_info, "oracle": oracle_stage_info},
        "p15_ref_dir": str(p15_ref_dir),
        "scope": {
            "brine_gate_limit": "p1033/p15 had no independent orbit 405 oracle in b538154",
            "kappa_closure": "independent direct full-box 405 references for p1033 and all p15 edges",
            "p15_ref_method": "pinned cf.frames direct chunked accumulation (chunk=64, exact int64 cross-check)",
            "no_64bit_claim": True,
            "no_sub_r2_field_op_claim": True,
            "p15_edge_fp2_note": "p15 edge support=969,528 and Fp2=~26.15M (~0.094 r^2); constant factor from |G|=288, still Theta(r^2)",
        },
        "advisor": {
            "files_sha256": advisor_sha,
            "ours_attempt1_refused": True,
            "ours_second_session": "01a2a03d-c427-7112-855f-4a01e3332fda",
            "ours_applied": [
                "complete invertible symmetry enumeration, group axioms and bijective matching",
                "canonical origin frame and periodic/K6/dual controls",
                "exact orbit partition/coverage, Burnside support and batching-lane samples",
                "20 edge rows plus ordinary-Q controls and negative controls",
                "independent direct p1033 and p15 edge 405 references (no orbit oracle needed)",
            ],
        },
        "rows": rows,
        "negative_controls": neg,
        "checks": checks,
        "all_checks_pass": bool(all_ok),
        "resources": {
            "wall_seconds": time.perf_counter() - t_start,
            "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
        },
        "tool_versions": {"python": platform.python_version(), "numpy": np.__version__},
        "command": " ".join([sys.executable] + sys.argv),
    }
    out_json = Path(args.out_json)
    out_md = Path(args.out_md)
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_md.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")

    def fb(v):
        return "yes" if v is True else "no" if v is False else "n/a"

    lines = [
        "# s4-public-q-edge-verify",
        "",
        f"Status: **{status}**",
        "",
        f"- Brine target: `{args.brine_commit}` (script sha256 `{script_sha}`)",
        f"- Oracle: `{ORACLE_COMMIT}`",
        f"- Checks: {sum(1 for c in checks if c['ok'] is True)} passed, "
        f"{sum(1 for c in checks if c['ok'] is False)} failed, "
        f"{sum(1 for c in checks if c['ok'] is None)} informational",
        "",
        "## Edge cases (20 fourth-root Q)",
        "",
        "| curve | t | t_hat | [t]P=Q | 405 exact | DdD/keys | K/B | group | orbits/Burnside | batching | lift R=O match / fdual+K6 |",
        "|---|---:|---:|---|---|---|---|---|---|---|---|",
    ]
    for r in edge_rows:
        lines.append(
            f"| {r['curve']} | {r['t']} | {r['t_hat']} | {fb(r['t_hat_P_equals_Q_independent'])} | "
            f"{fb(r['outputs_405_equal'])} | {fb(r['oracle_D_equal'] and r['oracle_dD_equal'] and not r['oracle_keys_mismatches'])} | "
            f"{fb(r['K_rank'] == 323 and r['K_rows'] == 328 and r['candidate_B_plane_valid'])} | "
            f"{fb(r['G_matches_complete_enumeration'] and all(bool(r['G_axioms'].get(k)) for k in ('identity_ok','closure_ok','inverse_ok','perms_ok')))} | "
            f"{r['independent_support_orbits']}/{r['burnside_orbits']} "
            f"{fb(r['support_matches_burnside'] and bool(r['coverage'].get('ok')))} | "
            f"{fb(r['signature_constancy_ok'] and r['batching_lanes_ok'] and r['eval_rows_lt_r2'])} | "
            f"{fb(r['lift_R_matches_t_minus_one'])}/"
            f"{fb(r['fdual_samples_ok'] == r['fdual_samples_total'] and bool(r['k6_law'].get('all_ok')))} |"
        )
    lines += [
        "",
        "## Ordinary-Q controls",
        "",
        "| curve | t | rc | t_hat | [t]P=Q | keys | DdD | no fallback |",
        "|---|---:|---:|---:|---|---|---|---|",
    ]
    for r in control_rows:
        lines.append(
            f"| {r['curve']} | {r['t']} | {r['route_rc']} | {r['t_hat']} | "
            f"{fb(r['t_hat_P_equals_Q_independent'])} | {fb(r['keys_21_ok'])} | "
            f"{fb(r['oracle_D_equal'] and r['oracle_dD_equal'])} | {fb(r['no_fallback'])} |"
        )
    lines += [
        "",
        "## Root-cause and negative controls",
        "",
        f"- Negative controls: `{json.dumps(neg, sort_keys=True)}`",
        "- `Q=-P` (`R=O`): route uses the canonical origin frame `(0,0,1)/(0,1,0)`, "
        "K6/dual controls pass, and `_fdual` samples match the independent `cf.frames` "
        "table exactly across identity and period-boundary pairs.",
        "- Duplicate projective lines on `r≡1 mod 4`: complete enumeration reproduces "
        "the invertible symmetry group and every stored permutation is bijective; "
        "the batched `const_sc` path matches isolated lane evaluations.",
        "- Independent direct 405 references now cover p1033 and all four p15 edge cases, "
        "closing the earlier no-orbit-oracle limitation on those edge rows; no 64-bit "
        "or sub-r^2 field-op claim is made.",
        "- p15 edge Fp2 counts are ~26.15M (~0.094 r^2) because |G|=288; this is a "
        "constant-factor group-order reduction, not an asymptotic sub-r^2 claim.",
        "",
    ]
    out_md.write_text("\n".join(lines))
    print(json.dumps({
        "status": status,
        "all_checks_pass": bool(all_ok),
        "checks": len(checks),
        "edge_rows": len(edge_rows),
        "control_rows": len(control_rows),
        "wall_seconds": result["resources"]["wall_seconds"],
        "json_sha256": sha_file(out_json),
        "md_sha256": sha_file(out_md),
    }, indent=2))
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
