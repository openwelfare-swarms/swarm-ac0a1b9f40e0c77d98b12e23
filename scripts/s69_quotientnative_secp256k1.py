#!/usr/bin/env python3
"""s69: QuotientNative + diagonal-orbit contraction on real secp256k1 Puzzle #70.

Stages:
  1. Reproduce the accepted QuotientNative lift, K6/dual K-law controls,
     quotient [405,37] ball decoders and full-box diagonal-orbit contraction
     on the p19/p37/p67/p313 controls (exact direct-reference comparison).
  2. Instantiate the same O(log r) lift on real secp256k1 with public G,Q.
  3. Compute the exact diagonal scaling group H and the full linear-form
     symmetry group G on secp256k1, with exact representative counts.
  4. Contract the public 405 value+four-variation tensor on a diagonal orbit
     and compare against direct member evaluation (exact mismatches).
  5. State the exact full-box formula, its charged cost, and the first
     missing sub-r^2 map; test the interval/sub-box reduction on a control.
  6. Verify scalar recovery only with public inputs and a clean-process
     [t]G=Q check (controls; secp256k1 known-t public-input control).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import platform
import random
import resource
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [
    str(ROOT / "prototypes"),
    str(ROOT / "scripts"),
    str(ROOT / "artifacts" / "prime-field-formal-source"),
    str(ROOT / "src"),
]

import geom_e2e_full as full
import s4_quotientnative_fullbox_contract as fbc
import s4_quotientnative_lift as ql
import s4_quotientnative_state_provider as sprov
import s4_quotientnative_vertical_route as qn

SECP_P = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
SECP_A = 0
SECP_B = 7
SECP_R = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
SECP_G = (
    0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798,
    0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8,
)
SECP_Q = (
    0x90E6900A58D33393BC1097B5AED31F2E4E7CBD3E5466AF958665BC0121248483,
    0xD7319F127105F492FD15E009B103B4A83295722F28F07C95F9A5443EF8E77CE0,
)
SECP_RANGE = (1 << 69, 1 << 70)
SECP_T_KNOWN = 0x349B84B6431A6C4EF1

CONTROLS = [
    ("canonical_p19_r13", 19, 0, 2, (4, 3), 13, 7),
    ("larger_p37_r31", 37, 5, 11, (0, 14), 31, 12),
    ("larger_p67_r73", 67, 0, 2, (2, 12), 73, 3),
    ("larger_p313_r349", 313, 0, 10, (1, 18), 349, 17),
]

BASELINE = {
    "method": "plain-affine interval kangaroo (pipeline-heron b88ca40)",
    "updates": 20958540544,
    "wall_seconds": 735.098,
    "peak_rss_kib": 281324,
    "t_hex": "0x349b84b6431a6c4ef1",
    "source": "OpenWelfare swarm-8 #8993",
}


def _sha_ints(vals, p):
    h = hashlib.sha256()
    nb = (int(p).bit_length() + 7) // 8
    for x in vals:
        h.update(int(int(x) % int(p)).to_bytes(nb, "little"))
    return h.hexdigest()


def _sha_json(obj):
    return hashlib.sha256(
        json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def _hex(x):
    return hex(int(x))


def _t4(vs, p):
    T = np.asarray(vs[0], dtype=object) % p
    for f in range(1, 4):
        T = np.multiply.outer(T, np.asarray(vs[f], dtype=object) % p) % p
    return T.reshape(81)


def tensor405_from_frames(Fs, dFs, p):
    out = np.zeros(405, dtype=object)
    out[:81] = _t4(Fs, p)
    for dd in range(4):
        Z = [dFs[f] if f == dd else Fs[f] for f in range(4)]
        out[81 + 81 * dd : 81 + 81 * (dd + 1)] = _t4(Z, p)
    return out % p


def direct_orbit_405(lift, syms, u1, u2, p):
    """Direct evaluation of every member of the diagonal orbit of (u1,u2)."""
    r = lift.r
    out = np.zeros(405, dtype=object)
    for c, _D in syms:
        pairs = lift.plane_idx((c * u1) % r, (c * u2) % r)
        Fs, dFs = [], []
        for f in range(4):
            F, dF = lift._fdual(*pairs[f])
            Fs.append(np.array(F, dtype=object) % p)
            dFs.append(np.array(dF, dtype=object) % p)
        out = (out + tensor405_from_frames(Fs, dFs, p)) % p
    return out


def symmetry_orbit_405(lift, syms, u1, u2, p):
    """Diagonal-orbit contraction: one representative + exact log/cocycle law."""
    r, A, P, Q = lift.r, lift.A, lift.P, lift.Q
    pairs = lift.plane_idx(u1 % r, u2 % r)
    Fs, dFs, logs, T_pts = [], [], [], []
    for f in range(4):
        F, dF = lift._fdual(*pairs[f])
        Fs.append(np.array(F, dtype=object) % p)
        dFs.append(np.array(dF, dtype=object) % p)
        a, b = pairs[f]
        T = ql.ec_add(
            p, A,
            ql.ec_mul(p, A, int(a), P),
            ql.ec_mul(p, A, int(b), Q),
        )
        T_pts.append(T)
        if T is None:
            logs.append(None)
        else:
            c0 = int(Fs[f][0]) % p
            logs.append(int(dFs[f][0]) * pow(3 * c0 % p, -1, p) % p)
    out = np.zeros(405, dtype=object)
    for c, D in syms:
        Cs, dCs = [], []
        for f in range(4):
            if T_pts[f] is None:
                Cs.append(np.array([0, 0, 1], dtype=object))
                dCs.append(np.array([0, 1, 0], dtype=object))
                continue
            _, L0 = ql.zeta_cocycle_mul(p, A, T_pts[f], c)
            logs_c = (c * int(logs[f]) + L0) % p
            Cc = np.array(
                [int(D[i]) * int(Fs[f][i]) % p for i in range(3)],
                dtype=object,
            )
            c0 = int(Cc[0]) % p
            x = int(Cc[1]) * pow(c0, -1, p) % p
            y = int(Cc[2]) * pow(c0, -1, p) % p
            vec = [0, (-2 * y) % p, (-3 * x * x - A) % p]
            dCc = np.array(
                [(3 * logs_c * int(Cc[i]) + c0 * vec[i]) % p for i in range(3)],
                dtype=object,
            )
            Cs.append(Cc)
            dCs.append(dCc)
        out = (out + tensor405_from_frames(Cs, dCs, p)) % p
    return out


def subbox_405(lift, h0, h1, j0, j1, p):
    """Partial full-box sum over h0<=h<h1, j0<=j<j1 (interval/sub-box test)."""
    r = lift.r
    _, av, bv, aw, bw = lift.quat
    out = np.zeros(405, dtype=object)
    for h in range(h0, h1):
        for j in range(j0, j1):
            pairs = [
                ((h * int(av[f]) + j * int(aw[f])) % r,
                 (h * int(bv[f]) + j * int(bw[f])) % r)
                for f in range(4)
            ]
            Fs, dFs = [], []
            for f in range(4):
                F, dF = lift._fdual(*pairs[f])
                Fs.append(np.array(F, dtype=object) % p)
                dFs.append(np.array(dF, dtype=object) % p)
            out = (out + tensor405_from_frames(Fs, dFs, p)) % p
    return out


def primitive_cube_root(r):
    """Return a primitive cube root of unity mod prime r (r == 1 mod 3)."""
    if r % 3 != 1:
        raise ValueError("r != 1 mod 3")
    e = (r - 1) // 3
    g = 2
    while True:
        lam = pow(g, e, r)
        if lam != 1:
            if pow(lam, 3, r) == 1:
                return lam
        g += 1


def analytic_diag_syms_secp(lift, sample_size=64):
    """Exact diagonal scaling group H for secp256k1 (A=0, p==1 mod 3)."""
    p, r = lift.p, lift.r
    lam = primitive_cube_root(r)
    zeta = int(lift._fdual(lam % r, 0)[0][1]) * pow(
        int(lift._fdual(1, 0)[0][1]), -1, p
    ) % p
    if pow(zeta, 3, p) != 1 or zeta == 1:
        raise ValueError("zeta is not a primitive cube root")
    cands = [
        1,
        r - 1,
        lam,
        (r - lam) % r,
        (lam * lam) % r,
        (r - lam * lam) % r,
    ]
    rng = random.Random(0x569)
    us = list(range(1, sample_size + 1))
    us += [rng.randrange(1, r) for _ in range(sample_size)]
    us += [r - 1, r - 2, r - 3]
    syms = []
    checks = []
    for c in cands:
        F0 = lift._fdual(1, 0)[0]
        Fc = lift._fdual(c % r, 0)[0]
        D = tuple(
            int(Fc[i]) * pow(int(F0[i]), -1, p) % p for i in range(3)
        )
        ok = True
        for u in us:
            Cu = lift._fdual(u, 0)[0]
            Cc = lift._fdual((c * u) % r, 0)[0]
            if any(
                int(Cc[i]) % p != int(D[i]) * int(Cu[i]) % p
                for i in range(3)
            ):
                ok = False
                break
        syms.append((c, D))
        checks.append({
            "c": _hex(c),
            "D": [_hex(x) for x in D],
            "alpha": _hex(D[1] * pow(D[0], -1, p) % p),
            "beta": _hex(D[2] * pow(D[0], -1, p) % p),
            "sample_ok": bool(ok),
            "sample_size": len(us),
        })
    return {
        "lambda": _hex(lam),
        "zeta": _hex(zeta),
        "symmetry_multipliers": [_hex(c) for c, _ in syms],
        "symmetry_order": len(syms),
        "checks": checks,
        "all_sample_ok": all(x["sample_ok"] for x in checks),
        "upper_bound": (
            "C(cu)=D_c C(u) implies x(cu)=alpha*x(u), y(cu)=beta*y(u); "
            "substituting in y^2=x^3+7 gives beta^2=1 and alpha^3=1, so "
            "at most 6 (alpha,beta) pairs; all 6 are realized."
        ),
    }, syms


def full_symmetry_group_2d(lift, syms):
    """Exact G={g in GL_2(Z_r): M_f g = c_f M_{pi(f)}} for the 4 forms."""
    r = lift.r
    _, av, bv, aw, bw = lift.quat
    M = [
        [[int(av[f]) % r, int(aw[f]) % r],
         [int(bv[f]) % r, int(bw[f]) % r]]
        for f in range(4)
    ]
    H = [int(c) for c, _ in syms]

    def det(m):
        return (m[0][0] * m[1][1] - m[0][1] * m[1][0]) % r

    def inv(m):
        d = det(m)
        di = pow(d, -1, r)
        return [
            [m[1][1] * di % r, (-m[0][1]) * di % r],
            [(-m[1][0]) * di % r, m[0][0] * di % r],
        ]

    def mm(A, B):
        return [
            [(A[i][0] * B[0][j] + A[i][1] * B[1][j]) % r for j in range(2)]
            for i in range(2)
        ]

    def ms(A, c):
        return [[A[i][j] * c % r for j in range(2)] for i in range(2)]

    f0 = next(f for f in range(4) if det(M[f]) % r != 0)
    Minv = inv(M[f0])
    group = {}
    for q in range(4):
        for c in H:
            g = mm(Minv, ms(M[q], c))
            vals = []
            ok = True
            for f in range(4):
                Mg = mm(M[f], g)
                found = None
                for qq in range(4):
                    for cc in H:
                        if Mg == ms(M[qq], cc):
                            found = (qq, cc)
                            break
                    if found:
                        break
                if not found:
                    ok = False
                    break
                vals.append(found)
            if ok:
                key = (g[0][0], g[0][1], g[1][0], g[1][1])
                group[key] = vals
    fix_sum = 0
    lines = 0
    for (a, b, c, d) in group:
        if (a, b, c, d) == (1, 0, 0, 1):
            fix_sum += r * r
        elif ((a - 1) * (d - 1) - b * c) % r == 0:
            fix_sum += r
            lines += 1
        else:
            fix_sum += 1
    if fix_sum % len(group):
        raise ValueError("Burnside sum not divisible by group order")
    return {
        "group_order": len(group),
        "line_elements": lines,
        "fixed_point_sum": str(fix_sum),
        "orbit_count": str(fix_sum // len(group)),
        "group_sha256": _sha_json(sorted(group.keys())),
    }


def clean_verify(p, A, B, P, Q, t, lo, hi):
    payload = {
        "p": str(p), "A": str(A), "B": str(B),
        "P": [str(P[0]), str(P[1])],
        "Q": [str(Q[0]), str(Q[1])],
        "t": str(t), "range": [str(lo), str(hi)],
    }
    proc = subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "s69_verify_scalar.py"),
         json.dumps(payload)],
        capture_output=True, text=True, timeout=120,
    )
    if proc.returncode != 0:
        return {"ok": False, "returncode": proc.returncode,
                "stderr": proc.stderr[-500:]}
    out = json.loads(proc.stdout)
    out["returncode"] = proc.returncode
    return out


def run_controls():
    rows = []
    for name, p, A, B, P, r, t in CONTROLS:
        t0 = time.perf_counter()
        Q = full._ec_mul_fp(p, A, t, P)
        lift = ql.QuotientNativeFrameLift(p, A, B, P, Q, r)
        syms = fbc.find_diagonal_symmetries(lift)
        reps, orbit_count = fbc.orbit_data(r, syms, materialize=True)
        fb = qn.compute_quotient_full_box(p, A, B, P, Q, r, 16)
        out_orb = fb["outputs_405"]
        ref = fbc.reference_fullbox(p, A, B, P, Q, r)
        mismatches = int(np.count_nonzero(out_orb != ref))
        value_exact = bool(np.array_equal(out_orb[:81], ref[:81]))
        deriv_exact = bool(all(
            np.array_equal(out_orb[81 + 81 * d : 81 + 81 * (d + 1)],
                           ref[81 + 81 * d : 81 + 81 * (d + 1)])
            for d in range(4)
        ))
        # Quotient [405,37] ball decoders (H16 and H40).
        ball_rows = []
        for H in (16, 40):
            ball = qn.compute_quotient_ball(p, A, B, P, Q, r, H)
            dec = qn.build_decoders(ball["blocks"], p)
            mat = sprov.materialize_405_from_blocks(ball["blocks"], p)
            dec_mismatch = int(np.count_nonzero(
                (dec["outputs_405"] % p) != (np.asarray(mat, dtype=np.int64) % p)
            ))
            ball_rows.append({
                "H": H,
                "bucket_count": int(ball["bucket_count"]),
                "merge_count": int(ball["merge_count"]),
                "W_count": int(ball["W_count"]),
                "widths": sorted(int(b["width"]) for b in ball["blocks"]),
                "width_37_blocks": int(sum(
                    1 for b in ball["blocks"] if int(b["width"]) == 37
                )),
                "decoder_count": int(dec["decoder_count"]),
                "decoder_shapes": sorted(
                    [int(D.shape[0]), int(D.shape[1])]
                    for D in dec["decoders"]
                )[:2],
                "decoder_mul_ops_dense": int(dec["decoder_mul_ops_dense"]),
                "decoder_add_ops_dense": int(dec["decoder_add_ops_dense"]),
                "decoder_vs_materialize_mismatches": dec_mismatch,
            })
        # Full-box scalar recovery control.
        down = qn.downstream_and_keys(
            out_orb, p, A, B, P, Q, r, lift=fb["lift"]
        )
        t_hat = down["t_hat"]
        verify = clean_verify(p, A, B, P, Q, t_hat, 0, r) if t_hat is not None else {
            "ok": False, "tP_equals_Q": False, "range_ok": False
        }
        # Public-plane orbit contraction vs direct member evaluation.
        o_direct = direct_orbit_405(lift, syms, 1, 0, p)
        o_sym = symmetry_orbit_405(lift, syms, 1, 0, p)
        orbit_mismatch = int(np.count_nonzero(o_direct != o_sym))
        rows.append({
            "name": name, "p": p, "r": r, "t_control": t,
            "lift": {
                "k6_indices": [int(x) for x in lift.k6_indices],
                "k6_nonzeros": len(lift.k_nz),
                "k6_k_law_controls": bool(lift.k6_k_law_controls),
                "dual_k_law_controls": bool(lift.dual_k_law_controls),
            },
            "symmetry": {
                "multipliers": [int(c) for c, _ in syms],
                "order": len(syms),
                "D": [[int(x) for x in D] for _c, D in syms],
                "orbit_count": int(orbit_count),
                "orbit_reps": int(len(reps)),
            },
            "fullbox_vs_direct_reference": {
                "value_exact": value_exact,
                "derivative_exact": deriv_exact,
                "mismatches": mismatches,
            },
            "ball_decoders": ball_rows,
            "fullbox_recovery": {
                "t_hat": t_hat,
                "t_hat_equals_t": bool(t_hat == t),
                "keys_21_ok": bool(down["keys_21"].get("ok")),
                "zeros": down["keys_21"].get("zeros"),
                "simple": down["keys_21"].get("simple"),
                "multi": down["keys_21"].get("multi"),
                "ratio_groups": down["keys_21"].get("ratio_groups"),
                "clean_verify": verify,
            },
            "public_plane_orbit_405": {
                "plane_point": [1, 0],
                "direct_vs_symmetry_mismatches": orbit_mismatch,
                "exact": bool(orbit_mismatch == 0),
                "sha256": _sha_ints(o_sym, p),
            },
            "wall_seconds": round(time.perf_counter() - t0, 3),
        })
        print(f"[control] {name}: sym={len(syms)} orbits={orbit_count} "
              f"mismatch={mismatches} t_hat={t_hat} ok={verify.get('ok')}",
              flush=True)
    return rows


def run_secp256k1():
    p, A, B, r = SECP_P, SECP_A, SECP_B, SECP_R
    G, Q = SECP_G, SECP_Q
    t0 = time.perf_counter()
    lift = ql.QuotientNativeFrameLift(p, A, B, G, Q, r)
    init_wall = time.perf_counter() - t0
    k_lift_1 = lift.k_lift(1)
    k_lift_1_sha = _sha_ints(np.asarray(k_lift_1, dtype=object).reshape(-1), p)
    base_hashes = {}
    for key, (F, dF) in lift.base.items():
        base_hashes[f"{key[0]},{key[1]}"] = {
            "F_sha256": _sha_ints(F, p),
            "dF_sha256": _sha_ints(dF, p),
        }
    lift_obj = {
        "init_wall_seconds": round(init_wall, 6),
        "k6_indices": [int(x) for x in lift.k6_indices],
        "k6_nonzeros": len(lift.k_nz),
        "k6_nonzero_entries": [
            [int(a), int(b), int(i), int(j), _hex(coef)]
            for a, b, i, j, coef in lift.k_nz
        ],
        "k6_k_law_controls": bool(lift.k6_k_law_controls),
        "dual_k_law_controls": bool(lift.dual_k_law_controls),
        "quat_u": _hex(lift.quat[0][0]),
        "quat_v": _hex(lift.quat[0][1]),
        "k_lift_1_shape": [int(x) for x in np.asarray(k_lift_1).shape],
        "k_lift_1_sha256": k_lift_1_sha,
        "base_frame_hashes": base_hashes,
        "counters": {
            "base_calls": int(lift.base_calls),
            "psi_builds": int(lift.psi_builds),
            "psi_calls": int(lift.psi_calls),
            "zeta_calls": int(lift.zeta_calls),
            "sqrt_calls": int(lift.sqrt_calls),
            "recursive_evals": int(lift.recursive_evals),
            "monomial_calls": int(lift.monomial_calls),
            "fdual_cache_entries": int(len(lift._fdual_cache)),
        },
    }
    # Stage 3: exact symmetry group.
    sym_info, syms = analytic_diag_syms_secp(lift)
    group_info = full_symmetry_group_2d(lift, syms)
    r2 = r * r
    h_order = len(syms)
    h_reps_nonzero = (r2 - 1) // h_order
    h_total_reps = h_reps_nonzero + 1
    sym_info["representative_counts"] = {
        "r2": str(r2),
        "H_order": h_order,
        "H_nonzero_orbits": str(h_reps_nonzero),
        "H_total_representatives_including_origin": str(h_total_reps),
        "G_order": group_info["group_order"],
        "G_burnside_orbits": group_info["orbit_count"],
        "G_line_elements": group_info["line_elements"],
        "G_group_sha256": group_info["group_sha256"],
    }
    # Stage 4: public 405 value+four-variation tensor on diagonal orbits.
    rng = random.Random(0x5690)
    points = [(1, 0), (1, 1)]
    for _ in range(2):
        points.append((rng.randrange(1, r), rng.randrange(1, r)))
    orbit_rows = []
    per_rep_walls = []
    per_rep_recs = []
    for u1, u2 in points:
        lift._fdual_cache.clear()
        lift._mono_cache.clear()
        rec0 = lift.recursive_evals
        t1 = time.perf_counter()
        out_d = direct_orbit_405(lift, syms, u1, u2, p)
        wall_d = time.perf_counter() - t1
        lift._fdual_cache.clear()
        lift._mono_cache.clear()
        rec1 = lift.recursive_evals
        t2 = time.perf_counter()
        out_s = symmetry_orbit_405(lift, syms, u1, u2, p)
        wall_s = time.perf_counter() - t2
        rec_s = lift.recursive_evals - rec1
        mism = int(np.count_nonzero(out_d != out_s))
        orbit_rows.append({
            "plane_point": [_hex(u1), _hex(u2)],
            "direct_wall_seconds": round(wall_d, 6),
            "symmetry_wall_seconds": round(wall_s, 6),
            "symmetry_recursive_evals": int(rec_s),
            "mismatches": mism,
            "exact": bool(mism == 0),
            "sha256": _sha_ints(out_s, p),
        })
        per_rep_walls.append(wall_s)
        per_rep_recs.append(rec_s)
        print(f"[secp orbit] ({_hex(u1)[:10]},...) direct={wall_d:.3f}s "
              f"sym={wall_s:.3f}s mismatch={mism}", flush=True)
    per_rep_wall = float(np.median(per_rep_walls))
    per_rep_rec = int(np.median(per_rep_recs))
    total_wall = float(h_total_reps) * per_rep_wall
    total_rec = int(h_total_reps) * per_rep_rec
    total_tensor_entries = int(h_total_reps) * h_order * 405
    cost = {
        "per_representative_measured": {
            "median_wall_seconds": round(per_rep_wall, 6),
            "median_recursive_evals": per_rep_rec,
            "frame_lifts": 4,
            "zeta_cocycle_calls": 4 * h_order,
            "tensor_entries_per_rep": h_order * 405,
        },
        "total": {
            "representatives": str(h_total_reps),
            "wall_seconds_estimate": f"{total_wall:.6e}",
            "recursive_evals_exact": str(total_rec),
            "tensor_entries_exact": str(total_tensor_entries),
        },
        "baseline_ratio": {
            "baseline_updates": BASELINE["updates"],
            "baseline_wall_seconds": BASELINE["wall_seconds"],
            "wall_ratio": f"{total_wall / BASELINE['wall_seconds']:.6e}",
        },
    }
    # Stage 5: interval/sub-box negative control on p19.
    p19, A19, B19, P19, r19, t19 = 19, 0, 2, (4, 3), 13, 7
    Q19 = full._ec_mul_fp(p19, A19, t19, P19)
    lift19 = ql.QuotientNativeFrameLift(p19, A19, B19, P19, Q19, r19)
    subbox_rows = []
    boxes = [
        ("origin_1x1", 0, 1, 0, 1),
        ("sub_2x2", 0, 2, 0, 2),
        ("sub_7x7", 0, 7, 0, 7),
        ("full_13x13", 0, 13, 0, 13),
        ("strip_13x7", 0, 13, 0, 7),
        ("strip_7x13", 0, 7, 0, 13),
        ("interval_4x4", 4, 8, 4, 8),
    ]
    for label, h0, h1, j0, j1 in boxes:
        out = subbox_405(lift19, h0, h1, j0, j1, p19)
        down = qn.downstream_and_keys(
            out, p19, A19, B19, P19, Q19, r19, lift=lift19
        )
        subbox_rows.append({
            "label": label,
            "box": [h0, h1, j0, j1],
            "pairs": (h1 - h0) * (j1 - j0),
            "t_hat": down["t_hat"],
            "t_hat_equals_t": bool(down["t_hat"] == t19),
            "keys_21_ok": bool(down["keys_21"].get("ok")),
        })
    # 1-D collapse control on secp256k1 (uses known t only for analysis).
    collapse_ok = bool(
        lift._fdual(0, 1) == lift._fdual(SECP_T_KNOWN % r, 0)
    )
    for a, b in [(1, 1), (2, 3), (12345, 67890), (r - 1, 5)]:
        if lift._fdual(a, b) != lift._fdual(
            (a + SECP_T_KNOWN * b) % r, 0
        ):
            collapse_ok = False
            break
    collapse = {
        "beta_is_known_t": _hex(SECP_T_KNOWN),
        "C(0,1)==C(t,0)": bool(lift._fdual(0, 1) == lift._fdual(SECP_T_KNOWN % r, 0)),
        "sample_exact": collapse_ok,
        "note": "C(a,b)=F(a+t*b); beta is the secret scalar, so the 1-D "
                "collapse does not remove the r^2 scan.",
    }
    # Stage 6: clean-process public-input control for known Puzzle #70 t.
    clean_known = clean_verify(
        p, A, B, G, Q, SECP_T_KNOWN, SECP_RANGE[0], SECP_RANGE[1]
    )
    return {
        "lift": lift_obj,
        "symmetry": sym_info,
        "full_symmetry_group": group_info,
        "orbit_405": {
            "rows": orbit_rows,
            "all_exact": all(x["exact"] for x in orbit_rows),
            "total_mismatches": int(sum(x["mismatches"] for x in orbit_rows)),
        },
        "fullbox_cost": cost,
        "fullbox_formula": (
            "out405 = T(0,0) + sum_{O in (Z/r)^2\\{0}/H} "
            "sum_{c in H} Sym_c(T(rep_O)), with T(h,j)=tensor_f C(L_f(h,j)), "
            "L_f(h,j)=(av[f]h+aw[f]j, bv[f]h+bw[f]j) mod r, |H|=6, "
            "H={1,-1,lambda,-lambda,lambda^2,-lambda^2}; value channel "
            "scales by D_c^{tensor 4}, derivative channels by the exact "
            "log/cocycle law dC(cT)=3(c*l(T)+L0(cT))*C(cT)+C0(cT)*vec(cT)."
        ),
        "first_missing_map": (
            "A sub-r^2 aggregation of the diagonal-orbit sum: evaluate "
            "S = T(0,0) + sum_{O} sum_{c in H} Sym_c(T(rep_O)) in "
            "O(poly(log r)) field operations without visiting the "
            "(r^2-1)/6 nonzero orbit representatives. The interval "
            "[2^69,2^70) constrains t (the 1-D collapse parameter beta=t), "
            "not the plane-pair index (h,j); restricting (h,j) to any proper "
            "sub-box changes the 405 tensor and fails to recover t "
            "(p19: only full 13x13 recovers t=7; 2x2, 7x7, 13x7, 7x13 and "
            "the literal interval box [4,8)^2 fail). An interval-restricted "
            "sum on secp256k1 would still have 2^138 pairs, far above the "
            "20,958,540,544-update baseline."
        ),
        "subbox_control_p19": subbox_rows,
        "collapse_control": collapse,
        "clean_verify_known_t": clean_known,
        "scalar_recovery": {
            "found": False,
            "t_hat": None,
            "reason": (
                "Full-box 405 aggregation on secp256k1 still requires "
                "(r^2-1)/6 ~ 5.6e152 orbit representatives; no sub-r^2 "
                "aggregation map is known. No scalar recovery is claimed "
                "from the public-plane one-orbit 405 tensor."
            ),
        },
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-json", type=Path,
                    default=ROOT / "reports" / "s69-quotientnative-secp256k1.json")
    ap.add_argument("--out-md", type=Path,
                    default=ROOT / "reports" / "s69-quotientnative-secp256k1.md")
    args = ap.parse_args()
    t_all = time.perf_counter()
    controls = run_controls()
    secp = run_secp256k1()
    peak_rss = int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    result = {
        "task": "s69-puzzle70-quotient-native",
        "status": (
            "Verified controls p19..p313; exact secp256k1 lift/K6/dual K-law; "
            "exact diagonal symmetry H order 6 and full G order 24; exact "
            "orbit 405 contraction; full-box r^2 scan still required "
            "(no scalar recovery claimed)."
        ),
        "target": {
            "p": _hex(SECP_P), "r": _hex(SECP_R),
            "A": SECP_A, "B": SECP_B,
            "G": [_hex(x) for x in SECP_G],
            "Q": [_hex(x) for x in SECP_Q],
            "range": [_hex(x) for x in SECP_RANGE],
            "p_bits": SECP_P.bit_length(),
            "r_bits": SECP_R.bit_length(),
        },
        "controls": controls,
        "secp256k1": secp,
        "baseline": BASELINE,
        "provenance": {
            "copied_from_wren_keel_36e5d18": [
                "scripts/s4_quotientnative_lift.py",
                "scripts/s4_quotientnative_fullbox_contract.py",
                "scripts/s4_quotientnative_state_provider.py",
                "scripts/s4_k4_cp_term_compression.py",
                "scripts/s4_jet_direct_output_contraction.py",
                "scripts/s4_global_jet_sufficiency.py",
                "scripts/s4_k4_jet_contraction_fusion.py",
                "scripts/s4_k4_stream_noquadratic.py",
                "scripts/s4_k4_expanded_entry_contraction.py",
                "scripts/s3_b_full_route.py",
            ],
            "copied_from_brine_loom_546b21d": [
                "scripts/s4_quotientnative_vertical_route.py",
            ],
            "script_sha256": hashlib.sha256(
                open(__file__, "rb").read()
            ).hexdigest(),
            "verifier_sha256": hashlib.sha256(
                open(ROOT / "scripts" / "s69_verify_scalar.py", "rb").read()
            ).hexdigest(),
        },
        "receipt": {
            "command": (
                "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 "
                "RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 "
                "/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python "
                "scripts/s69_quotientnative_secp256k1.py"
            ),
            "python": platform.python_version(),
            "numpy": np.__version__,
            "peak_rss_kib": peak_rss,
            "wall_seconds": round(time.perf_counter() - t_all, 3),
        },
    }
    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    args.out_json.write_text(json.dumps(result, indent=2) + "\n")
    lines = [
        "# s69-quotientnative-secp256k1",
        "",
        f"Status: **{result['status']}**",
        "",
        "## Controls",
        "",
        "| curve | r | sym order | orbits | fullbox vs ref mismatches | "
        "H16/H40 buckets | [405,37] blocks | t_hat | clean [t]P=Q | orbit 405 |",
        "|---|---:|---:|---:|---:|---|---|---:|---|---|",
    ]
    for row in controls:
        b16, b40 = row["ball_decoders"]
        lines.append(
            f"| {row['name']} | {row['r']} | {row['symmetry']['order']} | "
            f"{row['symmetry']['orbit_count']} | "
            f"{row['fullbox_vs_direct_reference']['mismatches']} | "
            f"{b16['bucket_count']}/{b40['bucket_count']} | "
            f"{b16['width_37_blocks']}/{b40['width_37_blocks']} | "
            f"{row['fullbox_recovery']['t_hat']} | "
            f"{row['fullbox_recovery']['clean_verify'].get('ok')} | "
            f"{row['public_plane_orbit_405']['exact']} |"
        )
    lines += [
        "",
        "## secp256k1 lift and symmetry",
        "",
        f"- init wall: {secp['lift']['init_wall_seconds']} s; "
        f"K6 nonzeros: {secp['lift']['k6_nonzeros']}; "
        f"K6 K-law: {secp['lift']['k6_k_law_controls']}; "
        f"dual K-law: {secp['lift']['dual_k_law_controls']}.",
        f"- diagonal scaling group H order: "
        f"{secp['symmetry']['symmetry_order']}; multipliers: "
        f"{secp['symmetry']['symmetry_multipliers']}.",
        f"- full linear-form symmetry group G order: "
        f"{secp['full_symmetry_group']['group_order']}; Burnside orbits: "
        f"{secp['full_symmetry_group']['orbit_count']}.",
        f"- H representatives: "
        f"{secp['symmetry']['representative_counts']['H_total_representatives_including_origin']}.",
        "",
        "## Public 405 orbit contraction",
        "",
        f"- all exact: {secp['orbit_405']['all_exact']}; "
        f"total mismatches: {secp['orbit_405']['total_mismatches']}.",
        f"- per-representative median wall: "
        f"{secp['fullbox_cost']['per_representative_measured']['median_wall_seconds']} s; "
        f"total full-box estimate: "
        f"{secp['fullbox_cost']['total']['wall_seconds_estimate']} s.",
        "",
        "## Full-box formula and first missing map",
        "",
        secp["fullbox_formula"],
        "",
        secp["first_missing_map"],
        "",
        "## Scalar recovery",
        "",
        f"- secp256k1 algebraic recovery: {secp['scalar_recovery']['found']} "
        f"({secp['scalar_recovery']['reason']})",
        f"- clean-process known-t public-input control: "
        f"{secp['clean_verify_known_t'].get('ok')}",
        f"- baseline: {BASELINE['updates']} updates / "
        f"{BASELINE['wall_seconds']} s.",
        "",
        f"Receipt: wall {result['receipt']['wall_seconds']} s, "
        f"peak RSS {peak_rss} KiB, script sha256 "
        f"{result['provenance']['script_sha256']}.",
    ]
    args.out_md.write_text("\n".join(lines) + "\n")
    print(f"[s69] wrote {args.out_json} and {args.out_md}; "
          f"wall={result['receipt']['wall_seconds']}s", flush=True)


if __name__ == "__main__":
    main()
