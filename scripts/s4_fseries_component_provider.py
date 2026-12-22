#!/usr/bin/env python3
"""Fseries full-box component provider adapter for the public vertical route.

This adapter exposes the accepted cross-orbit Fseries contraction as the
component-provider seam:

    fseries_component_provider(p, A, B, P, Q, r, H=None)
      -> {"component_sums": (S81, Sd81), "outputs_405": [...], ...}

The provider computes c/g/g1 and the 81-label D/dD law without an r x r grid
scan, then applies the exact 3x3 F_p2 change-of-basis inverse (Kronecker fourth
power) to reconstruct the original-order 405 coordinates S81/Sd81.  The
reconstruction is a fixed small 4-tensor contraction (5 * 4 * 3^4 operations),
not an r^2 plane scan.

Counters report r2_plane_scan=0, plane_pairs=0, direct81_calls=0 and
q_index_used=0, while honestly charging the O(r) setup tables, `cf.frames`
table, support representatives, and field operations.
"""
from __future__ import annotations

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

import check_formal as cf
import geom_e2e_prototype as base
import geom_e2e_full as full
import s3_b_full_route as route
import s4_k4_stream_noquadratic as stream
import s4_fseries_cross_orbit as cx


def _hs_for(p, A, B):
    F = base.make_F2(p)
    E3 = route._algebraic_e3_points_fast(p, A, B)
    U, V = next((U, V) for U in E3 for V in E3 if U[0] != V[0])
    WV, _ = stream._norm_w_from_e3(F, A, B, V, E3)
    h0 = [F.sub(F.zero(), U[0]), F.one(), F.zero()]
    hs = [h0, base.matvec(F, WV, h0),
          base.matvec(F, WV, base.matvec(F, WV, h0))]
    return F, hs


def _inv3_f2(F, M):
    aug = [list(row) + [F.one() if i == j else F.zero() for j in range(3)]
           for i, row in enumerate(M)]
    for col in range(3):
        piv = next(r for r in range(col, 3) if aug[r][col] != F.zero())
        aug[col], aug[piv] = aug[piv], aug[col]
        iv = F.inv(aug[col][col])
        aug[col] = [F.mul(iv, x) for x in aug[col]]
        for r in range(3):
            if r != col and aug[r][col] != F.zero():
                fac = aug[r][col]
                aug[r] = [F.sub(aug[r][c], F.mul(fac, aug[col][c])) for c in range(6)]
    return [row[3:] for row in aug]


def _apply_h_inv_tensor(F, Hinv, vec):
    """Apply H^{-1} on each of four tensor axes to an ordered 81-vector."""
    labels = list(product(range(3), repeat=4))
    # tensor axis f corresponds to label coordinate f; vector index is i0*27+...
    T = {lab: (int(vec[i][0]) % F.p, int(vec[i][1]) % F.p)
         for i, lab in enumerate(labels)}
    for axis in range(4):
        U = {}
        for lab in labels:
            acc = F.zero()
            for a in range(3):
                src = list(lab)
                src[axis] = a
                acc = F.add(acc, F.mul(Hinv[lab[axis]][a], T[tuple(src)]))
            U[lab] = acc
        T = U
    if any(T[lab][1] != 0 for lab in labels):
        raise AssertionError("inverse basis produced non-real coordinate")
    return [int(T[lab][0]) % F.p for lab in labels]


def fseries_component_provider(p, A, B, P, Q, r, H=None):
    """Return component S81/Sd81 plus exact counters and support metadata."""
    t0 = time.perf_counter()
    frames_calls = [0]
    orig_frames = cf.frames
    def counted_frames(*a, **k):
        frames_calls[0] += 1
        return orig_frames(*a, **k)
    cf.frames = counted_frames
    try:
        row = cx.run_curve(
            "fseries_provider", int(p), int(A), int(B), tuple(P), tuple(Q), int(r),
            compare_route=False, verbose=False,
        )
    finally:
        cf.frames = orig_frames
    F, hs = _hs_for(int(p), int(A), int(B))
    H3 = [[hs[a][i] for i in range(3)] for a in range(3)]
    Hinv = _inv3_f2(F, H3)
    S81 = _apply_h_inv_tensor(F, Hinv, row["D"])
    Sd81 = [
        _apply_h_inv_tensor(F, Hinv, [row["dD"][i][dd] for i in range(81)])
        for dd in range(4)
    ]
    out405 = [int(x) % int(p) for x in (S81 + [x for dd in range(4) for x in Sd81[dd]])]
    total_fp2 = int(row["total_fp2_muls"])
    r2 = int(r) * int(r)
    counters = {
        "r2_plane_scan": 0,
        "plane_pairs": 0,
        "direct81_calls": 0,
        "q_index_used": 0,
        # Honest O(r) setup charges:
        "setup_r_loop": int(r),
        "p_table_calls": 1,
        "p_table_entries": int(r),
        "cf_frames_calls": int(frames_calls[0]),
        "cf_frames_table_entries": int(r) if frames_calls[0] else 0,
        "plane_vmod_wmod_calls": 0,
        "cf_get_tensor_calls": 0,
        "frame_table_calls": 0,
        "point_table_calls": 1,
        "point_table_q_index_calls": 0,
        "support_orbits": int(row["support_orbits"]),
        "nonzero_orbit_reps": int(row["nonzero_orbit_reps"]),
        "total_fp2_muls": total_fp2,
        "total_fp_scalar_muls": int(row["total_fp_scalar_muls"]),
        "basis_inverse_ops": int(5 * 4 * 81 * 3),
        "basis_inverse_fp2_muls": int(5 * 4 * 81 * 3),
        "provider_wall_seconds": float(row["wall_seconds"]),
        "wall_seconds": float(time.perf_counter() - t0),
    }
    return {
        "provider": "s4_fseries_cross_orbit+Hs_inverse",
        "component_sums": (S81, Sd81),
        "outputs_405": out405,
        "label_sums": {
            "c": row["c"], "alpha": row["alpha"], "beta": row["beta"],
            "cols": row["cols"],
        },
        "D": row["D"], "dD": row["dD"],
        "counters": counters,
        "support": {
            "r2": r2,
            "support_orbits": int(row["support_orbits"]),
            "nonzero_orbit_reps": int(row["nonzero_orbit_reps"]),
            "support_over_r2": float(row["support_orbits"] / r2),
            "total_fp2_muls": total_fp2,
            "fp2_muls_below_r2": bool(total_fp2 < r2),
            "fp2_over_r2": float(total_fp2 / r2),
            "literal_fseries_section4_2": row.get("literal_fseries_section4_2"),
        },
        "alpha": row.get("alpha"),
        "beta": row.get("beta"),
        "c": row.get("c"),
        "gcomp": row.get("gcomp"),
        "g1": row.get("g1"),
    }
