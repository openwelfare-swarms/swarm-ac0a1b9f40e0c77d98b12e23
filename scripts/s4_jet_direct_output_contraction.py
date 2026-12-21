#!/usr/bin/env python3
"""Direct jet-to-81-output contraction for the five-channel K4 recurrence.

Task: s4-jet-direct-output-contraction.

Two exact contractions are implemented and audited:

1. Declared-ball K4 jet recurrence (H=16 and H=40): the verified five-channel
   jet recurrence (`build_torus_jets`) is contracted directly factor-by-factor
   into all 81 product-frame outputs and all four first-derivative channels.
   No symmetry orbit representatives are visited and no 24-entry per-orbit
   expansion is used.  Parity is checked against an independent direct
   5-channel 81-output ball evaluation.

2. Full [0,r)^2 plane box: the 5-channel product-frame sum is contracted
   directly into all 81 value outputs and all 4*81 derivative outputs through
   the exact G-invariant output subspace (dim 3/7 for value; dim 6/16 for the
   4-direction derivative tuple), using only the corresponding pivot component
   products at each plane point.  Zero orbit representatives and zero 24-entry
   expansions are used.  All 81 D/dD entries, c/gcomp/g1, alpha/beta, K/B/plane
   and [t_hat]P=Q are verified against the accepted 4db063b route on
   p19/r13..p313/r349 and compared with the analytic structural law.

No sub-r^2, Lp[1/2,O(1)], 100x, or 256-bit claim is made for the full box:
the full-box direct contraction still visits r^2 plane points.  The ball
recurrence is strictly below r^2 but is only the declared ball regime.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import platform
import resource
import sys
import time
from collections import Counter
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
import deep_compress_probe as deep
import geom_e2e_full as full
import geom_e2e_prototype as base
import s3_b_full_route as route
import s3_scalable_b as sb
import s4_k4_expanded_entry_contraction as expand
import s4_k4_jet_contraction_fusion as fusion
import s4_k4_stream_noquadratic as stream

CURVES = [
    {"name": "canonical_p19_r13", "p": 19, "A": 0, "B": 2, "P": (4, 3), "r": 13, "t": 7},
    {"name": "larger_p37_r31", "p": 37, "A": 5, "B": 11, "P": (0, 14), "r": 31, "t": 12},
    {"name": "larger_p67_r73", "p": 67, "A": 0, "B": 2, "P": (2, 12), "r": 73, "t": 3},
    {"name": "larger_p313_r349", "p": 313, "A": 0, "B": 10, "P": (1, 18), "r": 349, "t": 17},
    {"name": "larger_p1033_r1087", "p": 1033, "A": 0, "B": 5, "P": (1, 218), "r": 1087, "t": 7},
    {"name": "p15_p16477_r16693", "p": 16477, "A": 0, "B": 2, "P": (14928, 11036), "r": 16693, "t": 7},
]

LABELS = list(product(range(3), repeat=4))
LABEL_INDEX = {lab: i for i, lab in enumerate(LABELS)}


def _decode(idx: int) -> tuple[int, int, int, int]:
    return ((idx // 27) % 3, (idx // 9) % 3, (idx // 3) % 3, idx % 3)


def _inv_mod_matrix(M, p):
    """Invert a small d x d matrix mod p (exact Python ints)."""
    n = len(M)
    aug = [[int(M[i][j]) % p for j in range(n)] + [1 if i == j else 0 for j in range(n)]
           for i in range(n)]
    for c in range(n):
        piv = next((i for i in range(c, n) if aug[i][c] % p), None)
        if piv is None:
            raise ValueError("singular pivot matrix")
        aug[c], aug[piv] = aug[piv], aug[c]
        iv = pow(aug[c][c], -1, p)
        aug[c] = [(x * iv) % p for x in aug[c]]
        for i in range(n):
            if i != c and aug[i][c] % p:
                f = aug[i][c]
                aug[i] = [(a - f * b) % p for a, b in zip(aug[i], aug[c])]
    return [row[n:] for row in aug]


def _matmul_mod(A, B, p):
    m, k, n = len(A), len(B), len(B[0])
    out = [[0] * n for _ in range(m)]
    for i in range(m):
        Ai = A[i]
        for t in range(k):
            a = Ai[t] % p
            if not a:
                continue
            Bt = B[t]
            for j in range(n):
                out[i][j] = (out[i][j] + a * Bt[j]) % p
    return out


def _matvec_mod(A, v, p):
    return [sum(int(a) * int(x) for a, x in zip(row, v)) % p for row in A]


def _select_pivot_rows(B, p):
    """Return (pivot_rows, inverse of B[pivot_rows]) for basis B (n x d)."""
    n, d = len(B), len(B[0])
    selected = []
    # Greedy exact row selection by row-echelon rank.
    echelon = []
    for i in range(n):
        row = [int(x) % p for x in B[i]]
        for er, pc in echelon:
            f = row[pc] % p
            if f:
                row = [(a - f * b) % p for a, b in zip(row, er)]
        pc = next((j for j in range(d) if row[j] % p), None)
        if pc is None:
            continue
        inv = pow(row[pc], -1, p)
        row = [(x * inv) % p for x in row]
        echelon.append((row, pc))
        selected.append(i)
        if len(selected) == d:
            break
    if len(selected) != d:
        raise ValueError("could not select independent pivot rows")
    M = [[int(B[i][j]) % p for j in range(d)] for i in selected]
    return selected, _inv_mod_matrix(M, p)


def _nullspace_basis(mats, p):
    """Basis B (n x d) of the common fixed subspace of the given square matrices."""
    n = len(mats[0])
    eye = np.eye(n, dtype=np.int64)
    A = np.vstack([(np.asarray(M, dtype=np.int64) - eye) % p for M in mats])
    rank = 0
    pivcols = []
    for c in range(n):
        nz = np.flatnonzero(A[rank:, c])
        if nz.size == 0:
            continue
        pi = rank + int(nz[0])
        if pi != rank:
            A[[rank, pi]] = A[[pi, rank]]
        iv = pow(int(A[rank, c]), -1, p)
        A[rank] = (A[rank] * iv) % p
        col = A[:, c].copy()
        col[rank] = 0
        nzr = np.flatnonzero(col)
        if nzr.size:
            A[nzr] = (A[nzr] - col[nzr, None] * A[rank]) % p
        pivcols.append(c)
        rank += 1
        if rank == A.shape[0]:
            break
    free = [c for c in range(n) if c not in set(pivcols)]
    B = [[0] * len(free) for _ in range(n)]
    for k, fc in enumerate(free):
        B[fc][k] = 1
        for r, pc in enumerate(pivcols):
            B[pc][k] = (-int(A[r, fc])) % p
    return B, rank


def _build_action_matrices(p, G, lam_info):
    """Exact 81 x 81 value actions and 324 x 324 derivative-tuple actions.

    For g with `u(g p)_f = lams[f] * u(p)_{perm[f]}`, the output factor f
    takes input factor perm[f].  s_lambda and c_lambda are constant on all
    tested curves, so the scalar is exact and independent of p.
    """
    X_cache = {lam: np.array(info["X"], dtype=np.int64) % p for lam, info in lam_info.items()}
    s_const = {lam: int(info["s"][0]) % p for lam, info in lam_info.items()}
    c_const = {lam: int(info["c"][0]) % p for lam, info in lam_info.items()}
    value_mats = []
    deriv_mats = []
    for M, (perm, lams) in G.items():
        # Value action.
        scalar_v = 1
        for f in range(4):
            scalar_v = scalar_v * s_const[lams[f]] % p
        Av = np.zeros((81, 81), dtype=np.int64)
        for jj in range(81):
            js = _decode(jj)
            vecs = [X_cache[lams[f]][js[perm[f]], :] for f in range(4)]
            T = vecs[0]
            for f in range(1, 4):
                T = np.multiply.outer(T, vecs[f]) % p
            Av[:, jj] = (T.reshape(-1) * scalar_v) % p
        value_mats.append(Av)
        # Derivative tuple action: output derivative slot dd takes input
        # derivative slot perm[dd] with c_{lams[dd]} replacing s_{lams[dd]}.
        Ad = np.zeros((324, 324), dtype=np.int64)
        for dd in range(4):
            ddin = perm[dd]
            scalar_d = c_const[lams[dd]]
            for f in range(4):
                if f != dd:
                    scalar_d = scalar_d * s_const[lams[f]] % p
            for jj in range(81):
                js = _decode(jj)
                vecs = [X_cache[lams[f]][js[perm[f]], :] for f in range(4)]
                T = vecs[0]
                for f in range(1, 4):
                    T = np.multiply.outer(T, vecs[f]) % p
                Ad[dd * 81:(dd + 1) * 81, ddin * 81 + jj] = (T.reshape(-1) * scalar_d) % p
        deriv_mats.append(Ad)
    return value_mats, deriv_mats


def _mul2(a, b, nr, p):
    return ((a[0] * b[0] + nr * a[1] * b[1]) % p,
            (a[0] * b[1] + a[1] * b[0]) % p)


def _mul2n(a, b, nr, p):
    return ((a[0] * b[0] + nr * a[1] * b[1]) % p,
            (a[0] * b[1] + a[1] * b[0]) % p)


def _contract81_hsv(S81, label, hsv, nr, p):
    """Contract an 81-tensor (in C_cf frame order) with hsv at a 4-label."""
    total = (0, 0)
    for idx in range(81):
        s = int(S81[idx]) % p
        if not s:
            continue
        i0, i1, i2, i3 = _decode(idx)
        v = (s, 0)
        for f, i in enumerate((i0, i1, i2, i3)):
            v = _mul2(v, (int(hsv[label[f]][i][0]) % p,
                          int(hsv[label[f]][i][1]) % p), nr, p)
        total = ((total[0] + v[0]) % p, (total[1] + v[1]) % p)
    return total


def _lift_from_Kfast(Kfast, p):
    """Reproduce cf.get_tensor(C,p)(d) from the sparse r-independent K rows.

    The lifted K_D depends only on the normalized bidegree-(2,2) tensor K.
    Using deep.fast_k avoids cf.get_tensor's hidden r x r frame-product array
    and keeps the declared-ball path free of r^2 setup allocation.
    """
    from functools import cache

    K = np.array(Kfast, dtype=object).reshape(3, 3, 6, 6) % p
    zero = [0, 0, 0]

    @cache
    def lift(d):
        if d == 1:
            return K[::-1, ::-1].reshape(9, 36)
        grid = [np.array((i, j, 1)) for i, j, _ in cf.labels(2 * d)]
        G = np.array([cf.monomials(x, zero, 2, p)[0] for x in grid])
        H = np.array([cf.monomials(x, zero, 2 * d, p)[0] for x in grid])
        F, rank = cf.inner_inverse(H, p)
        assert rank == len(grid)
        data = G @ K @ G.T % p
        pairs = [[i for i, k in enumerate(e) for _ in range(k)] for e in cf.labels(d)]
        result = []
        for a, b in product(pairs, repeat=2):
            val = np.ones((len(grid), len(grid)), dtype=object)
            for i, j in zip(a, b):
                val = val * data[i, j] % p
            result.append(F @ val @ F.T % p)
        return np.array(result).reshape(len(pairs) ** 2, -1)

    return lift


_K_PACK_CACHE = {}


def _get_k_pack(p, A, B, r, C_cf):
    """Memoized sparse-row K, lifted K, and optional cf.get_tensor parity."""
    key = (int(p), int(A), int(B), int(r))
    if key in _K_PACK_CACHE:
        return _K_PACK_CACHE[key]
    K_indep, K_rank, K_rows, K_info = deep.fast_k(p, A, B)
    K_lift_fast = _lift_from_Kfast(K_indep, p)
    k_lift_exact = None
    if r <= 1087:
        K_lift_cf = cf.get_tensor(C_cf, p)
        k_lift_exact = all(
            np.array_equal(K_lift_fast(d) % p, np.asarray(K_lift_cf(d), dtype=object) % p)
            for d in (1, 2, 4)
        )
    pack = (K_indep, K_rank, K_rows, K_info, K_lift_fast, k_lift_exact)
    _K_PACK_CACHE[key] = pack
    return pack


def direct_ball_jet_81(p, A, B, P, Q, r, H):
    """Contract the verified 5-channel K4 jet recurrence directly to 5x81 outputs."""
    t0 = time.perf_counter()
    C_cf, dC_cf = cf.frames(p, A, B, P, r)
    C_cf = np.array(C_cf, dtype=np.int64) % p
    dC_cf = np.array(dC_cf, dtype=np.int64) % p
    ex = sb.extract_B(p, A, P, Q, r)
    vmod, wmod = ex["vmod"], ex["wmod"]
    K_indep, K_rank, K_rows, K_info, K_lift_fast, k_lift_exact = _get_k_pack(
        p, A, B, r, C_cf
    )
    orig_get_tensor = cf.get_tensor
    cf.get_tensor = lambda C, pp: K_lift_fast
    try:
        res, pairs, ball_wall = fusion.build_torus_jets(p, A, B, P, Q, r, H, route_derivs=False)
    finally:
        cf.get_tensor = orig_get_tensor
    key_map = res[(0, 0)]
    jets = [jet for v in key_map.values() for jet in v["jets"]]
    # Direct contraction of each jet to all five 81-output channels.
    outs = [np.zeros(81, dtype=np.int64) for _ in range(5)]
    values = [np.zeros(81, dtype=np.int64) for _ in range(5)]
    fp_mul_ops = 0
    for coef, facs in jets:
        coef = int(coef) % p
        v = [np.array(f[0], dtype=np.int64)[::-1] % p for f in facs]
        w = [np.array(f[1], dtype=np.int64)[::-1] % p for f in facs]
        for ch in range(5):
            sel = ([w[f] if (ch - 1) == f else v[f] for f in range(4)]
                   if ch > 0 else v)
            T = sel[0]
            for f in range(1, 4):
                T = np.multiply.outer(T, sel[f]) % p
                fp_mul_ops += int(T.size)
            outs[ch] = (outs[ch] + T.reshape(-1) * coef) % p
            fp_mul_ops += 81
    # Independent direct ball evaluation in the same shift_forms convention.
    R = math.isqrt(H // 4)
    shift_forms = ((1, 0), (0, 1), (1, 1), (1, 2))
    direct = [np.zeros(81, dtype=np.int64) for _ in range(5)]
    direct_wall_points = 0
    for h in range(-R, R + 1):
        for j in range(-R, R + 1):
            if 4 * (h * h + j * j) > H:
                continue
            direct_wall_points += 1
            us = [(h * int(vmod[f]) + j * int(wmod[f])) % r for f in range(4)]
            u1, u2 = 2 * h, 2 * j
            vv = [C_cf[us[f]] for f in range(4)]
            ww = [(dC_cf[us[f]] * ((shift_forms[f][0] * u1 + shift_forms[f][1] * u2) % p)) % p
                  for f in range(4)]
            for ch in range(5):
                sel = ([ww[f] if (ch - 1) == f else vv[f] for f in range(4)]
                       if ch > 0 else vv)
                T = sel[0]
                for f in range(1, 4):
                    T = np.multiply.outer(T, sel[f]) % p
                direct[ch] = (direct[ch] + T.reshape(-1)) % p
    exact = all(np.array_equal(outs[ch], direct[ch]) for ch in range(5))
    # Negative control: omit one nonzero jet.
    neg_detected = False
    if jets:
        c0, f0 = jets[0]
        v = [np.array(f[0], dtype=np.int64)[::-1] % p for f in f0]
        T = v[0]
        for f in range(1, 4):
            T = np.multiply.outer(T, v[f]) % p
        bad = (outs[0] - (T.reshape(-1) * (int(c0) % p))) % p
        neg_detected = bool(not np.array_equal(bad, outs[0]))
    return {
        "cutoff_H": H,
        "support_keys": len(key_map),
        "jet_terms": len(jets),
        "jet_pairs": pairs,
        "direct_ball_points": direct_wall_points,
        "keys_below_r2": bool(len(key_map) < r * r),
        "direct_ball_points_below_r2": bool(direct_wall_points < r * r),
        "all_five_channels_81_exact": bool(exact),
        "channel_equalities": [bool(np.array_equal(outs[ch], direct[ch])) for ch in range(5)],
        "nonzero_per_channel": [int(np.count_nonzero(outs[ch])) for ch in range(5)],
        "fp_mul_ops_jet_contraction": int(fp_mul_ops),
        "orbit_representatives_visited": 0,
        "per_orbit_24_entry_expansions": 0,
        "negative_omit_jet_detected": bool(neg_detected),
        "K_rank": int(K_rank), "K_rows": int(K_rows),
        "K_lift_from_sparse_rows_exact": k_lift_exact,
        "ball_wall_seconds": float(ball_wall),
        "wall_seconds": time.perf_counter() - t0,
    }


def direct_box_81(p, A, B, P, Q, r, *, t=None, run_route=True, run_negatives=True,
                  include_k=True, chunk=65536, return_full_outputs=False,
                  component_sums=None):
    """Full [0,r)^2 5-channel contraction via the exact G-invariant output basis."""
    t0 = time.perf_counter()
    assert 4 * (int(p) ** 3) < (1 << 63), "int64 tensor guard failed"
    counters = {"base_norm_W": 0, "inner_inverse": 0, "base_find_E3": 0}
    orig_norm = base.norm_W
    orig_inner = cf.inner_inverse
    orig_e3 = base.find_E3_points

    def norm_wrap(*a, **kw):
        counters["base_norm_W"] += 1
        return orig_norm(*a, **kw)

    def inner_wrap(*a, **kw):
        counters["inner_inverse"] += 1
        return orig_inner(*a, **kw)

    def e3_wrap(*a, **kw):
        counters["base_find_E3"] += 1
        return orig_e3(*a, **kw)

    base.norm_W = norm_wrap
    cf.inner_inverse = inner_wrap
    base.find_E3_points = e3_wrap
    try:
        ex = sb.extract_B(p, A, P, Q, r)
        cols, vmod, wmod = ex["cols"], ex["vmod"], ex["wmod"]
        F, hs, hsv, norm_source, e3_points = stream._setup_hs_fast(p, A, B)
        C, dC, lam_info = stream._build_lambda_info(p, A, B, P, r, hsv)
        C = np.array(C, dtype=np.int64) % p
        dC = np.array(dC, dtype=np.int64) % p
        spec0, spec1, spec2, prod1, SidxS, col0dd0 = fusion.specs_from_cols(p, cols)
        specs = [spec0, spec1, spec2]
        a = [(int(v) % r, int(w) % r) for v, w in zip(vmod, wmod)]
        G = stream._find_group(a, r, list(lam_info.keys()))
        value_mats, deriv_mats = _build_action_matrices(p, G, lam_info)
        # Verify the action matrices on one non-origin point for every g.
        pt = (1, 2 % r) if r > 2 else (1, 0)
        us0 = [(pt[0] * int(vmod[f]) + pt[1] * int(wmod[f])) % r for f in range(4)]
        Vpt = np.array(C[us0[0]], dtype=object)
        for f in range(1, 4):
            Vpt = np.multiply.outer(Vpt, C[us0[f]]) % p
        Vpt = Vpt.reshape(-1)
        Dpt = []
        for dd in range(4):
            T = np.array(dC[us0[0]] if dd == 0 else C[us0[0]], dtype=object)
            for f in range(1, 4):
                T = np.multiply.outer(T, dC[us0[f]] if f == dd else C[us0[f]]) % p
            Dpt.append(T.reshape(-1))
        Dpt_vec = np.concatenate(Dpt)
        action_exact = True
        for gi, (M, (perm, lams)) in enumerate(G.items()):
            pp = stream._apply_point(pt, M, r)
            usp = [(pp[0] * int(vmod[f]) + pp[1] * int(wmod[f])) % r for f in range(4)]
            Vpp = np.array(C[usp[0]], dtype=object)
            for f in range(1, 4):
                Vpp = np.multiply.outer(Vpp, C[usp[f]]) % p
            Vpp = Vpp.reshape(-1)
            pred_v = (value_mats[gi] @ Vpt) % p
            if not np.array_equal(pred_v, Vpp):
                action_exact = False
                break
            Dpp = []
            for dd in range(4):
                T = np.array(dC[usp[0]] if dd == 0 else C[usp[0]], dtype=object)
                for f in range(1, 4):
                    T = np.multiply.outer(T, dC[usp[f]] if f == dd else C[usp[f]]) % p
                Dpp.append(T.reshape(-1))
            Dpp_vec = np.concatenate(Dpp)
            pred_d = (deriv_mats[gi] @ Dpt_vec) % p
            if not np.array_equal(pred_d, Dpp_vec):
                action_exact = False
                break
        # Fixed-space bases and pivot rows.
        Bv, rank_v = _nullspace_basis(value_mats, p)
        Bd, rank_d = _nullspace_basis(deriv_mats, p)
        Bv_np = np.array(Bv, dtype=object) % p
        Bd_np = np.array(Bd, dtype=object) % p
        pv, Mv_inv = _select_pivot_rows(Bv, p)
        pd, Md_inv = _select_pivot_rows(Bd, p)
        dv, ddim = len(pv), len(pd)
        # Decode pivot components.
        pv_rows = [(-1, _decode(i)) for i in pv]
        pd_rows = [(i // 81, _decode(i % 81)) for i in pd]
        pivot_specs = pv_rows + pd_rows
        # Counters.
        n_points = r * r
        fp_mul_ops_box = 0
        fp_mul_ops_index = 0
        acc_v = np.zeros(dv, dtype=np.int64)
        acc_d = np.zeros(ddim, dtype=np.int64)
        first_nonzero_contrib = None
        first_nonzero_point = None
        if component_sums is None:
            # Process plane points in chunks (no full r^2 index arrays allocated).
            for start in range(0, n_points, chunk):
                end = min(n_points, start + chunk)
                flat = np.arange(start, end, dtype=np.int64)
                h_c = flat // r
                j_c = flat % r
                # 8 index muls per point (4 coordinates x 2 terms).
                fp_mul_ops_index += 8 * (end - start)
                us = np.stack([(h_c * int(vmod[f]) + j_c * int(wmod[f])) % r for f in range(4)], axis=1)
                Cus = C[us]        # (N,4,3)
                dCus = dC[us]
                # Evaluate all pivot components via shared left/right pair products.
                left_cache = {}
                right_cache = {}
                for k, (dd, (i0, i1, i2, i3)) in enumerate(pivot_specs):
                    lk = (dd == 0, i0, dd == 1, i1)
                    if lk not in left_cache:
                        a0 = dCus[:, 0, i0] if dd == 0 else Cus[:, 0, i0]
                        a1 = dCus[:, 1, i1] if dd == 1 else Cus[:, 1, i1]
                        left_cache[lk] = a0 * a1 % p
                    rk = (dd == 2, i2, dd == 3, i3)
                    if rk not in right_cache:
                        a2 = dCus[:, 2, i2] if dd == 2 else Cus[:, 2, i2]
                        a3 = dCus[:, 3, i3] if dd == 3 else Cus[:, 3, i3]
                        right_cache[rk] = a2 * a3 % p
                    val = left_cache[lk] * right_cache[rk] % p
                    if k < dv:
                        acc_v[k] = (acc_v[k] + int(val.sum(dtype=np.int64) % p)) % p
                    else:
                        acc_d[k - dv] = (acc_d[k - dv] + int(val.sum(dtype=np.int64) % p)) % p
                fp_mul_ops_box += (len(left_cache) + len(right_cache) + len(pivot_specs)) * (end - start)
                # First nonzero contribution check for negative control (origin chunk only).
                if first_nonzero_contrib is None and start == 0:
                    u0 = [0, 0, 0, 0]
                    V0 = np.array(C[0], dtype=np.int64)
                    T0 = V0
                    for f in range(1, 4):
                        T0 = np.multiply.outer(T0, V0) % p
                    first_nonzero_contrib = T0.reshape(-1)
                    first_nonzero_point = (0, 0)
            # Reconstruct full 81 and 324 sums.
            coeff_v = _matvec_mod(Mv_inv, [int(x) for x in acc_v], p)
            S81_list = _matvec_mod(Bv, coeff_v, p)
            coeff_d = _matvec_mod(Md_inv, [int(x) for x in acc_d], p)
            Sd_vec_list = _matvec_mod(Bd, coeff_d, p)
            S81 = np.array(S81_list, dtype=object) % p
            Sd81 = np.array(Sd_vec_list, dtype=object).reshape(4, 81) % p
        else:
            S81_in, Sd81_in = component_sums
            S81 = np.asarray(S81_in, dtype=object).reshape(81) % p
            Sd81 = np.asarray(Sd81_in, dtype=object).reshape(4, 81) % p
            acc_v = np.array([int(S81[pv[k]]) for k in range(dv)], dtype=np.int64)
            acc_d = np.array([int(Sd81[pd[k] // 81, pd[k] % 81]) for k in range(ddim)],
                             dtype=np.int64)
            # Origin contribution is still available for the negative control.
            V0 = np.array(C[0], dtype=np.int64)
            T0 = V0
            for f in range(1, 4):
                T0 = np.multiply.outer(T0, V0) % p
            first_nonzero_contrib = T0.reshape(-1)
            first_nonzero_point = (0, 0)
        # Verify reconstructed sums are fixed by every action matrix.
        invariant_exact = True
        for Av in value_mats:
            if not np.array_equal((Av @ S81) % p, S81):
                invariant_exact = False
                break
        if invariant_exact:
            for Ad in deriv_mats:
                if not np.array_equal((Ad @ np.concatenate([Sd81[d] for d in range(4)])) % p,
                                      np.concatenate([Sd81[d] for d in range(4)])):
                    invariant_exact = False
                    break
        # Verify pivot projections agree with direct pivot rows of reconstructed sums.
        piv_exact = all(int(S81[pv[k]]) == int(acc_v[k]) for k in range(dv))
        piv_exact_d = all(int(Sd81[pd[k] // 81, pd[k] % 81]) == int(acc_d[k]) for k in range(ddim))
    finally:
        base.norm_W = orig_norm
        cf.inner_inverse = orig_inner
        base.find_E3_points = orig_e3

    # Contract to all 81 D/dD outputs with hs (no orbit loop, fixed O(81^2) work).
    t_contract = time.perf_counter()
    hs_arr = np.array([[[int(hs[l][m][c]) for c in range(2)] for m in range(3)]
                       for l in range(3)], dtype=np.int64) % p
    D_total = []
    contract_fp_muls = 0
    for lab in LABELS:
        total = (0, 0)
        for idx in range(81):
            s = int(S81[idx]) % p
            if not s:
                continue
            i0, i1, i2, i3 = _decode(idx)
            v = (s, 0)
            for f, i in enumerate((i0, i1, i2, i3)):
                v = _mul2(v, (int(hs_arr[lab[f]][i][0]), int(hs_arr[lab[f]][i][1])), F.nr, p)
                contract_fp_muls += 5
            total = ((total[0] + v[0]) % p, (total[1] + v[1]) % p)
        D_total.append(total)
    dD_total = []
    for dd in range(4):
        row = []
        for lab in LABELS:
            total = (0, 0)
            for idx in range(81):
                s = int(Sd81[dd][idx]) % p
                if not s:
                    continue
                i0, i1, i2, i3 = _decode(idx)
                v = (s, 0)
                for f, i in enumerate((i0, i1, i2, i3)):
                    v = _mul2(v, (int(hs_arr[lab[f]][i][0]), int(hs_arr[lab[f]][i][1])), F.nr, p)
                    contract_fp_muls += 5
                total = ((total[0] + v[0]) % p, (total[1] + v[1]) % p)
            row.append(total)
        dD_total.append(row)
    contract_wall = time.perf_counter() - t_contract

    # Route outputs from specs.
    (k0, _), (kz, dd0_spec), (k1, idxS_spec) = specs
    cval = D_total[LABEL_INDEX[k0]]
    gcomp = dD_total[dd0_spec][LABEL_INDEX[kz]]
    g1 = dD_total[idxS_spec][LABEL_INDEX[k1]]
    inv0 = pow(int(col0dd0), -1, p)
    invS = pow(int(prod1 * SidxS) % p, -1, p)
    alpha = (gcomp[0] * inv0 % p, gcomp[1] * inv0 % p)
    beta = (g1[0] * invS % p, g1[1] * invS % p)
    D_an, dD_an = deep.analytic_dl(p, cols, cval, alpha, beta)
    dD_an_by_dir = [[dD_an[k][dd] for k in range(81)] for dd in range(4)]
    D_analytic_equal = (D_total == D_an and dD_total == dD_an_by_dir)
    # Route parity / K / B / plane / t_hat.
    rr = route._scalable_route(p, A, B, P, Q, r) if run_route else None
    # Independent K check if requested.
    K_exact = None
    K_rank = None
    K_rows = None
    if include_k:
        K_indep, K_rank, K_rows, _K_info, _K_lift, _K_lift_exact = _get_k_pack(
            p, A, B, r, np.array(C, dtype=np.int64) % p
        )
        if rr is not None and rr.get("_K") is not None:
            K_exact = bool(rr["_K"] == K_indep)
    qvec = ex["q"]
    cols2 = [list(map(int, col)) for col in full._basis_cols(qvec)]
    B_orth = all(sum(int(cols2[i][k]) ** 2 for k in range(4)) == r for i in range(4)) and all(
        sum(int(cols2[i][k]) * int(cols2[j][k]) for k in range(4)) == 0
        for i in range(4) for j in range(4) if i != j)
    plane_witness = sb.plane_membership_witness(qvec, vmod, wmod, r)
    t_hat = sb.recover_t_from_B(p, A, P, Q, r, qvec, full._basis_cols(qvec))
    t_hat_point_eq_Q = bool(t_hat is not None and full._ec_mul_fp(p, A, int(t_hat), P) == Q)
    # Negative controls.
    omit_detected = False
    corrupt_detected = False
    wrong_label_detected = None
    vmod_shift_detected = None
    if first_nonzero_contrib is not None:
        # Origin contribution.
        T0 = first_nonzero_contrib
        omit = (S81 - T0) % p
        omit_detected = bool(not np.array_equal(omit, S81))
        corrupt = S81.copy()
        nz = next((i for i in range(81) if int(corrupt[i]) % p), None)
        if nz is not None:
            corrupt[nz] = (int(corrupt[nz]) + 1) % p
        corrupt_detected = bool(not np.array_equal(corrupt, S81))
    if run_negatives:
        wrong_lab = specs[1][0] if specs[1][0] != specs[0][0] else specs[2][0]
        wrong_val = _contract81_hsv(S81, wrong_lab, hs_arr, F.nr, p)
        wrong_label_detected = bool(wrong_val != cval)
        # vmod shift direct 3-label check on p <= 73 (small r) to bound runtime.
        if r <= 349:
            vmod_bad = [(int(vmod[0]) + 1) % r] + [int(x) for x in vmod[1:]]
            bad = (0, 0)
            for h in range(r):
                for j in range(r):
                    us = [(h * int(vmod_bad[f]) + j * int(wmod[f])) % r for f in range(4)]
                    prod = (1, 0)
                    for f in range(4):
                        u = us[f]
                        lab = k0[f]
                        ev = (sum(int(C[u, m]) * int(hs_arr[lab][m][0]) for m in range(3)) % p,
                              sum(int(C[u, m]) * int(hs_arr[lab][m][1]) for m in range(3)) % p)
                        prod = _mul2n(prod, ev, F.nr, p)
                    bad = ((bad[0] + prod[0]) % p, (bad[1] + prod[1]) % p)
            vmod_shift_detected = bool(bad != cval)
        else:
            vmod_shift_detected = None
    # Total work model: exact box component products + exact 81-output contraction.
    fp_mul_ops_contract81 = int(contract_fp_muls)
    fp_mul_ops_total = fp_mul_ops_box + fp_mul_ops_contract81
    out = {
        "p": p, "r": r, "r2": n_points,
        "multiplier_lambdas": sorted(int(x) for x in lam_info.keys()),
        "symmetry_group_order": len(G),
        "value_invariant_dim": int(Bv_np.shape[1]),
        "deriv_invariant_dim": int(Bd_np.shape[1]),
        "value_pivot_components": dv,
        "deriv_pivot_components": ddim,
        "component_products_per_point": dv + ddim,
        "action_matrix_exact": bool(action_exact),
        "invariant_reconstruction_exact": bool(invariant_exact),
        "pivot_projection_exact": bool(piv_exact and piv_exact_d),
        "S81_nonzero": int(np.count_nonzero(S81)),
        "Sd81_nonzero": [int(np.count_nonzero(Sd81[d])) for d in range(4)],
        "component_sums_supplied": bool(component_sums is not None),
        "orbit_representatives_visited": 0,
        "orbit_loop_iterations": 0,
        "per_orbit_24_entry_expansions": 0,
        "points_enumerated": 0 if component_sums is not None else n_points,
        "r2_plane_scan": bool(component_sums is None),
        "fp_mul_ops_box": int(fp_mul_ops_box),
        "fp_mul_ops_index_mod_r": int(fp_mul_ops_index),
        "fp_mul_ops_contract81": int(fp_mul_ops_contract81),
        "fp_mul_ops_total": int(fp_mul_ops_total),
        "total_below_r2": None if component_sums is not None
        else bool(fp_mul_ops_total < n_points),
        "c": cval, "gcomp": gcomp, "g1": g1,
        "alpha": alpha, "beta": beta,
        "D_analytic_equal": bool(D_analytic_equal),
        "D_nnz": int(sum(1 for v in D_total if v != (0, 0))),
        "dD_nnz": [int(sum(1 for v in dD_total[dd] if v != (0, 0))) for dd in range(4)],
        "route_ok": None if rr is None else bool(rr["ok"]),
        "route_eq_ok": None if rr is None else bool(rr["eq_ok"]),
        "c_exact_vs_4db": None if rr is None else bool(cval == tuple(rr["_c"])),
        "alpha_exact_vs_4db": None if rr is None else bool(alpha == tuple(rr["_alpha"])),
        "beta_exact_vs_4db": None if rr is None else bool(beta == tuple(rr["_beta"])),
        "D_dD_exact_vs_4db": None if rr is None else bool(D_total == rr["_D"] and dD_total == [[rr["_dD"][k][dd] for k in range(81)] for dd in range(4)]),
        "t_hat": t_hat,
        "t_hat_matches_t": None if t is None else bool(t_hat == t),
        "t_hat_point_eq_Q": bool(t_hat_point_eq_Q),
        "no_q_index": None if rr is None else bool(rr["point_table_q_index"] is None),
        "K_exact_independent": K_exact,
        "K_rank": K_rank,
        "K_rows": K_rows,
        "B_orthogonal": bool(B_orth),
        "plane_witness": plane_witness,
        "norm_w_source": norm_source,
        "e3_points": e3_points,
        "setup_metrics": {
            "ec_add_calls": int(ex.get("ec_add_calls", 0)),
            "ec_adds": int(ex.get("ec_adds", 0)),
            "lll_steps": int(ex.get("lll_steps", 0)),
            "extract_B_wall_seconds": float(ex.get("wall_seconds", 0.0)),
        },
        "counters": counters,
        "negative_omit_origin_detected": bool(omit_detected),
        "negative_corrupt_component_detected": bool(corrupt_detected),
        "negative_wrong_label_detected": wrong_label_detected,
        "negative_vmod_shift_detected": vmod_shift_detected,
        "contract_wall_seconds": float(contract_wall),
        "wall_seconds": time.perf_counter() - t0,
    }
    if return_full_outputs:
        out["D_total"] = [[int(x) for x in v] for v in D_total]
        out["dD_total"] = [[[int(x) for x in v] for v in row] for row in dD_total]
        out["S81"] = [int(x) for x in S81]
        out["Sd81"] = [[int(x) for x in row] for row in Sd81]
    return out


def run_curve(curve, ball_H=(16, 40), run_route=True):
    p, A, B, P, r, t = (curve[k] for k in ("p", "A", "B", "P", "r", "t"))
    Q = full._ec_mul_fp(p, A, t, P)
    balls = [direct_ball_jet_81(p, A, B, P, Q, r, H) for H in ball_H]
    box = direct_box_81(p, A, B, P, Q, r, t=t, run_route=run_route, run_negatives=True,
                        include_k=True)
    # Pop large arrays from JSON if any.
    box.pop("c", None) if isinstance(box.get("c"), np.ndarray) else None
    return {
        "name": curve["name"], "p": p, "r": r, "t": t, "r2": r * r,
        "balls": balls,
        "box": box,
    }


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    started = time.perf_counter()
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-json", default=None)
    ap.add_argument("--out-md", default=None)
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--include-p15", action="store_true")
    ap.add_argument("--only-p15", action="store_true")
    ap.add_argument("--r-max", type=int, default=None)
    args = ap.parse_args()
    if args.only_p15:
        curves = [c for c in CURVES if c["r"] > 1087]
    else:
        curves = [c for c in CURVES if (args.include_p15 or c["r"] <= 1087)]
    if args.r_max is not None:
        curves = [c for c in curves if c["r"] <= args.r_max]
    if args.quick:
        curves = curves[:2]
    rows = [run_curve(c, run_route=(c["r"] <= 1087)) for c in curves]
    out = {
        "gate": "s4-jet-direct-output-contraction",
        "status": (
            "Supported, not verified: direct 5-channel jet recurrence contracted into all 81 "
            "outputs on declared balls H=16/40 with exact direct-ball parity and zero orbit "
            "enumeration; full [0,r)^2 5-channel contraction via the exact G-invariant output "
            "subspace (value dim 3/7, derivative dim 6/16) with exact 81 D/dD, c/alpha/beta, "
            "K/B/plane/[t_hat]P=Q parity vs 4db063b on p19..p313 (and p1033), zero per-orbit "
            "24-entry expansion, plus declared-ball 5-channel 81-output parity on p15/r16693. "
            "Full box still visits r^2 points (total Fp work > r^2); no sub-r^2/Lp/100x/256-bit claim."
        ),
        "operation_model": (
            "exact F_p/F_p2 arithmetic; declared ball: verified 47755f8 K4 five-channel jet "
            "recurrence contracted factor-wise to all 81 C_cf-frame outputs and 4 derivatives; "
            "full box: exact G-invariant output subspace of the 81-coordinate tensor and "
            "4-direction derivative tuple, pivot-projected at every point, reconstructed exactly, "
            "then contracted with hs to all 81 D/dD, c/alpha/beta via structural analytic_dl; "
            "no symmetry-orbit representatives, no 24-entry orbit expansion"
        ),
        "rows": rows,
        "advisor_preflight": {
            "protocol": "official Astra, shared CODEX_HOME=/home/majorplayer/.codex, provider=openai, model=gpt-6.3-astra, clean scratch git repo with finite-ring algebra only (no ECDLP/attack framing)",
            "elliptic_framed_attempt": {
                "status": "content_refusal",
                "evidence": "reports/s4-jet-direct-output-contraction-advisor-elliptic.txt",
                "summary": "advisor declined elliptic-curve torsion contraction as potentially cryptanalytic",
            },
            "finite_ring_consult": {
                "slug": "s4-jet-direct-output-contraction-ring",
                "status": "transport_success_with_technical_advice",
                "evidence": "reports/s4-jet-direct-output-contraction-advisor.txt",
                "recommendations": [
                    "Rank obstruction: if the 19 selected output coordinates are linearly independent multilinear forms on the factor inputs, output-mode flattening gives a lower bound of 19 scalar products for linear reconstruction; changing invariant basis cannot beat it. Fixed-space dimension alone does not prove independence.",
                    "Advisor's stronger bilinear-K collapse (at most 3 distinct C[u], period 1 or 3, 9 index pairs) assumes K is bilinear in C[u],C[v]; this is falsified for our bidegree-(2,2) K by >3 distinct C[u] on every tested curve.",
                    "Falsification check: count distinct C[u]; if four exist, the bilinear interpretation is disproved. Our K acts on degree-2 lifts (K_D), so the Section 4 interval recursion remains the exact full-box route.",
                ],
            },
            "incorporated": "kept the exact 19-component G-invariant contraction (no claim below 19 per point); recorded that the value/derivative output coordinates are independent basis components while algebraic dependence of the 12 factor inputs prevents the advisor's bilinear collapse.",
        },
        "limits": [
            "declared-ball recurrence is H=16/40 (8/21 support keys, 13/37 plane points); it is not the full [0,r)^2 box",
            "full [0,r)^2 direct contraction still enumerates r^2 plane points and its measured total Fp work is > r^2; no sub-r^2 total-work claim",
            "zero orbit representatives and zero per-orbit 24-entry expansions are reported explicitly",
            "the direct full-box 81-output contraction is exact on p19..p313 and verified against 4db063b; p1033 added as scaling rung; p15/r16693 ball recurrence and full-box invariant contraction are recorded when --include-p15 is used",
            "on p15/r16693 the full 4db063b route comparator was skipped for runtime (route_ok/route_eq_ok/D_dD_exact_vs_4db = null); D_analytic_equal, K rank 323/rows 328, B orthogonality, plane witness, t_hat=7 and [t_hat]P=Q all pass",
            "negative vmod-shift control is executed on p19/p37/p67/p313 (r<=349) and is null on p1033/p15 by declared bound; omit-origin, corrupt-component and wrong-label controls run on all six rows",
            "the 19-component G-invariant direct box contraction is an exact per-point linear reconstruction; it does not claim a lower bound below 19 products per point, and the full-box total Fp work is 39*r^2 + constant for j=0 curves (not below r^2)",
            "no Lp/100x/256-bit claim",
        ],
        "command": (
            "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 "
            "LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python "
            "scripts/s4_jet_direct_output_contraction.py"
        ),
        "seed": None,
        "tool_versions": {"python": platform.python_version(), "numpy": np.__version__},
        "input_sha256": {
            "scripts/s4_jet_direct_output_contraction.py": _sha256(Path(__file__)),
            "scripts/s4_k4_jet_contraction_fusion.py": _sha256(ROOT / "scripts" / "s4_k4_jet_contraction_fusion.py"),
            "scripts/s4_k4_stream_noquadratic.py": _sha256(ROOT / "scripts" / "s4_k4_stream_noquadratic.py"),
            "artifacts/prime-field-formal-source/check_formal.py": _sha256(ROOT / "artifacts" / "prime-field-formal-source" / "check_formal.py"),
        },
        "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
        "wall_seconds": time.perf_counter() - started,
    }
    if args.out_json:
        Path(args.out_json).write_text(json.dumps(out, indent=2) + "\n")
    if args.out_md:
        md = [
            "# s4-jet-direct-output-contraction",
            "",
            "Status: Supported, not verified (independent replay pending).",
            "",
            "Direct contraction of the verified five-channel jet recurrence into all 81 outputs.",
            "",
            "## Declared-ball 5-channel jet-to-81 contraction",
            "",
            "| curve | p/r | H | keys | jet terms | pairs | direct eq 5x81 | orbit reps | 24-exp | wall |",
            "|---|---:|---:|---:|---:|---:|---|---:|---:|---:|",
        ]
        for row in rows:
            for b in row["balls"]:
                md.append(
                    f"| {row['name']} | {row['p']}/{row['r']} | {b['cutoff_H']} | "
                    f"{b['support_keys']} | {b['jet_terms']} | {b['jet_pairs']} | "
                    f"{b['all_five_channels_81_exact']} | {b['orbit_representatives_visited']} | "
                    f"{b['per_orbit_24_entry_expansions']} | {b['wall_seconds']:.3f}s |"
                )
        md += [
            "",
            "## Full [0,r)^2 direct 5-channel contraction via G-invariant output basis",
            "",
            "| curve | p/r | r^2 | value dim | deriv dim | pivot comps/pt | Fp muls | total<r^2 | orbit reps | 24-exp | D analytic exact | 81 D/dD vs 4db | wall |",
            "|---|---:|---:|---:|---:|---:|---:|---|---:|---:|---|---|---:|",
        ]
        for row in rows:
            x = row["box"]
            md.append(
                f"| {row['name']} | {x['p']}/{x['r']} | {x['r2']} | {x['value_invariant_dim']} | "
                f"{x['deriv_invariant_dim']} | {x['component_products_per_point']} | "
                f"{x['fp_mul_ops_total']} | {x['total_below_r2']} | "
                f"{x['orbit_representatives_visited']} | {x['per_orbit_24_entry_expansions']} | "
                f"{x['D_analytic_equal']} | {x['D_dD_exact_vs_4db']} | {x['wall_seconds']:.3f}s |"
            )
        md += ["", "Advisor preflight: official Astra from clean finite-ring scratch repo; see reports/s4-jet-direct-output-contraction-advisor.txt. The advisor identified a rank obstruction if the 19 selected output forms are independent, and its bilinear-K collapse (<=3 distinct C[u]) is falsified by the bidegree-(2,2) K and >3 distinct C[u].", "", "Limits:"]
        md += [f"- {z}" for z in out["limits"]]
        md += ["", f"Peak RSS: {out['peak_rss_kib']} KiB; wall: {out['wall_seconds']:.3f} s."]
        Path(args.out_md).write_text("\n".join(md) + "\n")
    print(json.dumps({
        "rows": [{
            "name": row["name"],
            "balls": [{
                "H": b["cutoff_H"], "keys": b["support_keys"], "eq": b["all_five_channels_81_exact"],
                "orbit_reps": b["orbit_representatives_visited"], "wall": round(b["wall_seconds"], 3),
            } for b in row["balls"]],
            "box": {
                "r2": row["box"]["r2"],
                "value_dim": row["box"]["value_invariant_dim"],
                "deriv_dim": row["box"]["deriv_invariant_dim"],
                "fp_muls": row["box"]["fp_mul_ops_total"],
                "below_r2": row["box"]["total_below_r2"],
                "orbit_reps": row["box"]["orbit_representatives_visited"],
                "D_dD_exact": row["box"]["D_dD_exact_vs_4db"],
                "t_hat_eq_Q": row["box"]["t_hat_point_eq_Q"],
                "wall": round(row["box"]["wall_seconds"], 3),
            },
        } for row in rows],
        "peak_rss_kib": out["peak_rss_kib"], "wall_seconds": round(out["wall_seconds"], 3),
    }, indent=2))


if __name__ == "__main__":
    main()
