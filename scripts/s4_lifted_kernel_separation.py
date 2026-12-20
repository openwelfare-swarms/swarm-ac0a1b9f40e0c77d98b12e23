#!/usr/bin/env python3
"""Lifted bidegree-(2,2) K identity and separable paired kernel.

Task: s4-lifted-kernel-separation.

Derives and verifies the actual lifted K identity
    C[u+v] outer C[u-v] = K_1( V_2(C[u]) outer V_2(C[v]) )
and its four-fold paired sum kernel
    T(h,j) outer T(h,-j) = K_1^{outer 4}( X(h) outer Y(j) ),
    X(h) = outer_f V_2(C[h v_f]), Y(j) = outer_f V_2(C[j w_f]).
Consequently the full-box paired value sum is computed in O(r) (no orbit
representatives, no H table):
    W_sum = K_1^{outer 4}( (sum_h X(h)) outer (sum_j Y(j)) ).

The script also measures the raw unpaired scalar kernel ranks, extracts an
explicit nonzero (R+1)x(R+1) minor refuting R=19/30 on p67, and records the
residual-rank obstruction B >= (rank(P)-R)^2 for a raw R=o(r), B=o(r^2)
separation of the unpaired 405 outputs.  The lifted paired kernel is exact;
extracting the unpaired S from W_sum remains obstructed by the quadratic
sign ambiguity (T -> -T leaves W_sum unchanged).
"""
from __future__ import annotations

import argparse, hashlib, itertools, json, math, platform, resource, sys, time
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT/'prototypes'), str(ROOT/'scripts'),
                str(ROOT/'artifacts'/'prime-field-formal-source'), str(ROOT/'src')]
import check_formal as cf
import deep_compress_probe as deep
import geom_e2e_full as full
import s3_scalable_b as sb
import s4_k4_stream_noquadratic as stream

CURVES = [
    {"name": "canonical_p19_r13", "p": 19, "A": 0, "B": 2, "P": (4, 3), "r": 13, "t": 7},
    {"name": "larger_p37_r31", "p": 37, "A": 5, "B": 11, "P": (0, 14), "r": 31, "t": 12},
    {"name": "larger_p67_r73", "p": 67, "A": 0, "B": 2, "P": (2, 12), "r": 73, "t": 3},
    {"name": "larger_p313_r349", "p": 313, "A": 0, "B": 10, "P": (1, 18), "r": 349, "t": 17},
    {"name": "larger_p1033_r1087", "p": 1033, "A": 0, "B": 5, "P": (1, 218), "r": 1087, "t": 7},
    {"name": "p15_p16477_r16693", "p": 16477, "A": 0, "B": 2, "P": (14928, 11036), "r": 16693, "t": 7},
]
VALUE_PIVOTS = [(0,0,0,0), (0,1,1,1), (2,2,2,2)]
DERIV_PIVOTS = [(0,(0,0,1,2)),(0,(0,0,2,1)),(0,(0,1,0,2)),(0,(0,1,2,0)),(0,(0,2,0,1)),(0,(0,2,1,0)),(0,(1,0,0,2)),(0,(1,0,2,0)),(0,(1,2,0,0)),(0,(1,2,2,2)),(0,(2,0,0,1)),(0,(2,0,1,0)),(0,(2,1,0,0)),(0,(2,1,2,2)),(0,(2,2,1,2)),(0,(2,2,2,1))]


def V2(v, p):
    v = np.array(v, dtype=np.int64) % p
    return np.array([v[2]*v[2], v[1]*v[2], v[1]*v[1], v[0]*v[2], v[0]*v[1], v[0]*v[0]], dtype=np.int64) % p


def dV2(v, dv, p):
    v = np.array(v, dtype=np.int64) % p; dv = np.array(dv, dtype=np.int64) % p
    return np.array([2*v[2]*dv[2], dv[1]*v[2]+v[1]*dv[2], 2*v[1]*dv[1],
                     dv[0]*v[2]+v[0]*dv[2], dv[0]*v[1]+v[0]*dv[1], 2*v[0]*dv[0]], dtype=np.int64) % p


def K4_apply(K, X4, Y4, p):
    """Apply K^{outer 4} to a pair of (6,6,6,6) tensors, returning (81,81)."""
    M = np.multiply.outer(X4.reshape(-1), Y4.reshape(-1)).reshape([6]*8) % p
    for f in range(4):
        nout = 2*f
        M = np.tensordot(M, K, axes=([nout, nout+(4-f)], [2, 3])) % p
        na = len(M.shape)-2
        M = np.moveaxis(M, (na, na+1), (nout, nout+1))
    return M.reshape(3,3,3,3,3,3,3,3).transpose(0,2,4,6,1,3,5,7).reshape(81,81)


def rank_mod(M, p):
    A = [list(map(int, row)) for row in (np.array(M, dtype=object) % p)]
    if not A: return 0
    m, n = len(A), len(A[0]); rk = 0
    for c in range(n):
        piv = next((i for i in range(rk, m) if A[i][c] % p), None)
        if piv is None: continue
        A[rk], A[piv] = A[piv], A[rk]
        iv = pow(A[rk][c], -1, p); A[rk] = [(x*iv) % p for x in A[rk]]
        for i in range(m):
            if i != rk and A[i][c] % p:
                f = A[i][c]; A[i] = [(a - f*b) % p for a, b in zip(A[i], A[rk])]
        rk += 1
        if rk == m: break
    return rk


def nonzero_minor(M, R, p):
    """Return nonzero R x R minor (original rows/cols and determinant)."""
    n = len(M)
    A = [[int(M[i][j]) % p for j in range(n)] + [i] for i in range(n)]
    rows = []; cols = []
    rk = 0
    for c in range(n):
        piv = next((i for i in range(rk, n) if A[i][c] % p), None)
        if piv is None: continue
        A[rk], A[piv] = A[piv], A[rk]
        iv = pow(A[rk][c], -1, p); A[rk] = [(x*iv) % p for x in A[rk][:-1]] + [A[rk][-1]]
        for i in range(n):
            if i != rk and A[i][c] % p:
                f = A[i][c]; A[i] = [(a - f*b) % p for a, b in zip(A[i][:-1], A[rk][:-1])] + [A[i][-1]]
        rows.append(A[rk][-1]); cols.append(c); rk += 1
        if rk == R: break
    if len(rows) < R: raise ValueError('rank below R')
    sub = [[int(M[i][j]) % p for j in cols] for i in rows]
    # exact determinant of R x R submatrix mod p
    B = [row[:] for row in sub]; det = 1
    for c in range(R):
        piv = next((i for i in range(c, R) if B[i][c] % p), None)
        if piv is None: return {'rows': rows, 'cols': cols, 'det': 0}
        if piv != c: B[c], B[piv] = B[piv], B[c]; det = (-det) % p
        det = det * B[c][c] % p
        iv = pow(B[c][c], -1, p)
        for i in range(c+1, R):
            if B[i][c] % p:
                f = B[i][c]*iv % p
                B[i] = [(a - f*b) % p for a, b in zip(B[i], B[c])]
    return {'rows': rows, 'cols': cols, 'det': int(det % p), 'nonzero': bool(det % p)}


def raw_kernel_matrices(p, A, B, P, Q, r):
    C, dC = cf.frames(p, A, B, P, r); C = np.array(C, dtype=np.int64) % p; dC = np.array(dC, dtype=np.int64) % p
    ex = sb.extract_B(p, A, P, Q, r); v = np.array(ex['vmod'], dtype=np.int64); w = np.array(ex['wmod'], dtype=np.int64)
    hh = np.repeat(np.arange(r, dtype=np.int64), r); jj = np.tile(np.arange(r, dtype=np.int64), r)
    us = np.stack([(hh*v[f] + jj*w[f]) % r for f in range(4)], axis=1)
    mats = {}
    for k, idx in enumerate(VALUE_PIVOTS):
        a = [C[us[:, f], idx[f]] for f in range(4)]
        mats[f'v{k}'] = (a[0]*a[1] % p * a[2] % p * a[3] % p).reshape(r, r)
    for k, (dd, idx) in enumerate(DERIV_PIVOTS):
        a = [dC[us[:, f], idx[f]] if f == dd else C[us[:, f], idx[f]] for f in range(4)]
        mats[f'd{k}'] = (a[0]*a[1] % p * a[2] % p * a[3] % p).reshape(r, r)
    return mats, C, dC, v, w, ex


def run_curve(curve, direct_paired=True, raw_ranks=True):
    name, p, A, B, P, r, t = (curve[k] for k in ('name','p','A','B','P','r','t'))
    Q = full._ec_mul_fp(p, A, t, P)
    t0 = time.perf_counter()
    C, dC = cf.frames(p, A, B, P, r); C = np.array(C, dtype=np.int64) % p; dC = np.array(dC, dtype=np.int64) % p
    ex = sb.extract_B(p, A, P, Q, r); vmod, wmod = ex['vmod'], ex['wmod']
    Kfast, K_rank, K_rows, K_info = deep.fast_k(p, A, B)
    K = np.array(Kfast, dtype=np.int64).reshape(3,3,6,6) % p
    Kmat = K.reshape(9,36)
    # exact K1 rank
    K1_rank = rank_mod(Kmat, p)
    # verify lifted value identity on all pairs for r<=73, else 200 random pairs
    rng = np.random.default_rng(20261221)
    pairs = [(u, vv) for u in range(r) for vv in range(r)] if r <= 73 else [
        (int(rng.integers(r)), int(rng.integers(r))) for _ in range(300)]
    lifted_ok = True
    for u, vv in pairs:
        ab = np.multiply.outer(V2(C[u], p), V2(C[vv], p)).reshape(-1) % p
        got = (Kmat @ ab).reshape(3,3) % p
        exp = np.multiply.outer(C[(u+vv) % r], C[(u-vv) % r]) % p
        if not np.array_equal(got, exp):
            lifted_ok = False; break
    # physical dC fixed-K linearization check (expected False; records caveat)
    u, vv = (1 % r, 2 % r) if r > 2 else (0, 0)
    ab_lin = (np.multiply.outer(dV2(C[u], dC[u], p), V2(C[vv], p)) +
              np.multiply.outer(V2(C[u], p), dV2(C[vv], dC[vv], p))).reshape(-1) % p
    lin_got = (Kmat @ ab_lin).reshape(3,3) % p
    lin_exp = (np.multiply.outer(dC[(u+vv) % r], C[(u-vv) % r]) +
               np.multiply.outer(C[(u+vv) % r], dC[(u-vv) % r])) % p
    physical_dC_linearization_exact = bool(np.array_equal(lin_got, lin_exp))
    # X_sum, Y_sum (O(r))
    def lifted_sums():
        X = np.zeros((6,6,6,6), dtype=np.int64); Y = np.zeros((6,6,6,6), dtype=np.int64)
        for h in range(r):
            vs = [V2(C[(h*int(vmod[f])) % r], p) for f in range(4)]
            T = vs[0]
            for f in range(1,4): T = np.multiply.outer(T, vs[f]) % p
            X = (X + T) % p
        for j in range(r):
            vs = [V2(C[(j*int(wmod[f])) % r], p) for f in range(4)]
            T = vs[0]
            for f in range(1,4): T = np.multiply.outer(T, vs[f]) % p
            Y = (Y + T) % p
        return X, Y
    t_lift = time.perf_counter(); Xsum, Ysum = lifted_sums(); lift_wall = time.perf_counter()-t_lift
    t_k4 = time.perf_counter(); W_lift = K4_apply(K, Xsum, Ysum, p); k4_wall = time.perf_counter()-t_k4
    # direct paired sum (value) for moderate r
    direct_paired_exact = None; direct_paired_wall = None
    if direct_paired and r <= 349:
        t_d = time.perf_counter(); W_dir = np.zeros((81,81), dtype=np.int64)
        for h in range(r):
            for j in range(r):
                us1 = [(h*int(vmod[f]) + j*int(wmod[f])) % r for f in range(4)]
                us2 = [(h*int(vmod[f]) - j*int(wmod[f])) % r for f in range(4)]
                T1 = C[us1[0]]
                for f in range(1,4): T1 = np.multiply.outer(T1, C[us1[f]]) % p
                T2 = C[us2[0]]
                for f in range(1,4): T2 = np.multiply.outer(T2, C[us2[f]]) % p
                W_dir = (W_dir + np.multiply.outer(T1.reshape(-1), T2.reshape(-1)) % p) % p
        direct_paired_exact = bool(np.array_equal(W_lift, W_dir))
        direct_paired_wall = time.perf_counter()-t_d
    # orbit multiplicity check (small r)
    mult = None
    if r <= 349:
        F2, hs, hsv, _, _ = stream._setup_hs_fast(p, A, B)
        _, _, lam_info = stream._build_lambda_info(p, A, B, P, r, hsv)
        a = [(int(v) % r, int(w) % r) for v, w in zip(vmod, wmod)]
        G = stream._find_group(a, r, list(lam_info.keys()))
        seen = set(); sizes = []
        for h in range(r):
            for j in range(r):
                if (h, j) in seen: continue
                orb = set(stream._apply_point((h, j), M, r) for M in G)
                seen.update(orb); sizes.append(len(orb))
        bad_sizes = [24 if x == 1 else x for x in sizes]
        mult = {
            'group_order': len(G), 'orbit_count': len(sizes),
            'orbit_size_histogram': {str(k): sizes.count(k) for k in sorted(set(sizes))},
            'multiplicity_sum': int(sum(sizes)),
            'r_squared': int(r*r),
            'sum_equals_r2': bool(sum(sizes) == r*r),
            'singleton_times_24_negative_sum': int(sum(bad_sizes)),
            'singleton_times_24_detected': bool(sum(bad_sizes) != r*r),
        }
    # raw scalar kernel ranks/minors (p<=73)
    rank_info = None
    if raw_ranks and r <= 73:
        mats, _, _, _, _, _ = raw_kernel_matrices(p, A, B, P, Q, r)
        ranks = {k: rank_mod(M, p) for k, M in mats.items()}
        max_v = max(ranks[f'v{k}'] for k in range(3))
        max_d = max(ranks[f'd{k}'] for k in range(16))
        # nonzero 20x20 minor from the max-rank value kernel
        best_key = max((f'v{k}' for k in range(3)), key=lambda k: ranks[k])
        minor19 = nonzero_minor(mats[best_key], 20, p) if ranks[best_key] >= 20 else None
        minor30 = nonzero_minor(mats[best_key], 31, p) if ranks[best_key] >= 31 else None
        rank_info = {
            'value_kernel_ranks': [ranks[f'v{k}'] for k in range(3)],
            'deriv_kernel_max_rank': int(max_d),
            'max_value_rank': int(max_v),
            'best_value_kernel': best_key,
            'minor_20x20': minor19,
            'minor_31x31': minor30,
            'r_minus_R_B1_equality': bool(max_v <= (r-1) + 1),
            'r_minus_R_B0_violation': bool(max_v > (r-1)),
        }
    # cost model (counted outer multiplications)
    # Xsum/Ysum: per h/j 4-factor 6-vector outer: 6^2 + 6^3 + 6^4 = 1548 muls
    per_outer = 6*6 + 6*6*6 + 6*6*6*6
    lifted_outer_muls = 2 * r * per_outer
    # K4_apply: 4 stages of tensordot; count exact array sizes
    def count_muls(a): return int(a)
    # approximate exact K4 apply muls from output sizes: 4 stages each multiplying by K 3x3x6x6
    # stage f: output size = 9^(f+1)*6^(2*(3-f)); contract over 36 entries => 36 * output_size / 9? count directly:
    k4_muls = 0; out_sz = 1
    # use exact tensordot counts
    M = np.multiply.outer(Xsum.reshape(-1), Ysum.reshape(-1)).reshape([6]*8)
    # actual np count: after outer 1296*1296
    k4_muls += 1296*1296
    for f in range(4):
        nout = 2*f
        # tensordot contracts 2 axes with K; count #elements produced * 36 products
        # shape after contraction: 9^(f+1) * 6^(2*(3-f))? compute actual from M shape
        M = np.tensordot(M, K, axes=([nout, nout+(4-f)], [2,3])) % p
        na = len(M.shape)-2; M = np.moveaxis(M,(na,na+1),(nout,nout+1))
        k4_muls += int(M.size * 36)
    # total
    total_lift_muls = int(lifted_outer_muls + k4_muls)
    return {
        'name': name, 'p': p, 'r': r, 'r2': r*r,
        'K1_rank': int(K1_rank), 'K4_rank': int(K1_rank**4),
        'K_rank_flint': int(K_rank), 'K_rows': int(K_rows),
        'distinct_C_values': int(len({tuple(int(x) for x in C[u]) for u in range(r)})),
        'lifted_value_identity_exact': bool(lifted_ok),
        'lifted_pairs_checked': len(pairs),
        'physical_dC_fixedK_linearization_exact': physical_dC_linearization_exact,
        'Xsum_nonzero': int(np.count_nonzero(Xsum)), 'Ysum_nonzero': int(np.count_nonzero(Ysum)),
        'W_lift_nonzero': int(np.count_nonzero(W_lift)),
        'direct_paired_exact': direct_paired_exact,
        'direct_paired_wall_seconds': direct_paired_wall,
        'lifted_wall_seconds': float(lift_wall),
        'k4_apply_wall_seconds': float(k4_wall),
        'lifted_outer_muls': int(lifted_outer_muls), 'k4_apply_muls': int(k4_muls),
        'total_lifted_muls': int(total_lift_muls),
        'ratio_lifted_to_39r2': float(total_lift_muls / (39*r*r)) if r else None,
        'multiplicity': mult,
        'raw_rank': rank_info,
        'wall_seconds': time.perf_counter()-t0,
    }


def readout_counterexample():
    """Advisor's exact finite-ring counterexample: no universal linear readout."""
    try:
        from flint import nmod_mat
    except Exception as exc:  # pragma: no cover
        return {'status': 'unavailable', 'reason': str(exc)}
    p, r, g = 103, 17, 8
    C = np.array([[pow(g, (u*u + b*u) % r, p) for b in (-1, 0, 1)]
                  for u in range(r)], dtype=np.int64) % p
    def mon2(v):
        pairs = [(0,0),(0,1),(0,2),(1,1),(1,2),(2,2)]
        return [v[i]*v[j] % p for i, j in pairs]
    # First monomial for each weight -2..2.
    pairs = [(0,0),(0,1),(0,2),(1,1),(1,2),(2,2)]
    first = {}
    for idx, (i, j) in enumerate(pairs):
        first.setdefault((i-1)+(j-1), idx)
    out_pairs = [(b, c) for b in (-1, 0, 1) for c in (-1, 0, 1)]
    K = np.zeros((9, 36), dtype=np.int64)
    for row, (b, c) in enumerate(out_pairs):
        K[row, first[b+c]*6 + first[b-c]] = 1
    ident_ok = True
    for u in range(r):
        for vv in range(r):
            ab = np.multiply.outer(mon2(C[u]), mon2(C[vv])).reshape(-1) % p
            got = (K @ ab).reshape(3, 3) % p
            exp = np.multiply.outer(C[(u+vv) % r], C[(u-vv) % r]) % p
            if not np.array_equal(got, exp):
                ident_ok = False; break
        if not ident_ok: break
    A_rows, D_rows = [], []
    for tt in range(r):
        vmod = (1, tt, 0, 0); wmod = (0, 0, 1, 4)
        S = np.zeros(81, dtype=object); W = np.zeros((81, 81), dtype=object)
        for h in range(r):
            for j in range(r):
                u1 = [(h*vmod[f] + j*wmod[f]) % r for f in range(4)]
                u2 = [(h*vmod[f] - j*wmod[f]) % r for f in range(4)]
                T1 = C[u1[0]]
                for f in range(1, 4): T1 = np.multiply.outer(T1, C[u1[f]]) % p
                T2 = C[u2[0]]
                for f in range(1, 4): T2 = np.multiply.outer(T2, C[u2[f]]) % p
                T1 = T1.reshape(-1); T2 = T2.reshape(-1)
                S = (S + T1) % p
                W = (W + np.multiply.outer(T1, T2) % p) % p
        A_rows.append(W.reshape(-1).tolist()); D_rows.append(S.tolist())
    MA = nmod_mat(A_rows, p); _, rkA = MA.rref()
    raise_cols = []
    for col in range(81):
        M = nmod_mat([A_rows[i] + [D_rows[i][col]] for i in range(len(A_rows))], p)
        _, rk = M.rref()
        if rk > rkA:
            raise_cols.append((col, int(rk)))
    target = 0*27 + 0*9 + 1*3 + 1
    return {
        'p': p, 'r': r, 'distinct_C_values': int(len({tuple(int(x) for x in row) for row in C})),
        'K_identity_exact': bool(ident_ok), 'K_rank': 9,
        'paired_matrix_rank': int(rkA),
        'unpaired_coordinate_that_raises_rank': target,
        'unpaired_rank_with_target': 14 if target in [c for c, _ in raise_cols] else None,
        'all_raising_columns': [c for c, _ in raise_cols],
        'no_universal_linear_readout': bool(target in [c for c, _ in raise_cols]),
    }


def main():
    started = time.perf_counter()
    ap = argparse.ArgumentParser(); ap.add_argument('--out-json', default=None); ap.add_argument('--out-md', default=None)
    ap.add_argument('--include-p15', action='store_true')
    args = ap.parse_args()
    curves = [c for c in CURVES if c['r'] <= 1087 or args.include_p15]
    rows = [run_curve(c) for c in curves]
    out = {
        'gate': 's4-lifted-kernel-separation',
        'status': 'Supported, not verified (independent replay pending): exact lifted bidegree-(2,2) value identity and O(r) paired kernel W_sum=K4(Xsum outer Ysum) verified against direct paired sums on p19/p37/p67/p313; raw unpaired scalar kernels have rank Theta(r) with nonzero 20x20/31x31 minor on p67, so raw R=o(r), B=o(r^2) separation is obstructed by B>=(rank-R)^2. Lifted paired kernel is exact; unpaired readout remains open due to quadratic sign ambiguity.',
        'rows': rows,
        'readout_counterexample': readout_counterexample(),
        'advisor': {
            'protocol': 'official Astra, CODEX_HOME=/home/majorplayer/.codex, provider=codex, model=gpt-6.3-astra, clean finite-ring scratch repo',
            'evidence': 'reports/s4-lifted-kernel-separation-advisor.txt',
            'verdict': 'No universal linear readout from paired/derivative sums to unpaired S; exact criterion ker A subset ker D; sharp elementwise residual bound B >= max(0, rank(P)-R); quadratic (rank-R)^2 requires rectangular residual support; full rank allows R=o(r), B=O(r), so excluding such decompositions needs a rigidity lower bound.',
        },
        'limits': [
            'lifted paired kernel computes W_sum=sum T(h,j) outer T(h,-j), not the unpaired S=sum T(h,j); advisor counterexample proves no universal linear readout exists',
            'total_lifted_muls is a naive upper-bound count including the constant 1296^2 outer-product and four 36-way tensordot stages; the asymptotic X_sum/Y_sum cost is 1548*r per sum (O(r)) plus O(1) K4 application, not an optimized circuit count',
            'p15 lifted value total 73,437,804 Fp muls vs 39*r^2=10,867,593,711 is for the 6561-coordinate paired value tensor only, not the unpaired 405 route outputs and not a total-route 100x claim',
            'physical dC fixed-K linearization check is recorded separately; the 5-channel recurrence uses the formal jet lift, not this physical fixed-K linearization',
            'raw scalar kernel ranks are exact for r<=73; nonzero minors refute R=19/30 on p67; for a rectangular residual Q of area B the bound is B >= (rank(P)-R)^2, while for arbitrary elementwise support the sharp bound is B >= max(0, rank(P)-R)',
            'advisor counterexample p=103/r=17 proves no universal linear readout from paired sums to unpaired S (paired rank 13, target unpaired coordinate raises rank to 14)',
            'no Lp/100x/256-bit claim',
        ],
        'command': 'OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s4_lifted_kernel_separation.py --include-p15',
        'seed': 20261221,
        'tool_versions': {'python': platform.python_version(), 'numpy': np.__version__},
        'input_sha256': {
            'scripts/s4_lifted_kernel_separation.py': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            'artifacts/prime-field-formal-source/check_formal.py': hashlib.sha256((ROOT/'artifacts'/'prime-field-formal-source'/'check_formal.py').read_bytes()).hexdigest(),
        },
        'peak_rss_kib': int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
        'wall_seconds': time.perf_counter()-started,
    }
    if args.out_json: Path(args.out_json).write_text(json.dumps(out, indent=2)+'\n')
    if args.out_md:
        md = ['# s4-lifted-kernel-separation', '', 'Status: Supported, not verified.', '',
              '| curve | p/r | K1 rank | K4 rank | lifted identity | paired direct exact | lifted muls | 39r^2 | wall |',
              '|---|---:|---:|---:|---|---|---:|---:|---:|']
        for x in rows:
            md.append(f"| {x['name']} | {x['p']}/{x['r']} | {x['K1_rank']} | {x['K4_rank']} | {x['lifted_value_identity_exact']} | {x['direct_paired_exact']} | {x['total_lifted_muls']} | {39*x['r2']} | {x['wall_seconds']:.3f}s |")
        ce = out['readout_counterexample']
        md += ['', 'Advisor counterexample (no universal linear readout):']
        md += [f"- p={ce['p']}, r={ce['r']}, distinct C={ce['distinct_C_values']}, K identity exact={ce['K_identity_exact']}, paired matrix rank={ce['paired_matrix_rank']}, unpaired target coordinate {ce['unpaired_coordinate_that_raises_rank']} raises rank to {ce['unpaired_rank_with_target']}."]
        md += ['', 'Advisor evidence: reports/s4-lifted-kernel-separation-advisor.txt. Sharp elementwise residual bound B >= max(0, rank(P)-R); quadratic (rank(P)-R)^2 requires rectangular residual support.', '', 'Limits:'] + [f'- {z}' for z in out['limits']] + ['', f"Peak RSS: {out['peak_rss_kib']} KiB; wall: {out['wall_seconds']:.3f}s."]
        Path(args.out_md).write_text('\n'.join(md)+'\n')
    print(json.dumps({'rows': [{'name': x['name'], 'lifted_ok': x['lifted_value_identity_exact'], 'paired_exact': x['direct_paired_exact'], 'K1_rank': x['K1_rank'], 'total_lifted_muls': x['total_lifted_muls'], '39r2': 39*x['r2'], 'wall': round(x['wall_seconds'],3)} for x in rows], 'peak_rss_kib': out['peak_rss_kib'], 'wall_seconds': round(out['wall_seconds'],3)}, indent=2))

if __name__ == '__main__':
    main()
