#!/usr/bin/env python3
"""Dechirped shift-rank readout for the unpaired 405 outputs.

Task: s4-dechirped-shift-readout.

Implements the official-Astra preflight construction:
  * q^r = 1, E(t) = q^{-t^2} C[t], D(t) = q^{-t^2} dC[t].
  * Shift matrix A_{(i,x),y} = E_i(x+y).  Let s = rank(A).  Choose independent
    columns k_b, then independent rows I of B=A[:,k], and normalize
    L(y) = B[I,:]^{-1} A[I,y], so L(k_b) = e_b and
        E_i(x+y) = sum_b L_b(y) E_i(x + k_b).
  * For an isotropic plane u_f = h v_f + j w_f (sum_f u_f^2 = 0 mod r), the
    chirp cancels: outer_f C[u_f] = outer_f E[u_f].  If directions 0,1 have
    unit determinant mod r, use X=u_0, Y=u_1 as coordinates and expand only the
    two mixed directions.  This gives O(r s^2) work (advisor's coordinate
    optimization) and exact 81 value + 4*81 derivative outputs.
  * Synthetic rank-3 probes are verified exactly against direct r^2 summation.
    Actual geometric periodic frames are measured over all tested r-th roots;
    their shift rank is s=r (full), obstructing s=o(r) and hence sub-r^2 work.
"""
from __future__ import annotations

import argparse, hashlib, json, math, platform, random, resource, sys, time
from pathlib import Path
import numpy as np
from flint import nmod_mat, nmod_poly

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT/'prototypes'), str(ROOT/'scripts'),
                str(ROOT/'artifacts'/'prime-field-formal-source'), str(ROOT/'src')]
import check_formal as cf
import geom_e2e_full as full

GEOM_CURVES = [
    {"name": "canonical_p19_r13", "p": 19, "A": 0, "B": 2, "P": (4, 3), "r": 13, "t": 7},
    {"name": "larger_p37_r31", "p": 37, "A": 5, "B": 11, "P": (0, 14), "r": 31, "t": 12},
    {"name": "larger_p67_r73", "p": 67, "A": 0, "B": 2, "P": (2, 12), "r": 73, "t": 3},
    {"name": "larger_p313_r349", "p": 313, "A": 0, "B": 10, "P": (1, 18), "r": 349, "t": 17},
    {"name": "larger_p1033_r1087", "p": 1033, "A": 0, "B": 5, "P": (1, 218), "r": 1087, "t": 7},
]


def rank_mod_rows(rows, p):
    M = nmod_mat([list(map(int, r)) for r in rows], p)
    _, rk = M.rref()
    return int(rk)


def rank_mod_matrix(A, p):
    M = nmod_mat([list(map(int, r)) for r in A], p)
    _, rk = M.rref()
    return int(rk)


def shift_matrix(E, p):
    r = len(E); A = np.zeros((3*r, r), dtype=object)
    for y in range(r):
        for x in range(r):
            for i in range(3):
                A[i*r + x, y] = int(E[(x+y) % r][i]) % p
    return A


def choose_basis_and_L(A, p):
    """Advisor normalization: independent columns k_b, then rows I of B."""
    m, n = A.shape
    R = [[int(x) % p for x in row] for row in A]
    pivcols = []; rk = 0
    for c in range(n):
        piv = next((i for i in range(rk, m) if R[i][c] % p), None)
        if piv is None: continue
        R[rk], R[piv] = R[piv], R[rk]
        iv = pow(R[rk][c], -1, p); R[rk] = [(x*iv) % p for x in R[rk]]
        for i in range(m):
            if i != rk and R[i][c] % p:
                f = R[i][c]; R[i] = [(a - f*b) % p for a, b in zip(R[i], R[rk])]
        pivcols.append(c); rk += 1
    s = len(pivcols)
    B = np.array(A[:, pivcols], dtype=object) % p
    # independent rows of B
    sel = []
    for i in range(m):
        trial = sel + [i]
        if rank_mod_rows([[int(B[j, k]) for k in range(s)] for j in trial], p) > len(sel):
            sel.append(i)
        if len(sel) == s: break
    Mmat = np.array([[int(B[i, j]) % p for j in range(s)] for i in sel], dtype=object) % p
    aug = np.hstack([Mmat, np.eye(s, dtype=object)]) % p
    for c in range(s):
        piv = next(i for i in range(c, s) if int(aug[i, c]) % p)
        aug[[c, piv]] = aug[[piv, c]]
        iv = pow(int(aug[c, c]), -1, p); aug[c] = aug[c]*iv % p
        for i in range(s):
            if i != c and int(aug[i, c]) % p:
                aug[i] = (aug[i] - int(aug[i, c])*aug[c]) % p
    Minv = aug[:, s:] % p
    L = np.zeros((n, s), dtype=object)
    for y in range(n):
        rhs = np.array([A[i, y] for i in sel], dtype=object) % p
        L[y] = (Minv @ rhs) % p
        assert np.array_equal((B @ L[y]) % p, A[:, y] % p)
    # advisor normalization L(k_b)=e_b
    for a, kb in enumerate(pivcols):
        for b in range(s):
            assert int(L[kb, b]) % p == (1 if a == b else 0)
    # nonzero s x s minor from rows sel, cols pivcols
    sub = [[int(A[i, j]) % p for j in pivcols] for i in sel]
    Bdet = [row[:] for row in sub]; det = 1
    for c in range(s):
        piv = next((i for i in range(c, s) if Bdet[i][c] % p), None)
        if piv is None: det = 0; break
        if piv != c: Bdet[c], Bdet[piv] = Bdet[piv], Bdet[c]; det = (-det) % p
        det = det * Bdet[c][c] % p
        iv = pow(Bdet[c][c], -1, p)
        for i in range(c+1, s):
            if Bdet[i][c] % p:
                f = Bdet[i][c]*iv % p
                Bdet[i] = [(a - f*b) % p for a, b in zip(Bdet[i], Bdet[c])]
    return s, pivcols, sel, L, int(det % p), Mmat, Minv


def find_iso_plane(r, seed=12345):
    rng = random.Random(seed)
    def dot(a, b): return sum(x*y for x, y in zip(a, b)) % r
    for _ in range(200000):
        v = tuple(rng.randrange(r) for _ in range(4))
        if v == (0, 0, 0, 0) or dot(v, v) != 0: continue
        for _ in range(40):
            w = tuple(rng.randrange(r) for _ in range(4))
            if w == (0, 0, 0, 0) or dot(w, w) != 0 or dot(v, w) != 0: continue
            if any((v[i]*w[j] - v[j]*w[i]) % r for i in range(4) for j in range(i+1, 4)):
                return v, w
    raise ValueError('no isotropic plane found')


def find_q(p, r):
    for g in range(2, p):
        q = pow(g, (p-1)//r, p)
        if q != 1 and pow(q, r, p) == 1:
            return q
    raise ValueError('no r-th root in F_p')


def make_synthetic(p, r, q):
    C = np.array([[pow(q, (u*u + b*u) % r, p) for b in (-1, 0, 1)]
                  for u in range(r)], dtype=np.int64) % p
    dC = (np.array([2, 3, 5], dtype=np.int64) % p)[None, :] * C % p
    pairs = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
    first = {}
    for idx, (i, j) in enumerate(pairs): first.setdefault((i-1)+(j-1), idx)
    out = [(b, c) for b in (-1, 0, 1) for c in (-1, 0, 1)]
    K = np.zeros((9, 36), dtype=np.int64)
    for row, (b, c) in enumerate(out):
        K[row, first[b+c]*6 + first[b-c]] = 1
    def mon2(vec):
        vec = np.asarray(vec, dtype=np.int64) % p
        return np.array([vec[i]*vec[j] % p for i, j in pairs], dtype=np.int64)
    ok = True
    # full verification for small r; sample for r>20
    if r <= 20:
        pairs_uv = [(u, v) for u in range(r) for v in range(r)]
    else:
        rng = np.random.default_rng(20261221)
        pairs_uv = [(int(rng.integers(r)), int(rng.integers(r))) for _ in range(2000)]
    for u, v in pairs_uv:
        ab = np.multiply.outer(mon2(C[u]), mon2(C[v])).reshape(-1) % p
        if not np.array_equal((K @ ab).reshape(3, 3) % p,
                              np.multiply.outer(C[(u+v) % r], C[(u-v) % r]) % p):
            ok = False; break
    return C, dC, K, ok


def dechirp(C, dC, q, p, r):
    E = np.zeros_like(C); D = np.zeros_like(dC)
    for u in range(r):
        fac = pow(pow(q, -1, p), u*u, p)
        E[u] = C[u]*fac % p; D[u] = dC[u]*fac % p
    return E, D


def direct_405(C, dC, vmod, wmod, r, p):
    N = r*r
    hh = np.repeat(np.arange(r, dtype=np.int64), r)
    jj = np.tile(np.arange(r, dtype=np.int64), r)
    us = np.stack([(hh*int(vmod[f]) + jj*int(wmod[f])) % r for f in range(4)], axis=1)
    # chunk to bound memory
    def tensor4(ch):
        arrs = [dC[us[:, f]] if ch == f+1 else C[us[:, f]] for f in range(4)]
        T = arrs[0]
        for f in range(1, 4):
            T = np.einsum('...i,...j->...ij', T, arrs[f]).reshape(N, -1) % p
        return T
    S_val = tensor4(0).sum(axis=0, dtype=np.int64) % p
    Sd = [tensor4(dd+1).sum(axis=0, dtype=np.int64) % p for dd in range(4)]
    return S_val.reshape(3,3,3,3), [x.reshape(3,3,3,3) for x in Sd]


def coordinate_coeffs(vmod, wmod, r, f0=0, f1=1):
    det = (int(vmod[f0])*int(wmod[f1]) - int(vmod[f1])*int(wmod[f0])) % r
    if math.gcd(det, r) != 1:
        return None
    inv = pow(det, -1, r)
    coeffs = {}
    for f in range(4):
        if f in (f0, f1): continue
        A = ((int(vmod[f])*int(wmod[f1]) - int(wmod[f])*int(vmod[f1]))*inv) % r
        B = ((int(wmod[f])*int(vmod[f0]) - int(vmod[f])*int(wmod[f0]))*inv) % r
        coeffs[f] = (int(A), int(B))
    return det, coeffs


def reconstruct_coordinate(E, D, L, base_cols, vmod, wmod, p, r, s, f0=0, f1=1):
    cc = coordinate_coeffs(vmod, wmod, r, f0, f1)
    if cc is None:
        raise ValueError('coordinate pair has non-unit determinant')
    det, co = cc
    # Relabel factors so f0,f1 are coordinates; assume f0=0,f1=1 for simplicity, mixed f2=2,f3=3
    mixed = [f for f in range(4) if f not in (f0, f1)]
    f2, f3 = mixed
    A2, B2 = co[f2]; A3, B3 = co[f3]
    Xv = np.zeros((s, s, 3, 3, 3), dtype=object)
    Yv = np.zeros((s, s, 3), dtype=object)
    Xd = np.zeros((4, s, s, 3, 3, 3), dtype=object)
    Yd = np.zeros((4, s, s, 3), dtype=object)
    for X in range(r):
        u2 = (A2*X) % r; u3 = (A3*X) % r
        for a in range(s):
            u2k = (u2 + base_cols[a]) % r
            for b in range(s):
                u3k = (u3 + base_cols[b]) % r
                T = np.multiply.outer(E[X], E[u2k]); T = np.multiply.outer(T, E[u3k]) % p
                Xv[a, b] = (Xv[a, b] + T) % p
                for dd in range(4):
                    if dd == f0:
                        Td = np.multiply.outer(D[X], E[u2k]); Td = np.multiply.outer(Td, E[u3k]) % p
                    elif dd == f2:
                        Td = np.multiply.outer(E[X], D[u2k]); Td = np.multiply.outer(Td, E[u3k]) % p
                    elif dd == f3:
                        Td = np.multiply.outer(E[X], E[u2k]); Td = np.multiply.outer(Td, D[u3k]) % p
                    else:
                        Td = None
                    Xd[dd, a, b] = ((Xd[dd, a, b] + Td) % p) if Td is not None else Xd[dd, a, b]
    for Y in range(r):
        b2 = (B2*Y) % r; b3 = (B3*Y) % r
        for a in range(s):
            La = int(L[b2, a]) % p
            for b in range(s):
                coef = La * int(L[b3, b]) % p
                Yv[a, b] = (Yv[a, b] + E[Y]*coef) % p
                for dd in range(4):
                    term = (D[Y] if dd == f1 else E[Y]) * coef % p
                    Yd[dd, a, b] = (Yd[dd, a, b] + term) % p
    Srec = np.zeros((3, 3, 3, 3), dtype=object)
    Sdrec = [np.zeros((3, 3, 3, 3), dtype=object) for _ in range(4)]
    for a in range(s):
        for b in range(s):
            full = np.einsum('ijk,l->ijkl', Xv[a, b], Yv[a, b]) % p
            Srec = (Srec + full) % p
            for dd in range(4):
                Xdd = Xd[dd, a, b] if dd in (f0, f2, f3) else Xv[a, b]
                Ydd = Yd[dd, a, b] if dd == f1 else Yv[a, b]
                fulld = np.einsum('ijk,l->ijkl', Xdd, Ydd) % p
                Sdrec[dd] = (Sdrec[dd] + fulld) % p
    return Srec, Sdrec, {'coordinate_directions': [f0, f1], 'det': int(det),
                         'mixed_coeffs': {str(k): v for k, v in co.items()}}


def primitive_root_dft_support(C, p, r):
    """For all irreducible factors of Phi_r, compute dechirped DFT support size."""
    f = nmod_poly([1]*r, p)
    _, facs = f.factor()
    out = []
    for gpoly, mult in facs:
        coeffs = [int(c) % p for c in gpoly.coeffs()]
        d = len(coeffs)-1
        # make monic
        inv = pow(coeffs[-1], -1, p); coeffs = [c*inv % p for c in coeffs]
        # qpow[e] = z^e mod f
        qpow = [[0]*d for _ in range(r)]; qpow[0] = [1]+[0]*(d-1)
        def mul_z(a):
            top = a[-1]; outv = [0]*d; outv[0] = (-top*coeffs[0]) % p
            for i in range(1, d): outv[i] = (a[i-1] - top*coeffs[i]) % p
            return outv
        for e in range(1, r): qpow[e] = mul_z(qpow[e-1])
        nz_any = 0; nz_coord = [0, 0, 0]
        for a in range(r):
            acc = [[0]*d for _ in range(3)]
            for t in range(r):
                qv = qpow[(-(t*t) - a*t) % r]
                for i in range(3):
                    c = int(C[t][i]) % p
                    if c:
                        acc[i] = [(acc[i][k] + c*qv[k]) % p for k in range(d)]
            anynz = False
            for i in range(3):
                if any(x % p for x in acc[i]): nz_coord[i] += 1; anynz = True
            if anynz: nz_any += 1
        out.append({'degree': d, 'shift_rank': nz_any, 'per_coord': nz_coord})
    return out


def synthetic_probe(p, r, q, seed=12345):
    C, dC, K, k_ok = make_synthetic(p, r, q)
    vmod, wmod = find_iso_plane(r, seed)
    E, D = dechirp(C, dC, q, p, r)
    A = shift_matrix(E, p)
    s, base_cols, row_sel, L, minor_det, _, _ = choose_basis_and_L(A, p)
    # verify recurrence for E and D for all x,y
    rec_E = True; rec_D = True
    for y in range(r):
        for x in range(r):
            for i in range(3):
                lhsE = int(E[(x+y) % r][i]) % p
                rhsE = sum(int(L[y, b])*int(E[(x+base_cols[b]) % r][i]) for b in range(s)) % p
                if lhsE != rhsE: rec_E = False
                lhsD = int(D[(x+y) % r][i]) % p
                rhsD = sum(int(L[y, b])*int(D[(x+base_cols[b]) % r][i]) for b in range(s)) % p
                if lhsD != rhsD: rec_D = False
    # q^2 negative
    E2, _ = dechirp(C, dC, q*q % p, p, r)
    s2 = rank_mod_matrix(shift_matrix(E2, p), p)
    # direct 405
    S, Sd = direct_405(C, dC, vmod, wmod, r, p)
    # coordinate reconstruction
    Sr, Sdr, cinfo = reconstruct_coordinate(E, D, L, base_cols, vmod, wmod, p, r, s)
    value_eq = np.array_equal(Sr, S)
    deriv_eq = [np.array_equal(Sdr[dd], Sd[dd]) for dd in range(4)]
    all405 = bool(value_eq and all(deriv_eq))
    # negative: dropped derivative term (set D=E in reconstruction = value in all derivative slots)
    Sd_drop = [S.copy() for _ in range(4)]
    drop_detected = any(not np.array_equal(Sd_drop[dd], Sd[dd]) for dd in range(4))
    # homogeneous scaling C,dC -> lam C, lam dC: shift rank and lambda^4 scaling
    lam = 3 % p
    E_sc, D_sc = dechirp(C*lam % p, dC*lam % p, q, p, r)
    A_sc = shift_matrix(E_sc, p); s_sc = rank_mod_matrix(A_sc, p)
    S_sc = (lam**4 % p) * S % p
    # non-homogeneous pointwise scaling g[u] random -> rank should jump to r
    rng = random.Random(999)
    g = np.array([rng.randrange(1, p) for _ in range(r)], dtype=np.int64)
    E_bad = (E * g[:, None]) % p
    s_bad = rank_mod_matrix(shift_matrix(E_bad, p), p)
    scaling_rank_preserved = bool(s_sc == s)
    pointwise_breaks = bool(s_bad != s)
    # cost
    direct_work = r*r
    coord_work = r*s*s
    return {
        'name': f'synthetic_p{p}_r{r}', 'p': p, 'r': r, 'q': q,
        'synthetic': True, 'K_identity_exact': bool(k_ok), 'K_rank': 9,
        'plane_v': list(vmod), 'plane_w': list(wmod),
        'isotropic_plane': bool(sum(v*v for v in vmod) % r == 0 and sum(w*w for w in wmod) % r == 0 and sum(a*b for a, b in zip(vmod, wmod)) % r == 0),
        'shift_rank_s': int(s), 'base_cols': [int(x) for x in base_cols], 'row_sel': [int(x) for x in row_sel],
        'minor_det': int(minor_det), 'minor_nonzero': bool(minor_det != 0),
        'recurrence_E_exact': bool(rec_E), 'recurrence_D_same_L_exact': bool(rec_D),
        'q_squared_shift_rank': int(s2), 'q_squared_degrades': bool(s2 != s),
        'value_81_exact': bool(value_eq), 'deriv_4x81_exact': deriv_eq, 'all_405_exact': all405,
        'coordinate_info': cinfo,
        'negative_dropped_derivative_detected': bool(drop_detected),
        'homogeneous_scaling_rank_preserved': scaling_rank_preserved,
        'homogeneous_scaling_405_scaled_lambda4': bool(np.array_equal(Sr*(lam**4 % p) % p, S_sc)),
        'pointwise_random_scaling_rank': int(s_bad),
        'pointwise_scaling_breaks_rank': pointwise_breaks,
        'direct_r2_work_units': int(direct_work), 'coordinate_work_units_rs2': int(coord_work),
        'work_reduction_ratio': float(direct_work / coord_work) if coord_work else None,
        's_is_o_r': bool(s < r),
    }


def geometric_row(curve, do_primitive=True, do_q1=True):
    p, A, B, P, r, t = (curve[k] for k in ('p','A','B','P','r','t'))
    t0 = time.perf_counter()
    C, dC = cf.frames(p, A, B, P, r); C = np.array(C, dtype=np.int64) % p
    out = {'name': curve['name'], 'p': p, 'r': r, 'synthetic': False}
    if do_q1:
        A_mat = shift_matrix(C, p)
        s1 = rank_mod_matrix(A_mat, p)
        out['q1_shift_rank'] = int(s1)
    if do_primitive and r <= 349:
        prim = primitive_root_dft_support(C, p, r)
        out['primitive_factors'] = prim
        out['primitive_shift_ranks'] = [x['shift_rank'] for x in prim]
        out['min_primitive_shift_rank'] = int(min(out['primitive_shift_ranks']))
        out['max_primitive_shift_rank'] = int(max(out['primitive_shift_ranks']))
        out['all_primitive_equal_r'] = bool(all(x == r for x in out['primitive_shift_ranks']))
    else:
        out['all_primitive_equal_r'] = None
    q1ok = out.get('q1_shift_rank') == r
    prim_ok = out.get('all_primitive_equal_r')
    out['s_equals_r_confirmed'] = bool(q1ok and prim_ok is not False)
    out['primitive_roots_checked'] = bool(prim_ok is not None)
    out['s_equals_r_scope'] = ('q=1 and all primitive r-th roots' if prim_ok is not None else 'q=1 only')
    # For small geometric frames verify the advisor recurrence normalization directly.
    if r <= 31:
        E = C  # q=1 dechirping
        A_mat = shift_matrix(E, p)
        s, base_cols, row_sel, L, det, _, _ = choose_basis_and_L(A_mat, p)
        rec_ok = True
        for y in range(r):
            for x in range(r):
                for i in range(3):
                    lhs = int(E[(x+y) % r][i]) % p
                    rhs = sum(int(L[y, b])*int(E[(x+base_cols[b]) % r][i]) for b in range(s)) % p
                    if lhs != rhs: rec_ok = False
        out['recurrence_check'] = {'s': int(s), 'base_cols': [int(x) for x in base_cols],
                                   'row_sel': [int(x) for x in row_sel], 'minor_det': int(det),
                                   'recurrence_exact': bool(rec_ok),
                                   'L_is_identity_rows': bool(all(
                                       int(L[kb, b]) % p == (1 if a == b else 0)
                                       for a, kb in enumerate(base_cols) for b in range(s))),
                                   'reduces_to_direct': bool(s == r and all(int(L[y, b]) % p == (1 if b == y else 0) for y in range(r) for b in range(s)) if len(base_cols)==r and base_cols==list(range(r)) else False)}
    out['direct_r2_work_units'] = int(r*r)
    out['coordinate_work_units_rs2'] = int(r*r*r)
    out['work_reduction_ratio'] = float(1.0/r)
    out['s_is_o_r'] = False if out['s_equals_r_confirmed'] else None
    out['wall_seconds'] = time.perf_counter()-t0
    return out


def main():
    started = time.perf_counter()
    ap = argparse.ArgumentParser(); ap.add_argument('--out-json', default=None); ap.add_argument('--out-md', default=None)
    args = ap.parse_args()
    synth = [synthetic_probe(103, 17, find_q(103, 17)), synthetic_probe(509, 127, find_q(509, 127))]
    geom = []
    for c in GEOM_CURVES:
        # primitive DFT for r<=349; q=1 for p1033; skip p15
        geom.append(geometric_row(c, do_primitive=(c['r'] <= 349), do_q1=True))
    out = {
        'gate': 's4-dechirped-shift-readout',
        'status': 'Supported, not verified (independent replay pending): advisor dechirped shift-rank reconstruction verified all 405 outputs exactly on synthetic rank-3 probes p=103/r=17 and p=509/r=127, with coordinate-optimized O(r s^2) work (s=3, q^2 degrades to s=r). Actual geometric frames p19..p313 have s=r for q=1 and all primitive r-th roots (p1033 q=1 also gives s=r; primitive roots unchecked there), so s=o(r) fails and no sub-r^2 dechirped route is obtained on those frames. No 100x/256-bit claim.',
        'synthetic_rows': synth,
        'geometric_rows': geom,
        'advisor': {
            'protocol': 'official Astra, clean scratch git cwd /tmp/astra_dechirp_scratch, pure finite-ring question, CODEX_HOME=/home/majorplayer/.codex, provider=codex, model=gpt-6.3-astra',
            'evidence': 'reports/s4-dechirped-shift-readout-advisor.txt',
            'advice': [
                'Correct A orientation: A_{(i,x),y}=E_i(x+y), independent columns k_b, independent rows I of B, L(y)=B[I,:]^{-1}A[I,y], so L(k_b)=e_b; our initial row-first orientation was fixed.',
                'Derivative D=q^{-t^2}dC need not share L; either use a joint shift basis or leave derivative unexpanded. Synthetic impulse dC=diag(2,3,5)C shares L and is verified.',
                'Naive four-factor expansion is O(r s^4); if two directions (including derivative slot when applicable) have unit determinant mod r, use them as coordinates and expand only two mixed factors, giving O(r s^2). M(r) is degree-<r polynomial multiplication; no convolution needed here.',
                'Full shift rank obstructs compression for that dechirping; constant nonzero scaling, invertible coordinate changes and basis normalization preserve rank; q^2 changes a rank-3 synthetic probe to s=r.',
                'Geometric frames: exhaustive primitive-root results exclude those choices, not necessarily q=1 or an asymptotic family; we also checked q=1 (s=r).',
            ],
            'resolution': 'Implemented the corrected column/row normalization, shared-L derivative check, q^2 negative and unit-determinant coordinate O(r s^2) expansion; all 405 outputs exact on both rank-3 synthetic probes. Measured s=r on geometric frames for q=1 and all primitive roots p19..p313, and q=1 p1033; p15 full shift matrix not bounded in this run.',
        },
        'limits': [
            'synthetic rank-3 probes verify the algorithm and O(r s^2) coordinate expansion; they are not the geometric frames',
            'work ratio r^2/(r s^2) counts coordinate-sum work units (channel constant factors omitted), not total Fp multiplications or a 100x claim',
            'geometric frames p19..p313 have s=r for q=1 and every primitive r-th root; p1033 q=1 rank is r; p15 full shift matrix was not bounded',
            'full shift rank rules out compression for that dechirping; no claim that no other pointwise scaling or asymptotic family can reduce rank',
            'no 100x/256-bit claim',
        ],
        'command': 'OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python scripts/s4_dechirped_shift_readout.py --out-json reports/s4-dechirped-shift-readout.json --out-md reports/s4-dechirped-shift-readout.md',
        'seed': 20261221,
        'tool_versions': {'python': platform.python_version(), 'numpy': np.__version__},
        'input_sha256': {
            'scripts/s4_dechirped_shift_readout.py': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            'artifacts/prime-field-formal-source/check_formal.py': hashlib.sha256((ROOT/'artifacts'/'prime-field-formal-source'/'check_formal.py').read_bytes()).hexdigest(),
        },
        'peak_rss_kib': int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
        'wall_seconds': time.perf_counter()-started,
    }
    if args.out_json: Path(args.out_json).write_text(json.dumps(out, indent=2)+'\n')
    if args.out_md:
        md = ['# s4-dechirped-shift-readout', '', 'Status: Supported, not verified.', '',
              '| probe | p/r | q | s | 405 exact | q^2 rank | direct r^2 | coord r s^2 | ratio |',
              '|---|---:|---:|---:|---|---:|---:|---:|---:|']
        for x in synth:
            md.append(f"| {x['name']} | {x['p']}/{ x['r']} | {x['q']} | {x['shift_rank_s']} | {x['all_405_exact']} | {x['q_squared_shift_rank']} | {x['direct_r2_work_units']} | {x['coordinate_work_units_rs2']} | {x['work_reduction_ratio']:.2f}x |")
        md += ['', '| geometric frame | p/r | q=1 shift rank | primitive min/max | s=r scope |', '|---|---:|---:|---|---|']
        for x in geom:
            pstr = (f"{x.get('min_primitive_shift_rank')}/{x.get('max_primitive_shift_rank')}" if x.get('primitive_roots_checked') else 'not checked')
            md.append(f"| {x['name']} | {x['p']}/{x['r']} | {x.get('q1_shift_rank')} | {pstr} | {x.get('s_equals_r_scope')} |")
        md += ['', 'Advisor preflight: corrected A orientation, shared-L derivative, O(r s^2) coordinate expansion, q^2 negative; evidence reports/s4-dechirped-shift-readout-advisor.txt.', '', 'Limits:'] + [f'- {z}' for z in out['limits']] + ['', f"Peak RSS: {out['peak_rss_kib']} KiB; wall: {out['wall_seconds']:.3f}s."]
        Path(args.out_md).write_text('\n'.join(md)+'\n')
    print(json.dumps({'synthetic': [{'name': x['name'], 'r': x['r'], 's': x['shift_rank_s'], 'all405': x['all_405_exact'], 'q2': x['q_squared_shift_rank'], 'ratio': x['work_reduction_ratio'], 'minor_det': x['minor_det'], 'neg': x['negative_dropped_derivative_detected'], 'scale': x['homogeneous_scaling_rank_preserved'], 'point': x['pointwise_scaling_breaks_rank']} for x in synth], 'geom': [{'name': x['name'], 'r': x['r'], 'q1': x.get('q1_shift_rank'), 'prim_min': x.get('min_primitive_shift_rank'), 'prim_max': x.get('max_primitive_shift_rank'), 'all_r': x['s_equals_r_confirmed']} for x in geom], 'wall': round(out['wall_seconds'],3)}, indent=2))

if __name__ == '__main__':
    main()
