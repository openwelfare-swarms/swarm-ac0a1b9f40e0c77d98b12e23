#!/usr/bin/env python3
"""Exact matched prime-order recovery route: BSGS plane-index + HNF/LLL B.

The public P-table route costs O(r) memory.  For matched prime-order curves
with r growing with p (8,16,32,... bits), we replace the P table by exact BSGS
(for the 8 plane linear-combination points) and exact HNF+LLL lattice
reduction to recover q and B.  Returns exact q, orthogonal quaternion columns,
and independent [t_hat]P=Q verification.  No secret t is passed in.
"""
from __future__ import annotations
import math, time
from fractions import Fraction
from itertools import product
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "prototypes"), str(ROOT / "artifacts" / "prime-field-formal-source")]
import geom_e2e_prototype as base
import geom_e2e_full as full
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form


def point_add(p, A, X, Y):
    return full._ec_add_fp(p, A, X, Y)


def point_mul(p, A, k, X):
    return full._ec_mul_fp(p, A, k, X)


def _sqrt_mod(a, p):
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    q = p - 1
    ss = 0
    while q % 2 == 0:
        q //= 2
        ss += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m = ss
    c = pow(z, q, p)
    t = pow(a, q, p)
    rr = pow(a, (q + 1) // 2, p)
    while t != 1:
        i = 0
        tt = t
        while tt != 1:
            tt = tt * tt % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = b * b % p
        t = t * c % p
        rr = rr * b % p
    return rr


def fast_quat_uv(r):
    """Fast exact (u,v) with u^2+v^2=-1 mod r."""
    if r % 4 == 1:
        return _sqrt_mod(r - 1, r), 0
    for u in range(1, 1000):
        v = _sqrt_mod((-1 - u * u) % r, r)
        if v is not None:
            return u, v
    raise ValueError("no u^2+v^2=-1 found")


def _quat_basis(r):
    u, v = fast_quat_uv(r)
    inv2 = pow(2, -1, r)
    av = (inv2 % r, 0, (-u * inv2) % r, (-v * inv2) % r)
    bv = (0, (-inv2) % r, (-v * inv2) % r, (u * inv2) % r)
    aw = (0, inv2 % r, (-v * inv2) % r, (u * inv2) % r)
    bw = (inv2 % r, 0, (u * inv2) % r, (v * inv2) % r)
    return (u, v), av, bv, aw, bw


def bsgs_index(p, A, P, target, r, m=None):
    """Exact index t in [0,r) with target=[t]P; O(sqrt r) memory/time."""
    if target is None:
        return 0
    if m is None:
        m = math.isqrt(r) + 1
    table = {None: 0}
    cur = None
    Ppt = tuple(P)
    for j in range(1, m):
        cur = point_add(p, A, cur, Ppt)
        table[cur] = j
    factor = point_mul(p, A, m, Ppt)
    negfactor = None if factor is None else (factor[0], (-factor[1]) % p)
    gamma = tuple(target)
    for k in range((r + m - 1) // m + 1):
        if gamma in table:
            t = k * m + table[gamma]
            if t < r:
                return t
        gamma = point_add(p, A, gamma, negfactor)
    raise ValueError("BSGS failed to locate point in subgroup")


def plane_mods_bsgs(p, A, P, Q, r):
    uv, av, bv, aw, bw = _quat_basis(r)
    vmod, wmod = [], []
    for i in range(4):
        Tv = point_add(p, A, point_mul(p, A, av[i], tuple(P)),
                       point_mul(p, A, bv[i], tuple(Q)))
        Tw = point_add(p, A, point_mul(p, A, aw[i], tuple(P)),
                       point_mul(p, A, bw[i], tuple(Q)))
        vmod.append(bsgs_index(p, A, P, Tv, r))
        wmod.append(bsgs_index(p, A, P, Tw, r))
    return vmod, wmod


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def norm2(u):
    return dot(u, u)


def gs_coeffs(B):
    n = len(B)
    bstar = []
    mu = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    bnorm = [Fraction(0) for _ in range(n)]
    for i in range(n):
        vi = [Fraction(x) for x in B[i]]
        for j in range(i):
            num = sum(Fraction(B[i][k]) * bstar[j][k] for k in range(len(vi)))
            mu[i][j] = num / bnorm[j]
            vi = [vi[k] - mu[i][j] * bstar[j][k] for k in range(len(vi))]
        bstar.append(vi)
        bnorm[i] = sum(x * x for x in vi)
        if bnorm[i] == 0:
            raise ValueError("rank-deficient lattice")
    return mu, bnorm


def lll_reduce(B, delta=Fraction(3, 4)):
    B = [list(map(int, row)) for row in B]
    n = len(B); k = 1; steps = 0
    while k < n:
        steps += 1
        mu, bnorm = gs_coeffs(B)
        for j in range(k - 1, -1, -1):
            num, den = mu[k][j].numerator, mu[k][j].denominator
            q = (2 * num + den) // (2 * den) if num >= 0 else -((2 * (-num) + den) // (2 * den))
            if q:
                B[k] = [B[k][i] - q * B[j][i] for i in range(len(B[k]))]
                mu, bnorm = gs_coeffs(B)
        mu, bnorm = gs_coeffs(B)
        if bnorm[k] >= (delta - mu[k][k - 1] * mu[k][k - 1]) * bnorm[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            k = max(k - 1, 1)
    return B, steps


def plane_lattice_basis(vmod, wmod, r):
    rows = [[r, 0, 0, 0], [0, r, 0, 0], [0, 0, r, 0], [0, 0, 0, r],
            list(vmod), list(wmod)]
    H = hermite_normal_form(Matrix(rows).T, check_rank=True)
    gen_rows = [[int(H[i, j]) for i in range(4)] for j in range(4)]
    return lll_reduce(gen_rows)


def norm_r_vectors(basis, r):
    n = len(basis)
    mu, bnorm = gs_coeffs(basis)
    out = []
    def ceil_frac(x):
        return (x.numerator + x.denominator - 1) // x.denominator
    def floor_frac(x):
        return x.numerator // x.denominator
    def ceil_sqrt_frac(x):
        num, den = x.numerator, x.denominator
        m = math.isqrt((num + den - 1) // den)
        while m * m * den < num:
            m += 1
        return m
    def rec(i, coeffs, remaining):
        if i < 0:
            q = tuple(sum(coeffs[j] * basis[j][d] for j in range(n)) for d in range(4))
            if norm2(q) == r:
                out.append(q)
            return
        t = sum(mu[j][i] * coeffs[j] for j in range(i + 1, n)) if i + 1 < n else Fraction(0)
        if remaining < 0:
            return
        limit = remaining / bnorm[i]
        m = ceil_sqrt_frac(limit)
        lo = ceil_frac(-t - Fraction(m)) - 1
        hi = floor_frac(-t + Fraction(m)) + 1
        for c in range(lo, hi + 1):
            d = Fraction(c) + t
            part = d * d * bnorm[i]
            if part <= remaining:
                coeffs[i] = c
                rec(i - 1, coeffs, remaining - part)
    rec(n - 1, [0] * n, Fraction(r))
    uniq = {}
    for q in out:
        canon = min(q, tuple(-x for x in q))
        uniq[canon] = canon
    return sorted(uniq.values())


def q_in_plane(vmod, wmod, q, r):
    q = [x % r for x in q]
    for i in range(4):
        for j in range(i + 1, 4):
            det = (vmod[i] * wmod[j] - vmod[j] * wmod[i]) % r
            if det:
                inv = pow(det, -1, r)
                a = ((q[i] * wmod[j] - q[j] * wmod[i]) * inv) % r
                b = ((vmod[i] * q[j] - vmod[j] * q[i]) * inv) % r
                return all((a * vmod[t] + b * wmod[t] - q[t]) % r == 0 for t in range(4))
    return False


def recover_t_from_B(p, A, P, Q, r, qvec):
    uu, vv = _quat_basis(r)[0]
    M = [[(qvec[0] + uu * qvec[2] + vv * qvec[3]) % r,
          (qvec[1] + vv * qvec[2] - uu * qvec[3]) % r],
         [(-qvec[1] + vv * qvec[2] - uu * qvec[3]) % r,
          (qvec[0] - uu * qvec[2] - vv * qvec[3]) % r]]
    tcs = set()
    for jc in range(2):
        if M[0][jc] % r:
            tcs.add(M[1][jc] * pow(M[0][jc], -1, r) % r)
    found = {tc for tc in tcs
             if all(M[1][jc] % r == (tc * M[0][jc]) % r for jc in range(2))
             and point_mul(p, A, tc, P) == tuple(Q)}
    return next(iter(found)) if len(found) == 1 else None


def recover_public(p, A, B, P, Q, r):
    t0 = time.perf_counter()
    vmod, wmod = plane_mods_bsgs(p, A, P, Q, r)
    basis, lll_steps = plane_lattice_basis(vmod, wmod, r)
    cands = norm_r_vectors(basis, r)
    if not cands:
        raise ValueError("no norm-r vector found")
    q = cands[0]
    cols = full._basis_cols(q)
    orth = (all(norm2(cols[i]) == r for i in range(4)) and
            all(dot(cols[i], cols[j]) == 0 for i in range(4) for j in range(4) if i != j))
    in_plane = q_in_plane(vmod, wmod, q, r)
    t_hat = recover_t_from_B(p, A, P, Q, r, q)
    return {
        "q": list(q), "B_cols": cols, "orth_ok": orth, "q_in_plane": in_plane,
        "t_hat": t_hat, "eq_ok": t_hat is not None and point_mul(p, A, t_hat, P) == tuple(Q),
        "vmod": vmod, "wmod": wmod, "lll_steps": lll_steps,
        "basis_norms": [norm2(row) for row in basis],
        "norm_candidates": len(cands), "wall_seconds": time.perf_counter() - t0,
    }
