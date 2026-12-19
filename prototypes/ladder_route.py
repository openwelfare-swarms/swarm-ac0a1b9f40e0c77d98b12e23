#!/usr/bin/env python3
"""Scalable exact norm_W for the bit ladder, using O(p log p) F_p2 square roots.

The canonical accepted receipt keeps the original geom_e2e_prototype.compute_W
square-table path.  This module replaces it only for the ladder CLI so large
p does not allocate a p^2 F_p2 square table; norm_W normalization law is
unchanged and exact-checked against the original on the canonical fixtures.
"""
from __future__ import annotations
import math, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "prototypes"), str(ROOT / "artifacts" / "prime-field-formal-source")]
import geom_e2e_prototype as base
import structural_probe as sp


def _sqrt_fp(a, p):
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m = s
    c = pow(z, q, p)
    t = pow(a, q, p)
    r = pow(a, (q + 1) // 2, p)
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
        r = r * b % p
    return r


def _sqrt_f2(F, rhs):
    p = F.p
    a, b = rhs
    nr = F.nr
    inv2 = pow(2, -1, p)
    disc = (a * a - nr * (b * b % p)) % p
    d = _sqrt_fp(disc, p)
    roots = []
    if d is not None:
        u2 = ((a + d) * inv2) % p
        roots.append(u2)
        u2b = ((a - d) * inv2) % p
        if u2b != u2:
            roots.append(u2b)
    out = []
    for u2 in roots:
        u = _sqrt_fp(u2, p)
        if u is None:
            continue
        for uu in (u, (-u) % p):
            if uu == 0:
                if b % p == 0:
                    v2 = a * pow(nr, -1, p) % p
                    v = _sqrt_fp(v2, p)
                    if v is not None:
                        for vv in (v, (-v) % p):
                            out.append((0, vv))
            else:
                vv = b * pow(2 * uu, -1, p) % p
                out.append((uu, vv))
    return list(dict.fromkeys(out))


def fast_compute_W(F, A, B, Z):
    negZ = (Z[0], F.sub(F.zero(), Z[1]))
    xZ = Z[0]
    xx, yy = negZ
    m = F.mul(F.add(F.scale(3, F.mul(xx, xx)), (A, 0)), F.inv(F.scale(2, yy)))
    c = F.sub(yy, F.mul(m, xx))
    p = F.p
    cands = []
    def add_x(x):
        rhs = F.add(F.add(F.mul(F.mul(x, x), x), F.scale(A, x)), (B, 0))
        for y in _sqrt_f2(F, rhs):
            P = (x, y)
            if x == xZ or P == negZ or P == Z:
                continue
            cands.append(P)
    for a in range(p):
        add_x((a, 0))
        if len(cands) >= 30:
            break
    if len(cands) < 3:
        for b in range(1, p):
            for a in range(p):
                add_x((a, b))
                if len(cands) >= 30:
                    break
            if len(cands) >= 30:
                break
    import itertools
    G = None
    for comb in itertools.combinations(cands[:20], 3):
        rows = [[F.one(), P[0], P[1]] for P in comb]
        M = [row[:] for row in rows]
        ok = True
        pivs = []
        for col in range(3):
            piv = None
            for r in range(len(pivs), 3):
                if M[r][col] != F.zero():
                    piv = r; break
            if piv is None:
                ok = False; break
            M[len(pivs)], M[piv] = M[piv], M[len(pivs)]
            iv = F.inv(M[len(pivs)][col])
            M[len(pivs)] = [F.mul(iv, x) for x in M[len(pivs)]]
            for r in range(3):
                if r != len(pivs) and M[r][col] != F.zero():
                    f = M[r][col]
                    M[r] = [F.sub(M[r][cc], F.mul(f, M[len(pivs)][cc])) for cc in range(3)]
            pivs.append(col)
        if ok:
            chosen = list(comb); G = rows; break
    assert G is not None
    M = [G[i] + [F.one() if i == j else F.zero() for j in range(3)] for i in range(3)]
    for col in range(3):
        piv = next(r for r in range(col, 3) if M[r][col] != F.zero())
        M[col], M[piv] = M[piv], M[col]
        iv = F.inv(M[col][col]); M[col] = [F.mul(iv, x) for x in M[col]]
        for r in range(3):
            if r != col and M[r][col] != F.zero():
                f = M[r][col]
                M[r] = [F.sub(M[r][cc], F.mul(f, M[col][cc])) for cc in range(6)]
    Ginv = [row[3:] for row in M]
    def val_h(T):
        x, y = T
        return F.sub(F.sub(y, F.mul(m, x)), c)
    cols = []
    for i in range(3):
        vals = []
        for T in chosen:
            TZ = base.ec_add(F, A, T, Z)
            sZ = [F.one(), TZ[0], TZ[1]][i]
            vals.append(F.mul(val_h(T), sZ))
        coeff = []
        for r in range(3):
            acc = F.zero()
            for j in range(3):
                acc = F.add(acc, F.mul(Ginv[r][j], vals[j]))
            coeff.append(acc)
        cols.append(coeff)
    return [[cols[j][i] for j in range(3)] for i in range(3)]


def fast_norm_W(F, A, B, Z):
    M = fast_compute_W(F, A, B, Z)
    J = [[F.one(), F.zero(), F.zero()], [F.zero(), F.one(), F.zero()],
         [F.zero(), F.zero(), F.sub(F.zero(), F.one())]]
    M3 = base.matmul(F, base.matmul(F, M, M), M)
    d = M3[0][0]
    assert all(M3[i][j] == (d if i == j else F.zero()) for i in range(3) for j in range(3))
    JMJ = base.matmul(F, base.matmul(F, J, M), J)
    JM = base.matmul(F, JMJ, M)
    cc = JM[0][0]
    assert all(JM[i][j] == (cc if i == j else F.zero()) for i in range(3) for j in range(3))
    return base.matscale(F, M, F.mul(cc, F.inv(d)))


def solve_public_ladder(p, A, B, P, Q, r):
    orig = base.norm_W
    base.norm_W = fast_norm_W
    try:
        return sp.solve_structural(p, A, B, P, Q, r, fit_beta=True)
    finally:
        base.norm_W = orig
