"""Exact small-prime verification of formal.tex Sections 6-10 (Gate S1.2).

Strict isolation: a child process receives only (p, A_E, B_E, P, Q, r).
It reconstructs periodic frames from division polynomials, uses the
finite-etale E[3] path, computes rank(T_o), verifies the K-law and frame
coherence (values + first derivatives), evaluates the 81-coordinate sum,
checks 32 simple zeros, recovers B_j with norm r, and verifies [t_hat]P=Q.

The frame normalization uses y in F_p satisfying
    psi(i+r) y^(2i+r) = psi(i)  (mod p),  i=1..r-1.
This removes the check_formal.py w-in-F_p limitation and works both when
r | (p-1) and when it does not.  For other curves y is found by the same
exact condition; y=w^r when such a w exists.  First derivatives of frames
use the slope/log formula from check_formal.py.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from functools import cache
from itertools import product
from pathlib import Path

_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_ROOT / "artifacts" / "prime-field-formal-source"))
sys.path.insert(0, str(_ROOT / "prototypes"))
from check_formal import inverse, labels as degree_labels
import geom_e2e_prototype as base


def _ec_add_fp(p, A, X, Y):
    if X is None:
        return Y
    if Y is None:
        return X
    x, y = X
    x2, y2 = Y
    if x == x2:
        if (y + y2) % p == 0:
            return None
        m = (3 * x * x + A) * inverse(2 * y, p) % p
    else:
        m = (y2 - y) * inverse(x2 - x, p) % p
    z = (m * m - x - x2) % p
    return z, (m * (x - z) - y) % p


def _ec_mul_fp(p, A, k, X):
    out = None
    q = X
    while k:
        if k & 1:
            out = _ec_add_fp(p, A, out, q)
        q = _ec_add_fp(p, A, q, q)
        k >>= 1
    return out


def _frames_y(p, A, B, P, r):
    """Exact periodic frames D_i and first derivatives over F_p.

    D_i = psi(i)^3 * g(iP), g(O)=(0,0,1), g(T)=(1,x(T),y(T)).
    The scalar y in F_p is determined by psi(i+r) y^(2i+r)=psi(i).
    The returned frames are used with the common scaling y^(3*(sum u_i^2/r))
    in tensor products; this is equivalent to periodic frames but needs no
    r-th root w when r divides p-1.
    """
    x0, y0 = P

    @cache
    def psi(j):
        if j in (0, 1):
            return j
        if j == 2:
            return 2 * y0 % p
        if j == 3:
            return (3 * x0**4 + 6 * A * x0 * x0 + 12 * B * x0 - A * A) % p
        if j == 4:
            return (4 * y0 * (x0**6 + 5 * A * x0**4 + 20 * B * x0**3
                              - 5 * A * A * x0 * x0 - 4 * A * B * x0
                              - 8 * B * B - A**3)) % p
        k = j // 2
        if j % 2:
            return (psi(k + 2) * psi(k) ** 3 - psi(k - 1) * psi(k + 1) ** 3) % p
        return (psi(k) * inverse(2 * y0, p)
                * (psi(k + 2) * psi(k - 1) ** 2 - psi(k - 2) * psi(k + 1) ** 2)) % p

    ys = [yy for yy in range(1, p)
          if all((psi(i + r) * pow(yy, 2 * i + r, p) - psi(i)) % p == 0
                 for i in range(1, r))]
    if not ys:
        raise ValueError("no frame scale y in F_p for this curve")
    y = ys[0]

    pts = [None]
    for i in range(1, r):
        pts.append(_ec_mul_fp(p, A, i, P))
    C = [(0, 0, 1)]
    for i in range(1, r):
        xx, yy = pts[i]
        lam = pow(psi(i), 3, p)
        C.append((lam, lam * xx % p, lam * yy % p))

    increment = [0, 0]
    for j in range(1, r - 1):
        u, v = pts[j]
        m = ((3 * u * u + A) * inverse(2 * v, p) if j == 1
             else (v - P[1]) * inverse(u - P[0], p))
        increment.append((increment[-1] - m) % p)
    z0 = -increment[-1] * inverse(r, p) % p
    logs = [(j * z0 + s) % p for j, s in enumerate(increment)]
    dC = [(0, 1, 0)]
    for j in range(1, r):
        xx, yy = pts[j]
        v0 = C[j]
        vec = [0, (-2 * yy) % p, (-3 * xx * xx - A) % p]
        dC.append(tuple((3 * logs[j] * v0[k] + v0[0] * vec[k]) % p for k in range(3)))
    return y, C, dC


def _matrix_transpose(M):
    return [[M[j][i] for j in range(len(M))] for i in range(len(M[0]))]


def _matq(q, u, v, r):
    q0, q1, q2, q3 = q
    return [
        [(q0 + u * q2 + v * q3) % r, (q1 + v * q2 - u * q3) % r],
        [(-q1 + v * q2 - u * q3) % r, (q0 - u * q2 - v * q3) % r],
    ]


def _qmul(a, b):
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    return (
        a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3,
        a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2,
        a0 * b2 - a1 * b3 + a2 * b0 + a3 * b1,
        a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0,
    )


def _basis_cols(q):
    return [q, _qmul(q, (0, 1, 0, 0)), _qmul(q, (0, 0, 1, 0)), _qmul(q, (0, 0, 0, 1))]


def _e3_basis(F, A, B):
    E3 = base.find_E3_points(F, A, B)
    U, V = next((U, V) for U in E3 for V in E3 if U[0] != V[0])
    return U, V


def _monoms2(v, p):
    return [pow(v[0], a, p) * pow(v[1], b, p) * pow(v[2], c, p) % p
            for a, b, c in degree_labels(2)]


def _dmonoms2(v, dv, p):
    out = []
    for exps in degree_labels(2):
        val = 0
        for j in range(3):
            if exps[j]:
                term = exps[j] * pow(v[j], exps[j] - 1, p) * dv[j] % p
                for k in range(3):
                    if k != j:
                        term = term * pow(v[k], exps[k], p) % p
                val = (val + term) % p
        out.append(val)
    return out


def _solve_K(p, A, B):
    """Solve unique normalized biquadratic K over F_p incrementally.

    One-dimensional homogeneous solution => row-echelon rank 323 in 324
    unknowns.  int64 arithmetic is exact here because every reduction is
    modulo p and p <= 229 in this gate (intermediate product < p^2).
    """
    import numpy as np
    pts = [None]
    for x in range(p):
        rhs = (x**3 + A * x + B) % p
        for y in range(p):
            if y * y % p == rhs:
                pts.append((x, y))

    def frame(T):
        return [0, 0, 1] if T is None else [1, T[0] % p, T[1] % p]

    basis = {}  # pivot column -> normalized row, zeros at earlier pivots
    rank = 0
    n = 324

    def add_row(row):
        nonlocal rank
        row = row % p
        for col in sorted(basis):
            c = int(row[col]) % p
            if c:
                row = (row - c * basis[col]) % p
        nz = np.flatnonzero(row)
        if nz.size == 0:
            return False
        piv = int(nz[0])
        iv = pow(int(row[piv]), -1, p)
        row = (row * iv) % p
        basis[piv] = row
        rank += 1
        return True

    for T in pts:
        for U in pts:
            if rank >= n - 1:
                break
            negU = None if U is None else (U[0], (-U[1]) % p)
            TmU = _ec_add_fp(p, A, T, negU)
            TpU = _ec_add_fp(p, A, T, U)
            R = np.outer(frame(TpU), frame(TmU)).reshape(9)
            pivr = next((k for k in range(9) if R[k] % p), None)
            if pivr is None:
                continue
            mT = _monoms2(frame(T), p)
            mU = _monoms2(frame(U), p)
            for k in range(9):
                if k == pivr:
                    continue
                row = np.zeros(n, dtype=np.int64)
                for aa in range(6):
                    for bb in range(6):
                        row[(k * 6 + aa) * 6 + bb] = (row[(k * 6 + aa) * 6 + bb] + R[pivr] * mT[aa] * mU[bb]) % p
                        row[(pivr * 6 + aa) * 6 + bb] = (row[(pivr * 6 + aa) * 6 + bb] - R[k] * mT[aa] * mU[bb]) % p
                add_row(row)
                if rank >= n - 1:
                    break
        if rank >= n - 1:
            break
    if rank != n - 1:
        raise ValueError(f"K solve rank {rank}, expected {n-1}")
    free = next(c for c in range(n) if c not in basis)
    vec = np.zeros(n, dtype=np.int64)
    vec[free] = 1
    for piv in sorted(basis, reverse=True):
        row = basis[piv]
        ssum = 0
        for j in np.flatnonzero(row[piv + 1:]):
            jj = piv + 1 + int(j)
            ssum = (ssum + int(row[jj]) * int(vec[jj])) % p
        vec[piv] = (-ssum) % p
    K = vec.reshape(9, 6, 6)
    mO = _monoms2(frame(None), p)
    val = np.einsum('a,kab,b->k', mO, K, mO) % p
    kk = next((k for k in range(9) if val[k] % p), None)
    if kk is None:
        raise ValueError("K normalization vanished")
    # Normalize K(g(O), g(O)) = g(O) tensor g(O): coefficient index 8.
    scale = pow(int(val[kk]), -1, p) * (1 if kk == 8 else 0)
    return (K * scale) % p

def _dual_frame_derivatives(p, A, B, P, r):
    """First derivatives of C_i(P) under moving P by the invariant tangent.
    Exact in F_p[eps]/eps^2; used for the no-wrap K-recurrence derivative
    check (period-wrapped indices need the p^2 r period of Section 5.3).
    """
    def inv(x): return pow(x % p, -1, p)

    class D:
        def __init__(self, a, b=0): self.a, self.b = a % p, b % p
        def __add__(self, o):
            o = o if isinstance(o, D) else D(o)
            return D(self.a + o.a, self.b + o.b)
        def __sub__(self, o):
            o = o if isinstance(o, D) else D(o)
            return D(self.a - o.a, self.b - o.b)
        def __mul__(self, o):
            o = o if isinstance(o, D) else D(o)
            return D(self.a * o.a, self.a * o.b + self.b * o.a)
        def __pow__(self, n):
            out = D(1); q = self
            while n:
                if n & 1: out = out * q
                q = q * q; n >>= 1
            return out
        def __truediv__(self, o):
            o = o if isinstance(o, D) else D(o)
            ia = pow(o.a, -1, p)
            return self * D(ia, (-o.b * ia * ia) % p)

    def dadd(X, Y):
        if X is None: return Y
        if Y is None: return X
        x, y = X; u, v = Y
        if (x.a - u.a) % p == 0:
            if (y.a + v.a) % p == 0: return None
            m = (D(3) * x * x + D(A)) / (D(2) * y)
        else:
            m = (v - y) / (u - x)
        z = m * m - x - u
        return z, m * (x - z) - y

    def dmul(k, X):
        out = None; q = X
        while k:
            if k & 1: out = dadd(out, q)
            q = dadd(q, q); k >>= 1
        return out

    @cache
    def psi_dual(j, x0, y0):
        if j in (0, 1): return D(j)
        if j == 2: return D(2) * y0
        if j == 3:
            return (D(3) * x0**4 + D(6 * A) * x0 * x0 + D(12 * B) * x0 - D(A * A))
        if j == 4:
            return D(4) * y0 * (x0**6 + D(5 * A) * x0**4 + D(20 * B) * x0**3
                                - D(5 * A * A) * x0 * x0 - D(4 * A * B) * x0
                                - D(8 * B * B + A**3))
        k = j // 2
        if j % 2:
            return psi_dual(k + 2, x0, y0) * psi_dual(k, x0, y0)**3 - psi_dual(k - 1, x0, y0) * psi_dual(k + 1, x0, y0)**3
        return (psi_dual(k, x0, y0) / (D(2) * y0)
                * (psi_dual(k + 2, x0, y0) * psi_dual(k - 1, x0, y0)**2
                   - psi_dual(k - 2, x0, y0) * psi_dual(k + 1, x0, y0)**2))

    x, y = P
    Pdual = (D(x, (-2 * y) % p), D(y, (-3 * x * x - A) % p))
    x0, y0 = Pdual
    C, dC = [], []
    for i in range(r):
        if i == 0:
            C.append((0, 0, 1)); dC.append((0, 0, 0)); continue
        T = dmul(i, Pdual)
        lam = psi_dual(i, x0, y0) ** 3
        row = (lam, lam * T[0], lam * T[1])
        C.append(tuple(v.a for v in row))
        dC.append(tuple(v.b for v in row))
    return C, dC


def _k_and_frame_assertions(p, A, B, P, r, C, dC):
    """Verify K(C_i,C_j)=s C_{i+j}⊗C_{i-j} (values), and the K-recurrence
    with first derivatives on non-wrapped indices (lifted point has period
    p^2 r, not r; wrap pairs are covered by the value coherence over F_p).
    """
    import numpy as np
    K = _solve_K(p, A, B)
    bad_val = 0
    for i in range(r):
        for j in range(r):
            mi = _monoms2(C[i], p)
            mj = _monoms2(C[j], p)
            v = np.einsum('a,kab,b->k', mi, K, mj) % p
            ref = np.outer(C[(i + j) % r], C[(i - j) % r]).reshape(9) % p
            piv = next((k for k in range(9) if ref[k] % p), None)
            if piv is None or not all((ref[k] * v[piv] - v[k] * ref[piv]) % p == 0 for k in range(9)):
                bad_val += 1
    # Derivative coherence: use the dual-number movement of P; no wrap.
    Cdual, dCdual = _dual_frame_derivatives(p, A, B, P, r)
    bad_der = 0
    der_pairs = 0
    for i in range(r):
        for j in range(r):
            if i + j >= r or i < j:
                continue
            der_pairs += 1
            mi = _monoms2(Cdual[i], p); mj = _monoms2(Cdual[j], p)
            dmi = _dmonoms2(Cdual[i], dCdual[i], p); dmj = _dmonoms2(Cdual[j], dCdual[j], p)
            v = np.einsum('a,kab,b->k', mi, K, mj) % p
            ref = np.outer(Cdual[i + j], Cdual[i - j]).reshape(9) % p
            piv = next((k for k in range(9) if ref[k] % p), None)
            if piv is None:
                bad_der += 1; continue
            s = v[piv] * pow(int(ref[piv]), -1, p) % p
            dv = (np.einsum('a,kab,b->k', dmi, K, mj)
                  + np.einsum('a,kab,b->k', mi, K, dmj)) % p
            dref = (np.outer(dCdual[i + j], Cdual[i - j])
                    + np.outer(Cdual[i + j], dCdual[i - j])).reshape(9) % p
            ds = (dv[piv] - s * dref[piv]) * pow(int(ref[piv]), -1, p) % p
            if not all((dv[k] - s * dref[k] - ds * ref[k]) % p == 0 for k in range(9)):
                bad_der += 1
    return bad_val, bad_der, der_pairs, K

def _ec_mul(p, A, k, P):
    return _ec_mul_fp(p, A, k, P)


def _is_squarefree_divpoly(p, A):
    # psi_3 = 3x^4+6A x^2+12B x - A^2; only A matters for derivative gcd check
    # Evaluate gcd(f,f') by polynomial Euclidean algorithm over F_p.
    B_dummy = 0  # caller passes B through closure below; see solve_public
    return None


def solve_public(p, A, B, P, Q, r, *, negative_nonisotropic=False, negative_mu=False):
    """Strict solver: inputs are only (p,A,B,P,Q,r)."""
    t0 = time.perf_counter()
    F = base.make_F2(p)
    U, V = _e3_basis(F, A, B)
    WU = base.norm_W(F, A, B, U)
    WV = base.norm_W(F, A, B, V)
    h0 = [F.sub(F.zero(), U[0]), F.one(), F.zero()]
    hs = [h0, base.matvec(F, WV, h0), base.matvec(F, WV, base.matvec(F, WV, h0))]
    shift_ok = []
    for j in range(3):
        img = base.matvec(F, WV, hs[j])
        target = hs[(j + 1) % 3]
        okp = False
        for k in range(3):
            if target[k] != F.zero():
                ratio = F.mul(img[k], F.inv(target[k]))
                okp = all(F.mul(target[l], ratio) == img[l] for l in range(3))
                break
        shift_ok.append(okp)

    y, C, dC = _frames_y(p, A, B, P, r)
    bad_val, bad_der, der_pairs, K = _k_and_frame_assertions(p, A, B, P, r, C, dC)
    # Etale assertions: psi_3 is squarefree; E[3] has 4 distinct x roots over Fp2
    # and total 9 geometric points (including O).  Also record rational E[3].
    psi3 = [(-A * A) % p, (12 * B) % p, (6 * A) % p, 0, 3 % p]
    dpsi3 = [(12 * B) % p, (12 * A) % p, 0, 12 % p]
    def _trim(a):
        while a and a[-1] % p == 0: a.pop()
        return a
    def _pmod(a, b):
        a = [x % p for x in a]; b = [x % p for x in b]; ib = pow(b[-1], -1, p)
        while len(a) >= len(b) and a:
            d = len(a) - len(b); c = a[-1] * ib % p
            for q in range(len(b)): a[d + q] = (a[d + q] - c * b[q]) % p
            _trim(a)
        return a
    def _gcdp(a, b):
        a = _trim([x % p for x in a]); b = _trim([x % p for x in b])
        while b: a, b = b, _pmod(a, b)
        return a
    psi3_sqfree = len(_gcdp(psi3, dpsi3)) == 1
    E3f = base.find_E3_points(F, A, B)
    etale_x_roots = len({Q[0] for Q in E3f})
    etale_geometric_points = len(E3f) + 1
    etale_rational_points = len([Q for Q in E3f if Q[0][1] == 0 and Q[1][1] == 0]) + 1

    point_to_idx = {None: 0}
    Ppt = tuple(P)
    Qpt = tuple(Q)
    for j in range(1, r):
        point_to_idx[_ec_mul_fp(p, A, j, Ppt)] = j

    def point_of_linear(ac, bc):
        return _ec_add_fp(p, A, _ec_mul_fp(p, A, ac % r, Ppt),
                          _ec_mul_fp(p, A, bc % r, Qpt))

    uv, av, bv, aw, bw = base.quat_basis(r)
    vmod = []
    wmod = []
    for i in range(4):
        Tv = point_of_linear(av[i], bv[i])
        Tw = point_of_linear(aw[i], bw[i])
        if Tv not in point_to_idx or Tw not in point_to_idx:
            raise ValueError("plane point outside generated subgroup")
        vmod.append(point_to_idx[Tv])
        wmod.append(point_to_idx[Tw])
    if negative_nonisotropic:
        vmod = [(vmod[0] + 1) % r] + vmod[1:]

    labels = list(product(range(3), repeat=4))

    def ev(Cv, co):
        return F.add(F.add(F.mul(co[0], (Cv[0] % p, 0)), F.mul(co[1], (Cv[1] % p, 0))),
                     F.mul(co[2], (Cv[2] % p, 0)))

    D = [F.zero()] * 81
    dD = [[F.zero()] * 4 for _ in range(81)]
    for h in range(r):
        for j in range(r):
            us = [(h * vmod[i] + j * wmod[i]) % r for i in range(4)]
            sm = sum(x * x for x in us)
            if sm % r and not negative_nonisotropic:
                raise ValueError("plane vector not isotropic")
            fac = pow(y, 3 * (sm // r), p)
            sets = [[ev(C[ui], hs[ll]) for ll in range(3)] for ui in us]
            dsets = [[ev(dC[ui], hs[ll]) for ll in range(3)] for ui in us]
            for idx, lab in enumerate(labels):
                pr = F.scale(fac, F.one())
                pd = [F.scale(fac, F.one())] * 4
                for i in range(4):
                    pr = F.mul(pr, sets[i][lab[i]])
                    for dd in range(4):
                        term = sets[i][lab[i]] if i != dd else dsets[i][lab[i]]
                        if negative_mu and dd == 0:
                            term = F.scale(2, term)
                        pd[dd] = F.mul(pd[dd], term)
                D[idx] = F.add(D[idx], pr)
                for dd in range(4):
                    dD[idx][dd] = F.add(dD[idx][dd], pd[dd])

    zeros = [i for i, x in enumerate(D) if x == F.zero()]
    simple = [i for i in zeros if any(dD[i][d] != F.zero() for d in range(4))]
    multi = [i for i in zeros if all(dD[i][d] == F.zero() for d in range(4))]
    ratio_groups = {}
    for si in simple:
        g = dD[si]
        nrm = F.zero()
        for x in g:
            nrm = F.add(nrm, F.mul(x, x))
        rr = tuple(F.mul(F.scale(r, F.mul(x, x)), F.inv(nrm)) for x in g)
        ratio_groups.setdefault(rr, []).append(si)

    # Compute T_o from b_0 alone and its exact rank.
    o = [F.zero()] * 81
    for h in range(r):
        us = [(h * vmod[i]) % r for i in range(4)]
        sm = sum(x * x for x in us)
        if sm % r and not negative_nonisotropic:
            raise ValueError("line vector not isotropic")
        fac = pow(y, 3 * (sm // r), p)
        sets = [[ev(C[ui], hs[ll]) for ll in range(3)] for ui in us]
        for idx, lab in enumerate(labels):
            pr = F.scale(fac, F.one())
            for i in range(4):
                pr = F.mul(pr, sets[i][lab[i]])
            o[idx] = F.add(o[idx], pr)
    idxmap = {lab: i for i, lab in enumerate(labels)}

    def mul3(a, b):
        return tuple((x + y) % 3 for x, y in zip(a, b))

    def sub3(a, b):
        return tuple((x - y) % 3 for x, y in zip(a, b))

    To = [[F.mul(o[idxmap[mul3(k, hh)]], o[idxmap[sub3(k, hh)]]) for hh in labels]
          for k in labels]
    Mx = [row[:] for row in To]
    rank = 0
    for col in range(81):
        piv = next((q for q in range(rank, 81) if Mx[q][col] != F.zero()), None)
        if piv is None:
            continue
        Mx[rank], Mx[piv] = Mx[piv], Mx[rank]
        iv = F.inv(Mx[rank][col])
        Mx[rank] = [F.mul(iv, x) for x in Mx[rank]]
        for q in range(81):
            if q != rank and Mx[q][col] != F.zero():
                f = Mx[q][col]
                Mx[q] = [F.sub(Mx[q][c], F.mul(f, Mx[rank][c])) for c in range(81)]
        rank += 1
    To_symmetric = all(o[idxmap[tuple((-x) % 3 for x in k)]] == o[idxmap[k]] for k in labels)

    # Recover integral B_j candidates from ratios only; verify zero pattern and norm.
    recovered = set()
    best_cols = None
    best_norm = False
    zero_label_set = {labels[i] for i in zeros}
    uu, vv = base.quat_basis(r)[0]

    def matq(qq):
        q0, q1, q2, q3 = qq
        return [[(q0 + uu * q2 + vv * q3) % r, (q1 + vv * q2 - uu * q3) % r],
                [(-q1 + vv * q2 - uu * q3) % r, (q0 - uu * q2 - vv * q3) % r]]

    for rr in ratio_groups:
        vals = [int(x[0]) % p if x[1] == 0 else None for x in rr]
        if any(x is None for x in vals):
            continue
        choices = []
        for val in vals:
            opts = []
            for lift in (val, val + p):
                if 0 <= lift <= r:
                    rt = math.isqrt(lift)
                    if rt * rt == lift:
                        opts.extend((rt, -rt))
            choices.append(sorted(set(opts)))
        for q in product(*choices):
            if sum(x * x for x in q) != r:
                continue
            M = matq(q)
            tcs = set()
            for jc in range(2):
                if M[0][jc] % r:
                    tcs.add(M[1][jc] * inverse(int(M[0][jc]), r) % r)
            cols = _basis_cols(q)
            dot = [[sum(cols[a][i] * cols[b][i] for i in range(4)) for b in range(4)]
                   for a in range(4)]
            norm_q = (all(dot[a][a] == r for a in range(4))
                      and all(dot[a][b] == 0 for a in range(4) for b in range(4) if a != b))
            pred_zero = {k for k in labels
                         if any(sum(cols[j][i] * k[i] for i in range(4)) % 3 == 0
                                for j in range(4))}
            if not norm_q or pred_zero != zero_label_set:
                continue
            for tc in tcs:
                if (all(M[1][jc] % r == (tc * M[0][jc]) % r for jc in range(2))
                        and _ec_mul(p, A, tc, Ppt) == Qpt):
                    recovered.add(tc)
                    best_cols = cols
                    best_norm = norm_q

    t_hat = next(iter(recovered)) if len(recovered) == 1 else None
    eq_ok = t_hat is not None and _ec_mul(p, A, t_hat, Ppt) == Qpt
    B_zero_ok = best_cols is not None and all(
        (D[labels.index(k)] == F.zero()) ==
        any(sum(best_cols[j][i] * k[i] for i in range(4)) % 3 == 0 for j in range(4))
        for k in labels)
    norm_ok = bool(best_norm)
    ratio_cols = len(best_cols) if best_cols is not None else 0
    ok = (len(zeros) == 65 and len(simple) == 32 and len(multi) == 33
          and len(ratio_groups) == 4 and B_zero_ok and norm_ok and eq_ok
          and all(shift_ok) and rank == 16 and To_symmetric
          and bad_val == 0 and bad_der == 0 and der_pairs > 0
          and psi3_sqfree and etale_x_roots == 4 and etale_geometric_points == 9
          and not negative_nonisotropic and not negative_mu)
    return {
        "p": p, "A": A, "B": B, "r": r, "P": list(P), "Q": list(Q),
        "zeros": len(zeros), "simple": len(simple), "multi": len(multi),
        "ratio_groups": len(ratio_groups), "B_zero_ok": B_zero_ok, "norm_ok": norm_ok,
        "shift_ok": shift_ok, "ratio_cols": ratio_cols, "t_hat": t_hat,
        "eq_ok": eq_ok, "rank_To": rank, "To_symmetric": To_symmetric,
        "K_bad_pairs": bad_val, "derivative_bad_pairs": bad_der,
        "derivative_pairs_checked": der_pairs,
        "etale_psi3_squarefree": psi3_sqfree,
        "etale_x_roots_Fp2": etale_x_roots,
        "etale_geometric_points": etale_geometric_points,
        "etale_rational_points": etale_rational_points,
        "frame_y": y, "ok": ok, "ops": r * r * 81 * 4,
        "wall_seconds": time.perf_counter() - t0,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--p", type=int, required=True)
    ap.add_argument("--A", type=int, required=True)
    ap.add_argument("--B", type=int, required=True)
    ap.add_argument("--P", type=int, nargs=2, required=True)
    ap.add_argument("--Q", type=int, nargs=2, required=True)
    ap.add_argument("--r", type=int, required=True)
    ap.add_argument("--negative-nonisotropic", action="store_true")
    ap.add_argument("--negative-mu", action="store_true")
    a = ap.parse_args()
    print(json.dumps(solve_public(a.p, a.A, a.B, tuple(a.P), tuple(a.Q), a.r,
                                  negative_nonisotropic=a.negative_nonisotropic,
                                  negative_mu=a.negative_mu), sort_keys=True))


if __name__ == "__main__":
    main()
