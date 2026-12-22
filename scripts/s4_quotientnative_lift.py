#!/usr/bin/env python3
"""Exact O(log r) frame/derivative lift for quotient-native F_Q.

Public inputs only: (p, A, B, P, Q, r).  No q_index, no O(r) point table,
no cf.frames, no O(p) global-scale scan, and no cf.get_tensor inside the
provider.

Construction (Burkett frame identities):
  * Periodic frames c(T) = omega_T^3 g(T), g(T)=(1,x(T),y(T)), are
    generator-independent on the subgroup <P,Q>.
  * For a base point T, the global scale w_T in F_p is obtained in O(log p)
    from psi_T(r+1), psi_T(r+2) and the unique r-th root when
    gcd(r, p-1)=1; the zeta cocycle gives L_0(nT) and logs[1] in O(log r).
  * The bidegree-(2,2) K tensor is determined by six lifted frames c(uP);
    K6 is lifted to K_D by the accepted sparse lift.
  * The cube law K(F(u),F(v)) = F(u+v) tensor F(u-v) is evaluated as a
    dual-number recursion on nonnegative exponents a,b in O(log r),
    propagating both values and first variations without O(r) tables.
"""
from __future__ import annotations

import math
from functools import cache
from itertools import product

import numpy as np

import check_formal as cf
import geom_e2e_full as full
import geom_e2e_prototype as base
import s4_k4_cp_term_compression as jm
import s4_jet_direct_output_contraction as jd


def mod_sqrt(n, p):
    """Exact square root mod odd prime p, or None if non-residue."""
    n %= p
    if n == 0:
        return 0
    if pow(n, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(n, (p + 1) // 4, p)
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
    t = pow(n, q, p)
    r = pow(n, (q + 1) // 2, p)
    while t != 1:
        i = 0
        t2 = t
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = b * b % p
        t = t * c % p
        r = r * b % p
    return r


def ec_add(p, A, X, Y):
    if X is None:
        return Y
    if Y is None:
        return X
    x, y = X
    u, v = Y
    if x == u:
        if (y + v) % p == 0:
            return None
        m = (3 * x * x + A) * pow(2 * y, -1, p) % p
    else:
        m = (v - y) * pow(u - x, -1, p) % p
    z = (m * m - x - u) % p
    return z, (m * (x - z) - y) % p


def ec_mul(p, A, k, T):
    out = None
    q = T
    while k:
        if k & 1:
            out = ec_add(p, A, out, q)
        q = ec_add(p, A, q, q)
        k >>= 1
    return out


def zeta_cocycle_mul(p, A, T, n):
    """Return L_0(nT) with L_0(T)=0, L(U+V)=L(U)+L(V)-m(U,V)."""
    res_pt, res_L = None, 0
    base_pt, base_L = T, 0

    def add_zeta(U, lu, V, lv):
        if U is None:
            return V, lv
        if V is None:
            return U, lu
        x, y = U
        u, v = V
        if x == u:
            if (y + v) % p == 0:
                return None, (lu + lv) % p
            m = (3 * x * x + A) * pow(2 * y, -1, p) % p
        else:
            m = (v - y) * pow(u - x, -1, p) % p
        return ec_add(p, A, U, V), (lu + lv - m) % p

    while n:
        if n & 1:
            res_pt, res_L = add_zeta(res_pt, res_L, base_pt, base_L)
        base_pt, base_L = add_zeta(base_pt, base_L, base_pt, base_L)
        n >>= 1
    return res_pt, res_L


def make_psi(p, A, B, T):
    x0, y0 = T
    inv2y = pow(2 * y0 % p, -1, p)
    calls = [0]

    @cache
    def psi(j):
        calls[0] += 1
        if j in (0, 1):
            return j
        if j == 2:
            return 2 * y0 % p
        if j == 3:
            return (3 * x0**4 + 6 * A * x0 * x0 + 12 * B * x0 - A * A) % p
        if j == 4:
            return (
                4 * y0
                * (
                    x0**6
                    + 5 * A * x0**4
                    + 20 * B * x0**3
                    - 5 * A * A * x0 * x0
                    - 4 * A * B * x0
                    - 8 * B * B
                    - A**3
                )
            ) % p
        k = j // 2
        if j % 2:
            return (psi(k + 2) * psi(k) ** 3 - psi(k - 1) * psi(k + 1) ** 3) % p
        return (
            psi(k)
            * inv2y
            * (psi(k + 2) * psi(k - 1) ** 2 - psi(k - 2) * psi(k + 1) ** 2)
        ) % p

    return psi, calls


def _rank_mod(rows, p, max_cols=None):
    if not rows:
        return 0
    m = max_cols if max_cols is not None else len(rows[0])
    mat = [[int(v) % p for v in row[:m]] for row in rows]
    n = len(mat)
    row = 0
    for col in range(m):
        piv = next((i for i in range(row, n) if mat[i][col] % p), None)
        if piv is None:
            continue
        mat[row], mat[piv] = mat[piv], mat[row]
        inv = pow(mat[row][col], -1, p)
        mat[row] = [(v * inv) % p for v in mat[row]]
        for i in range(n):
            if i != row and mat[i][col] % p:
                f = mat[i][col] % p
                mat[i] = [(mat[i][j] - f * mat[row][j]) % p for j in range(m)]
        row += 1
        if row == n:
            break
    return row


def _inv_square_mod(mat, p):
    n = len(mat)
    aug = [
        [int(mat[i][j]) % p for j in range(n)]
        + [1 if i == j else 0 for j in range(n)]
        for i in range(n)
    ]
    for col in range(n):
        piv = next((i for i in range(col, n) if aug[i][col] % p), None)
        if piv is None:
            return None
        aug[col], aug[piv] = aug[piv], aug[col]
        inv = pow(aug[col][col], -1, p)
        aug[col] = [(v * inv) % p for v in aug[col]]
        for i in range(n):
            if i != col and aug[i][col] % p:
                f = aug[i][col] % p
                aug[i] = [(aug[i][j] - f * aug[col][j]) % p for j in range(2 * n)]
    return [[aug[i][n + j] for j in range(n)] for i in range(n)]


def quad_monomials(F, dF, p):
    """Degree-2 monomials and first variations in cf.labels(2) order."""
    x0, x1, x2 = F
    d0, d1, d2 = dF
    v = [
        x2 * x2 % p,
        x1 * x2 % p,
        x1 * x1 % p,
        x0 * x2 % p,
        x0 * x1 % p,
        x0 * x0 % p,
    ]
    dv = [
        (2 * x2 * d2) % p,
        (d1 * x2 + x1 * d2) % p,
        (2 * x1 * d1) % p,
        (d0 * x2 + x0 * d2) % p,
        (d0 * x1 + x0 * d1) % p,
        (2 * x0 * d0) % p,
    ]
    return v, dv


def fast_quat_basis(r):
    """Exact quaternion plane basis; O(log r) for large r instead of O(r) scan."""
    if r < 1_000_000:
        return base.quat_basis(r)
    if r % 4 == 1:
        u = mod_sqrt(r - 1, r)
        if u is None:
            raise ValueError("no sqrt(-1) mod r")
        v = 0
    else:
        found = None
        for u in range(1, 1000):
            v = mod_sqrt((r - 1 - u * u) % r, r)
            if v is not None:
                found = (u, v)
                break
        if found is None:
            raise ValueError("no quaternion basis pair in small scan")
        u, v = found
    inv2 = pow(2, -1, r)
    av = (inv2 % r, 0, (-u * inv2) % r, (-v * inv2) % r)
    bv = (0, (-inv2) % r, (-v * inv2) % r, (u * inv2) % r)
    aw = (0, inv2 % r, (-v * inv2) % r, (u * inv2) % r)
    bw = (inv2 % r, 0, (u * inv2) % r, (v * inv2) % r)
    return (u, v), av, bv, aw, bw


def _frame_base(p, A, B, T, r):
    """Return (c(T), dC(T), w_T, z0_T) in O(log p + log r) field ops."""
    x0, y0 = T
    if y0 == 0:
        raise ValueError("base point must not be 2-torsion")
    psi, calls = make_psi(p, A, B, T)
    pr1 = psi(r + 1)
    pr2 = psi(r + 2)
    if pr2 % p == 0:
        raise ValueError("psi(r+2) vanishes")
    y2 = (psi(2) * pr1 % p) * pow(pr2, -1, p) % p
    y = mod_sqrt(y2, p)
    if y is None:
        raise ValueError("no global scale y in F_p")
    ygood = None
    for yy in (y, (-y) % p):
        if (pr1 * pow(yy, r + 2, p) - 1) % p == 0:
            ygood = yy
            break
    if ygood is None:
        raise ValueError("no valid global scale y")
    if math.gcd(r, p - 1) != 1:
        raise ValueError("gcd(r,p-1)!=1: unique w lift not implemented for this curve")
    w = pow(ygood, pow(r, -1, p - 1), p)
    if (psi(r + 1) * pow(w, (r + 1) ** 2, p) - w) % p != 0:
        raise ValueError("w lift failed i=1 check")
    if (psi(r + 2) * pow(w, (r + 2) ** 2, p) - psi(2) * pow(w, 4, p)) % p != 0:
        raise ValueError("w lift failed i=2 check")
    c1 = pow(w, 3, p)
    c = (c1, c1 * x0 % p, c1 * y0 % p)
    _, L0 = zeta_cocycle_mul(p, A, T, r)
    z0 = (-L0 * pow(r, -1, p)) % p
    vec = (0, (-2 * y0) % p, (-3 * x0 * x0 - A) % p)
    dc = tuple((3 * z0 * c[i] + c[0] * vec[i]) % p for i in range(3))
    return c, dc, w, z0, psi, calls[0]


def _monomials_py(x, d, p):
    out = []
    for exps in cf.labels(d):
        v = 1
        for n, y in zip(exps, x):
            for _ in range(n):
                v = v * int(y) % p
        out.append(v)
    return out


def _lift_from_K_exact(K6, p):
    """Exact object-int K_D lift for large p (avoids cf.inner_inverse int64)."""
    K = np.asarray(K6, dtype=object).reshape(3, 3, 6, 6) % p
    from functools import cache

    @cache
    def lift(d):
        if d == 1:
            return K[::-1, ::-1].reshape(9, 36)
        grid = [(int(i), int(j), 1) for i, j, _ in cf.labels(2 * d)]
        G = np.array([_monomials_py(x, 2, p) for x in grid], dtype=object) % p
        H = np.array([_monomials_py(x, 2 * d, p) for x in grid], dtype=object) % p
        F, rank = cf.inner_inverse(H, p)
        if rank != len(grid):
            raise ValueError(f"lift inner_inverse rank {rank} != {len(grid)}")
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


class QuotientNativeFrameLift:
    """O(log r) value+derivative frame provider for the plane points."""

    def __init__(self, p, A, B, P, Q, r):
        self.p = int(p)
        self.A = int(A)
        self.B = int(B)
        self.P = tuple(int(x) for x in P)
        self.Q = tuple(int(x) for x in Q)
        self.r = int(r)
        self.inv2r = pow(2, -1, self.r)
        self.inv2p = pow(2, -1, self.p)
        self.p_dtype = jm._dtype_for_p(self.p)
        self.quat = fast_quat_basis(self.r)
        self.R = ec_add(self.p, self.A, self.P, self.Q)
        self.base_calls = 0
        self.psi_builds = 0
        self.psi_calls = 0
        self.zeta_calls = 0
        self.sqrt_calls = 0
        self.recursive_evals = 0
        self.monomial_calls = 0

        c0 = (0, 0, 1)
        dc0 = (0, 1, 0)
        self.base = {(0, 0): (c0, dc0)}
        self.psi_P = None
        self.w_P = None
        self.k6_indices = None
        for key, T in (((1, 0), self.P), ((0, 1), self.Q), ((1, 1), self.R)):
            if T is None:
                # P+Q=O: the origin frame is the unit value frame with
                # canonical derivative (0,1,0), matching _fdual(0,0).
                self.base[key] = ((0, 0, 1), (0, 1, 0))
                continue
            c, dc, w, z0, psi, pcalls = self._base_frame(T)
            self.base[key] = (c, dc)
            self.psi_calls += pcalls
            if key == (1, 0):
                self.psi_P = psi
                self.w_P = w
        self._fdual_cache = {}
        self._mono_cache = {}
        self._build_k6()

    def _base_frame(self, T):
        self.base_calls += 1
        self.sqrt_calls += 1
        self.zeta_calls += 1
        self.psi_builds += 1
        c, dc, w, z0, psi, pcalls = _frame_base(self.p, self.A, self.B, T, self.r)
        return c, dc, w, z0, psi, pcalls

    def _frame_at_index(self, u):
        u %= self.r
        if u == 0:
            return (0, 0, 1)
        T = ec_mul(self.p, self.A, u, self.P)
        omega = int(self.psi_P(u)) * pow(self.w_P, (u * u) % (self.p - 1), self.p) % self.p
        c0 = pow(omega, 3, self.p)
        return (c0, c0 * T[0] % self.p, c0 * T[1] % self.p)

    def _build_k6(self):
        candidates = []
        chosen = []
        rows = []
        by_u = {}
        for u in range(0, 50):
            c = self._frame_at_index(u)
            mono, _ = quad_monomials(c, (0, 0, 0), self.p)
            by_u[u] = mono
            if _rank_mod(rows + [mono], self.p) > len(rows):
                rows.append(mono)
                chosen.append(u)
            if len(chosen) == 6:
                break
        self.k6_indices = chosen if len(chosen) == 6 else None
        if self.k6_indices is None:
            raise ValueError("could not find 6 independent frame points for K6")
        S6 = [by_u[u] for u in self.k6_indices]
        S6_inv = _inv_square_mod(S6, self.p)
        if S6_inv is None:
            raise ValueError("S6 singular")
        frames_plus = {}
        frames_minus = {}
        for i, u in enumerate(self.k6_indices):
            for j, v in enumerate(self.k6_indices):
                ip = (u + v) % self.r
                im = (u - v) % self.r
                if ip not in frames_plus:
                    frames_plus[ip] = self._frame_at_index(ip)
                if im not in frames_minus:
                    frames_minus[im] = self._frame_at_index(im)
        # values[a][b][i][j] = c(u_i+u_j)[a] * c(u_i-u_j)[b]
        vals = [[[[0] * 6 for _ in range(6)] for _ in range(3)] for _ in range(3)]
        for i, u in enumerate(self.k6_indices):
            for j, v in enumerate(self.k6_indices):
                cp = frames_plus[(u + v) % self.r]
                cm = frames_minus[(u - v) % self.r]
                for a in range(3):
                    for b in range(3):
                        vals[a][b][i][j] = cp[a] * cm[b] % self.p
        K6_list = [[[[0] * 6 for _ in range(6)] for _ in range(3)] for _ in range(3)]
        for a in range(3):
            for b in range(3):
                for i in range(6):
                    for j in range(6):
                        acc = 0
                        for t in range(6):
                            for s in range(6):
                                acc += S6_inv[i][t] * vals[a][b][t][s] * S6_inv[j][s]
                        K6_list[a][b][i][j] = acc % self.p
        K6 = np.asarray(K6_list, dtype=self.p_dtype) % self.p
        self.K6 = K6
        self.k_nz = [
            (a, b, i, j, int(K6[a, b, i, j]) % self.p)
            for a in range(3)
            for b in range(3)
            for i in range(6)
            for j in range(6)
            if int(K6[a, b, i, j]) % self.p
        ]
        # Independent O(log r) K-law controls on points not used to fit K6.
        for u, v in ((6, 7), (6, 8), (7, 9)):
            Fu = self._frame_at_index(u)
            Fv = self._frame_at_index(v)
            Fp = self._frame_at_index((u + v) % self.r)
            Fm = self._frame_at_index((u - v) % self.r)
            u0, _ = quad_monomials(Fu, (0, 0, 0), self.p)
            v0, _ = quad_monomials(Fv, (0, 0, 0), self.p)
            for a in range(3):
                for b in range(3):
                    acc = 0
                    for aa, bb, i, j, coef in self.k_nz:
                        if aa == a and bb == b:
                            acc += coef * u0[i] * v0[j]
                    if acc % self.p != Fp[a] * Fm[b] % self.p:
                        raise ValueError("K6 independent K-law control failed")
        self.k6_k_law_controls = True
        # Dual-number K-law controls (values and first variations).
        for (a1, b1), (a2, b2) in (((2, 3), (3, 5)), ((6, 7), (4, 9)), ((1, 2), (5, 8))):
            Fu, dFu = self._fdual(a1, b1)
            Fv, dFv = self._fdual(a2, b2)
            M0, M1 = self._K_dual(Fu, dFu, Fv, dFv)
            Fp, dFp = self._fdual((a1 + a2) % self.r, (b1 + b2) % self.r)
            Fm, _ = self._fdual((a1 - a2) % self.r, (b1 - b2) % self.r)
            for i in range(3):
                for j in range(3):
                    if M0[i][j] != Fp[i] * Fm[j] % self.p:
                        raise ValueError("dual K-law value control failed")
                    if M1[i][j] != 2 * dFp[i] * Fm[j] % self.p:
                        raise ValueError("dual K-law derivative control failed")
        self.dual_k_law_controls = True
        if (self.p - 1) * (self.p - 1) < (1 << 63):
            self.k_lift_fn = jd._lift_from_Kfast(K6, self.p)
        else:
            self.k_lift_fn = _lift_from_K_exact(K6, self.p)

    def k_lift(self, d):
        return self.k_lift_fn(d)

    def plane_idx(self, u1, u2):
        _, av, bv, aw, bw = self.quat
        out = []
        for f in range(4):
            a = ((av[f] * u1 + aw[f] * u2) * self.inv2r) % self.r
            b = ((bv[f] * u1 + bw[f] * u2) * self.inv2r) % self.r
            out.append((a, b))
        return out

    def _K_dual(self, Fu, dFu, Fv, dFv):
        u0, u1 = quad_monomials(Fu, dFu, self.p)
        v0, v1 = quad_monomials(Fv, dFv, self.p)
        M0 = [[0, 0, 0], [0, 0, 0], [0, 0, 0]]
        M1 = [[0, 0, 0], [0, 0, 0], [0, 0, 0]]
        p = self.p
        for a, b, i, j, coef in self.k_nz:
            M0[a][b] += coef * u0[i] * v0[j]
            M1[a][b] += coef * (u1[i] * v0[j] + u0[i] * v1[j])
        for a in range(3):
            for b in range(3):
                M0[a][b] %= p
                M1[a][b] %= p
        return M0, M1

    def _fdual(self, a, b):
        a %= self.r
        b %= self.r
        key = (a, b)
        cached = self._fdual_cache.get(key)
        if cached is not None:
            return cached
        if a < 2 and b < 2:
            return self.base[(a, b)]
        d0 = a & 1
        d1 = b & 1
        u = ((a + d0) // 2, (b + d1) // 2)
        v = ((a - d0) // 2, (b - d1) // 2)
        Fu, dFu = self._fdual(*u)
        Fv, dFv = self._fdual(*v)
        M0, M1 = self._K_dual(Fu, dFu, Fv, dFv)
        Fd, _ = self.base[(d0, d1)]
        k = next(i for i in range(3) if Fd[i] % self.p)
        inv = pow(Fd[k], -1, self.p)
        inv2 = self.inv2p
        Fz = tuple((M0[i][k] * inv) % self.p for i in range(3))
        dFz = tuple((M1[i][k] * inv2 * inv) % self.p for i in range(3))
        out = (Fz, dFz)
        self._fdual_cache[key] = out
        self.recursive_evals += 1
        return out

    def frame_monomials(self, D, pair):
        a, b = pair
        a %= self.r
        b %= self.r
        key = (a, b, D)
        cached = self._mono_cache.get(key)
        if cached is not None:
            return cached
        F, dF = self._fdual(a, b)
        Fn = np.array(F, dtype=self.p_dtype) % self.p
        dFn = np.array(dF, dtype=self.p_dtype) % self.p
        m = cf.monomials(Fn, dFn, D, self.p)
        out = (np.asarray(m[0], dtype=self.p_dtype) % self.p,
               np.asarray(m[1], dtype=self.p_dtype) % self.p)
        self._mono_cache[key] = out
        self.monomial_calls += 1
        return out
