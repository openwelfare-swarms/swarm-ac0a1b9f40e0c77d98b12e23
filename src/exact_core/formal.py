"""FormalDoubler: exact marked formal theta doubling over F_p and dual numbers.

This is a pure-Python exact reimplementation of the argument in formal.tex
Sections 2-3.  It intentionally avoids NumPy integer arrays: every scalar is
a Python int, so no 64-bit overflow can occur even for p = 2^127 - 1.

Seams:
  * `PolynomialLift` constructs K_D by exact polynomial expansion (valid when
    2D >= p, unlike the upstream triangular-grid interpolation).
  * `FormalDoubler` accepts a frame oracle and optional quadratic phase matrix
    and can run with the Y-mark enabled or deliberately disabled.
"""
from __future__ import annotations

from functools import cache
from itertools import product
from math import gcd, isqrt
from typing import Callable, Iterable, Sequence

from .ring import ExactRing, ExactRingError, PurePyReferenceAdapter


def inv_mod(x: int, p: int) -> int:
    x %= p
    if x == 0:
        raise ExactRingError("division by non-unit in F_p")
    return pow(x, -1, p)


def sqrt_mod(x: int, p: int) -> int | None:
    """Exact modular square root; returns None when x is a non-square."""
    x %= p
    if x == 0:
        return 0
    if p % 4 == 3:
        y = pow(x, (p + 1) // 4, p)
        return y if y * y % p == x else None
    # Tonelli-Shanks for general odd prime p.
    if pow(x, (p - 1) // 2, p) != 1:
        return None
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(x, q, p), pow(x, (q + 1) // 2, p)
    while t != 1:
        i, tt = 1, t * t % p
        while tt != 1:
            tt = tt * tt % p
            i += 1
            if i == m:
                return None
        b = pow(c, 1 << (m - i - 1), p)
        r, t, c, m = r * b % p, t * b * b % p, b * b % p, i
    return r


def labels(a: int, d: int) -> tuple[tuple[int, ...], ...]:
    """All weak compositions of d into a parts in a fixed deterministic order."""
    if a == 1:
        return ((d,),)
    out = []

    def rec(prefix, rem, k):
        if k == 1:
            out.append(tuple(prefix + [rem]))
            return
        for v in range(rem + 1):
            rec(prefix + [v], rem - v, k - 1)

    rec([], d, a)
    return tuple(out)


@cache
def _labels4_cache(d):
    return labels(4, d)


def monomials(x: Sequence[int], dx: Sequence[int], d: int, p: int):
    """Evaluate monomials of degree d and their first variations.

    Returns a pair of lists (values, derivatives), both in `labels(len(x),d)`
    order.  Uses only Python ints.
    """
    n = len(x)
    exps = labels(n, d)
    vals, ders = [], []
    for e in exps:
        v, w = 1, 0
        for n_i, y, s in zip(e, x, dx):
            for _ in range(n_i):
                # d(v*y)/dt = (dv/dt)*y + v*(dy/dt) = w*y + v*s
                v, w = (v * y) % p, (w * y + v * s) % p
        vals.append(v)
        ders.append(w)
    return vals, ders


def _vec_add(a, b, p):
    return [[(a[0][i] + b[0][i]) % p for i in range(len(a[0]))],
            [(a[1][i] + b[1][i]) % p for i in range(len(a[1]))]]


def _vec_sub(a, b, p):
    return [[(a[0][i] - b[0][i]) % p for i in range(len(a[0]))],
            [(a[1][i] - b[1][i]) % p for i in range(len(a[1]))]]


def _vec_scale(a, c, p):
    return [[(x * c) % p for x in a[0]], [(x * c) % p for x in a[1]]]


def _mat_add(a, b, p):
    return ([[(a[0][i][j] + b[0][i][j]) % p for j in range(len(a[0][0]))]
             for i in range(len(a[0]))],
            [[(a[1][i][j] + b[1][i][j]) % p for j in range(len(a[1][0]))]
             for i in range(len(a[1]))])


def _mat_sub(a, b, p):
    return ([[(a[0][i][j] - b[0][i][j]) % p for j in range(len(a[0][0]))]
             for i in range(len(a[0]))],
            [[(a[1][i][j] - b[1][i][j]) % p for j in range(len(a[1][0]))]
             for i in range(len(a[1]))])


def _mat_scale(a, c, p):
    return ([[(x * c) % p for x in row] for row in a[0]],
            [[(x * c) % p for x in row] for row in a[1]])


def _mat_any(a):
    return any(any(row) for row in a[0]) or any(any(row) for row in a[1])


def _vec_any(a):
    return any(a[0]) or any(a[1])


def termwise_pair(a, b, p):
    """Outer product in dual numbers: a⊗b with first variations."""
    n = len(a[0])
    m = len(b[0])
    v0 = [[0] * m for _ in range(n)]
    v1 = [[0] * m for _ in range(n)]
    for i in range(n):
        ai0, ai1 = a[0][i], a[1][i]
        for j in range(m):
            v0[i][j] = ai0 * b[0][j] % p
            v1[i][j] = (ai1 * b[0][j] + ai0 * b[1][j]) % p
    return v0, v1


def _flat_matrix(mat):
    return [x for row in mat for x in row]


def _mat_vec_T(vec, tensor, p):
    """Compute vec @ tensor.T for a dual vector (2 components)."""
    in_len = len(tensor[0])
    if in_len != len(vec[0]):
        raise ExactRingError("tensor shape mismatch")
    out0 = []
    out1 = []
    for row in tensor:
        s0 = 0
        s1 = 0
        for j in range(in_len):
            c = row[j]
            if c:
                s0 += c * vec[0][j]
                s1 += c * vec[1][j]
        out0.append(s0 % p)
        out1.append(s1 % p)
    return [out0, out1]


class PolynomialLift:
    """Exact polynomial-expansion lift K_D of a bidegree-(2,2) tensor K.

    `K` is indexed K[i][j][m2][n2], where i,j are output frame coordinates
    (a entries each) and m2,n2 index degree-2 monomials in the two arguments
    (b_2 entries each).  K_D maps V_D(F(x))⊗V_D(F(y)) contractions to
    V_D(F(x+y))⊗V_D(F(x-y)); no grid interpolation or division by D! occurs.
    """

    def __init__(self, K, p: int, a: int):
        self.K = K
        self.p = p
        self.a = a
        self._cache = {}

    def _degree2_monomials(self):
        return labels(self.a, 2)

    def __call__(self, d: int):
        if d in self._cache:
            return self._cache[d]
        p = self.p
        a = self.a
        m2 = self._degree2_monomials()
        idx2 = {e: i for i, e in enumerate(m2)}
        exps_d = labels(a, d)
        exps_2d = labels(a, 2 * d)
        idx_2d = {e: i for i, e in enumerate(exps_2d)}
        b_d = len(exps_d)
        b_2d = len(exps_2d)

        # Expand each K[i][j] as dict {(x_exp, y_exp): coeff}.
        Kpoly = {}
        for i in range(a):
            for j in range(a):
                poly = {}
                for mi, ex in enumerate(m2):
                    for ni, ey in enumerate(m2):
                        c = self.K[i][j][mi][ni] % p
                        if c:
                            poly[(ex, ey)] = c
                Kpoly[i, j] = poly

        def mul_poly(P, Q):
            R = {}
            for (ex, ey), c in P.items():
                for (fx, fy), dcoef in Q.items():
                    key = (tuple(ex[t] + fx[t] for t in range(a)),
                           tuple(ey[t] + fy[t] for t in range(a)))
                    R[key] = (R.get(key, 0) + c * dcoef) % p
            return {k: v for k, v in R.items() if v}

        def expanded_indices(exp_tuple):
            out = []
            for coord, n in enumerate(exp_tuple):
                out.extend([coord] * n)
            return out

        rows = []
        for alpha in exps_d:
            la = expanded_indices(alpha)
            for beta in exps_d:
                lb = expanded_indices(beta)
                poly = {((0,) * a, (0,) * a): 1}
                for t in range(d):
                    poly = mul_poly(poly, Kpoly[la[t], lb[t]])
                row = [0] * (b_2d * b_2d)
                for (ex, ey), c in poly.items():
                    row[idx_2d[ex] * b_2d + idx_2d[ey]] = (row[idx_2d[ex] * b_2d + idx_2d[ey]] + c) % p
                rows.append(row)
        self._cache[d] = rows
        return rows


class QuadraticPhase:
    """Arbitrary quadratic scalar phase G(y)=prod_{i<=j} g_ij^{y_i y_j}.

    `matrix` is a symmetric matrix of units g_ij in F_p^*.  Entries below the
    diagonal are ignored (or should equal the transpose); only i<=j used.
    """

    def __init__(self, p: int, matrix: Sequence[Sequence[int]]):
        self.p = p
        self.phase = [[int(v) % p for v in row] for row in matrix]
        for i, row in enumerate(self.phase):
            for j in range(i, len(row)):
                if row[j] == 0:
                    raise ExactRingError("phase g_ij must be a unit")

    def G_of_mask(self, mask: Sequence[int]) -> int:
        """G(delta) in F_p for a 0/1 parity mask."""
        p = self.p
        out = 1
        m = len(mask)
        for i in range(m):
            for j in range(i, m):
                out = out * pow(self.phase[i][j], (mask[i] * mask[j]) % (p - 1), p) % p
        return out

    def pow_quadratic(self, u: Sequence[int], multiplier: int) -> int:
        """G(u)^{multiplier} for integer multiplier (allowed negative)."""
        p = self.p
        out = 1
        m = len(u)
        for i in range(m):
            for j in range(i, m):
                e = (u[i] * u[j] * multiplier) % (p - 1)
                out = out * pow(self.phase[i][j], e, p) % p
        return out

    def D2_term(self, u: Sequence[int], mask: Sequence[int]) -> int:
        """D=2 correction ∏ g^{(u_i u_j - δ_i δ_j)/2}."""
        p = self.p
        out = 1
        m = len(u)
        for i in range(m):
            for j in range(i, m):
                num = u[i] * u[j] - mask[i] * mask[j]
                if num % 2 != 0:
                    raise ExactRingError("D=2 phase exponent is not integral")
                e = (num // 2) % (p - 1)
                out = out * pow(self.phase[i][j], e, p) % p
        return out


def elliptic_frames(p: int, a: int, b: int, P: tuple[int, int], r: int):
    """Periodic frames from check_formal.frames, in exact Python ints.

    For large p the scale w is solved from the same division-polynomial
    equations instead of scanning all of F_p.
    """
    O = None
    rhs = lambda x: (x * x * x + a * x + b) % p

    def add(T, U):
        if T is O:
            return U
        if U is O:
            return T
        x, y = T
        u, v = U
        if x == u:
            if (v + y) % p == 0:
                return O
            m = (3 * x * x + a) * inv_mod(2 * y, p) % p
        else:
            m = (v - y) * inv_mod(u - x, p) % p
        z = (m * m - x - u) % p
        return (z, (m * (x - z) - y) % p)

    if (4 * a ** 3 + 27 * b ** 2) % p == 0 or rhs(P[0]) != P[1] ** 2 % p:
        raise ExactRingError("invalid elliptic curve or point")
    subset = [O]
    for _ in range(r - 1):
        subset.append(add(P, subset[-1]))
    if len(set(subset)) != r or add(P, subset[-1]) is not O:
        raise ExactRingError("point does not have exact order r")

    x, y = P

    @cache
    def psi(j):
        if j in (0, 1):
            return j
        if j == 2:
            return 2 * y % p
        if j == 3:
            return (3 * x ** 4 + 6 * a * x * x + 12 * b * x - a * a) % p
        if j == 4:
            return (4 * y * (x ** 6 + 5 * a * x ** 4 + 20 * b * x ** 3
                             - 5 * a * a * x * x - 4 * a * b * x - 8 * b * b - a ** 3)) % p
        k = j // 2
        if j % 2:
            return (psi(k + 2) * psi(k) ** 3 - psi(k - 1) * psi(k + 1) ** 3) % p
        return psi(k) * inv_mod(2 * y, p) * (psi(k + 2) * psi(k - 1) ** 2
                                               - psi(k - 2) * psi(k + 1) ** 2) % p

    # Solve w from i=1 and i=2: w^(2r) = psi(2)*psi(r+1)/psi(r+2).
    K = psi(2) * psi(r + 1) % p * inv_mod(psi(r + 2), p) % p
    z0 = sqrt_mod(K, p)
    candidates = []
    if z0 is not None:
        candidates = [z0 % p, (-z0) % p]
    w = None
    for z in candidates:
        if gcd(r, p - 1) == 1:
            cand = pow(z, inv_mod(r, p - 1), p)
            roots = [cand]
        else:
            # If r divides p-1 and gcd(r, (p-1)/r)=1, this still finds a root
            # of w^r=z provided z is in the subgroup (checked below).
            s = (p - 1) // r
            roots = []
            if gcd(r, s) == 1:
                base = pow(z, inv_mod(r, s), p)
                # All r-th roots differ by an r-th root of unity.  Find a
                # generator of that small subgroup without scanning F_p^*.
                zeta = None
                for g in range(2, min(p, 200)):
                    cand_zeta = pow(g, s, p)
                    if cand_zeta != 1:
                        zeta = cand_zeta
                        break
                if zeta is not None:
                    cur = 1
                    for _ in range(r):
                        roots.append(base * cur % p)
                        cur = cur * zeta % p
            else:
                # r^2 | p-1: obtain one root and adjust by the small
                # r^2-root-of-unity subgroup (r is 7 or 11 here).
                # Use exponent inverse modulo M=(p-1)/r^2 and brute the
                # at-most-r^2 adjustment; this keeps the cost O(r^2 log p).
                M = (p - 1) // (r * r)
                e = inv_mod(r, M) if M > 1 and gcd(r, M) == 1 else None
                if e is not None:
                    u = pow(z, e, p)
                    # find zeta generator of order r^2 subgroup
                    zeta = None
                    for g in range(2, min(p, 500)):
                        cg = pow(g, M, p)
                        if pow(cg, r * r, p) == 1 and cg != 1:
                            zeta = cg
                            break
                    if zeta is not None:
                        # u^r = z * (z^M)^k; multiply u by an r^2-root
                        # of unity alpha with alpha^r cancelling the factor.
                        target = inv_mod(pow(z, M, p), p)
                        # Solve alpha^r = target^k by brute over r^2 roots.
                        # Actually u^r / z = (z^M)^k; we need alpha^r = (u^r/z)^-1.
                        ratio = pow(u, r, p) * inv_mod(z, p) % p
                        alpha_cur = 1
                        roots = []
                        for _ in range(r * r):
                            if pow(alpha_cur, r, p) * ratio % p == 1:
                                roots.append(u * alpha_cur % p)
                            alpha_cur = alpha_cur * zeta % p
                else:
                    # rare fallback for tiny p
                    roots = [t for t in range(1, p) if pow(t, r, p) == z]
        for cand in roots:
            if all((psi(i + r) * pow(cand, (i + r) ** 2, p)
                    - psi(i) * pow(cand, i * i, p)) % p == 0 for i in range(1, r)):
                w = cand
                break
        if w is not None:
            break
    if w is None:
        raise ExactRingError("no periodic scale w found")

    omega = [psi(i) * pow(w, i * i, p) % p for i in range(r)]
    C = [(0, 0, 1)]
    for i in range(1, r):
        x0, y0 = subset[i]
        c0 = pow(omega[i], 3, p)
        C.append((c0, c0 * x0 % p, c0 * y0 % p))

    increment = [0, 0]
    for j in range(1, r - 1):
        u, v = subset[j]
        m = ((3 * u * u + a) * inv_mod(2 * v, p) if j == 1
             else (v - P[1]) * inv_mod(u - P[0], p))
        increment.append((increment[-1] - m) % p)
    z0log = -increment[-1] * inv_mod(r, p) % p
    logs = [(j * z0log + s) % p for j, s in enumerate(increment)]
    if not all((logs[j] + logs[-j]) % p == 0 for j in range(r)):
        raise ExactRingError("non-odd log frame")
    dC = [(0, 1, 0)]
    for j, (x0, y0) in enumerate(subset[1:], 1):
        vec = (0, (-2 * y0) % p, (-(3 * x0 * x0 + a)) % p)
        dC.append(tuple((3 * logs[j] * C[j][t] + C[j][0] * vec[t]) % p for t in range(3)))
    return C, dC


Composition = tuple[tuple[int, int]]


def section91_mu_dual(d: int, r: int, p: int, corrupt: int = 0):
    """Return dual-number pair (value, eps-coeff) for mu = 1 - eps*d/r.

    `corrupt` adds an optional deliberate perturbation to the eps coefficient.
    """
    return (1, (-d * inv_mod(r, p) + corrupt) % p)


def dual_mul(a, b, p):
    return (a[0] * b[0] % p, (a[0] * b[1] + a[1] * b[0]) % p)


def dual_pow(a, n, p):
    out = (1, 0)
    base = a
    e = n
    while e:
        if e & 1:
            out = dual_mul(out, base, p)
        base = dual_mul(base, base, p)
        e >>= 1
    return out


class FormalDoubler:
    """Marked formal theta doubling engine.

    The engine is deliberately written over exact Python ints and an explicit
    `ExactRing` adapter (used for ring/matrix invariants and interface parity).
    """

    def __init__(self, p: int, a: int, r: int, weights: Sequence[int],
                 nform: Sequence[int], shifts: Sequence[int],
                 frame_oracle: Callable, K: PolynomialLift,
                 phase: QuadraticPhase | None = None,
                 y_mark: bool = True,
                 ring: ExactRing | None = None):
        self.p = int(p)
        self.a = int(a)
        self.r = int(r)
        self.W = tuple(int(w) for w in weights)
        self.m = len(self.W)
        self.n = tuple(int(v) for v in nform)
        self.shifts = tuple(int(v) for v in shifts)
        self.frame_oracle = frame_oracle  # (j, h, D) -> (vals, ders)
        self.K = K
        self.phase = phase
        # Optional diagnostic seam: 0 means exact mu, 1 perturbs the
        # dual-number correction mu = 1 - eps*d/r (Section 9.1).
        self.mu_corruption = 0
        self.y_mark = y_mark
        self.ring = ring or PurePyReferenceAdapter(self.p)
        self.inv2r = inv_mod(2, self.r)
        self.inv2p = inv_mod(2, self.p)
        self.seen_vectors = 0
        self.vanishing_unmarked_minima = 0
        self.max_degree_built = 0

    def masks(self):
        return list(product((0, 1), repeat=self.m))

    def mu(self, mask):
        return sum(v * w for v, w in zip(mask, self.W))

    def mu_dual(self, d: int):
        return section91_mu_dual(d, self.r, self.p, corrupt=self.mu_corruption)

    def raw(self, u, D):
        p = self.p
        j = sum(x * y for x, y in zip(self.n, u)) * self.inv2r % self.r
        h = sum(x * y for x, y in zip(self.shifts, u)) * self.inv2p % p
        vals, ders = self.frame_oracle(j, h, D)
        return [list(vals), list(ders)]

    def phase_factor(self, u, mask, D):
        if self.phase is None:
            return 1
        if D == 1:
            # Only the integral mask is evaluated at D=1; then u=2x is even
            # and G(2x)^{1/4}=G(x), an integer exponent.
            return self.phase.pow_quadratic([v // 2 for v in u], 1)
        if D == 2:
            return self.phase.D2_term(u, mask)
        if D % 4 == 0:
            return self.phase.pow_quadratic(u, D // 4)
        raise ExactRingError("unexpected degree for phase rule")

    def direct(self, mask, D, limit):
        p = self.p
        tab = {}
        bounds = [isqrt((self.mu(mask) + limit) // w) for w in self.W]
        ranges = [[x for x in range(-B, B + 1) if x % 2 == h]
                  for B, h in zip(bounds, mask)]
        for u in product(*ranges):
            i = sum(w * x * x for x, w in zip(u, self.W)) - self.mu(mask)
            if i > limit:
                continue
            ykey = sum(u) if self.y_mark else 0
            fac = self.phase_factor(u, mask, D)
            vec = self.raw(u, D)
            if fac != 1:
                vec = _vec_scale(vec, fac, p)
            key = (i, ykey)
            if key in tab:
                tab[key] = _vec_add(tab[key], vec, p)
            else:
                tab[key] = [list(vec[0]), list(vec[1])]
        return {k: v for k, v in tab.items() if _vec_any(v)}

    def square_root(self, mask, D, limit, square):
        p = self.p
        X = self.direct(mask, D, 0)
        top = sum(mask) if self.y_mark else 0
        if (0, top) not in X:
            raise ExactRingError("vanishing unmarked minimum (Y-mark needed)")
        A = [[X[0, top][0][i] for i in range(len(X[0, top][0]))], [X[0, top][1][i] for i in range(len(X[0, top][1]))]]
        pivot = next((i for i, c in enumerate(A[0]) if c), None)
        if pivot is None:
            raise ExactRingError("vanishing unmarked minimum (Y-mark needed)")
        invA = inv_mod(A[0][pivot], p)
        inv2 = invA * self.inv2p % p

        def reduce_value(V):
            # V is a pair (v0, v1) of b_D x b_D matrices.
            v0, v1 = V
            y0 = v0[pivot][pivot] * inv2 % p
            w0 = [((v0[pivot][j] - A[0][j] * y0) % p) * invA % p for j in range(len(A[0]))]
            # termwise derivative of A*Y + Y*A is A1*y0 + A0*y1 + y1*A0 + y0*A1
            dv0 = [[(v1[i][j] - A[1][i] * w0[j] - w0[i] * A[1][j]) % p
                    for j in range(len(w0))] for i in range(len(w0))]
            # Solve A0⊗y1 + y1⊗A0 = dv0 -? wait dual expansion:
            # (A0+A1e)(y0+y1e)+(y0+y1e)(A0+A1e)
            # eps coeff = A0⊗y1 + A1⊗y0 + y1⊗A0 + y0⊗A1.
            dv = [[(v1[i][j] - A[1][i] * w0[j] - A[1][j] * w0[i]) % p
                   for j in range(len(w0))] for i in range(len(w0))]
            y1 = dv[pivot][pivot] * inv2 % p
            w1 = [((dv[pivot][j] - A[0][j] * y1) % p) * invA % p for j in range(len(A[0]))]
            out = [w0, w1]
            lhs = _mat_add(termwise_pair(A, out, p), termwise_pair(out, A, p), p)
            if lhs != V:
                raise ExactRingError("dual square-root reduction check failed")
            return out

        for k in range(1, limit + 1):
            row = {j: v for (i, j), v in square.items() if i == k}
            def subtract(j, M):
                if j in row:
                    row[j] = _mat_sub(row[j], M, p)
                    if not _mat_any(row[j]):
                        row.pop(j)
                else:
                    neg = _mat_scale(M, p - 1, p)
                    if _mat_any(neg):
                        row[j] = neg
            # subtract X_i⊗X_j for i+j=k
            xitems = list(X.items())
            for (i, j), u in xitems:
                for (l, h), v in xitems:
                    if i + l == k:
                        subtract(j + h, termwise_pair(u, v, p))
            # The formal X entries are vectors; `square` stores matrices.
            # X[k,h-top] must be a vector, so solve row values one Y-leading
            # monomial at a time as in check_formal.py.
            while row:
                h = max(row)
                # row[h] is a matrix (2,b_D,b_D); reduce_value expects that.
                Y = reduce_value(row[h])
                for (i, j), U in list(X.items()):
                    if i == 0:
                        prod = _mat_add(termwise_pair(U, Y, p), termwise_pair(Y, U, p), p)
                        subtract(h - top + j, prod)
                X[k, h - top] = Y
                if row and max(row) >= h:
                    raise ExactRingError("Y-mark leading order did not decrease")
        return X

    def build(self, D=1, limit=4):
        return self._build(D, limit)

    def _build(self, D, limit):
        p = self.p
        # check_formal.py always evaluates every parity mask at every build
        # level (including D=1), and only the mask-0 result is the requested
        # integral sum.  Counter parity masks are needed for valid recursion.
        masks = self.masks() if (self.phase is None or D > 1) else [tuple(0 for _ in range(self.m))]
        if limit < 4:
            return {mask: self.direct(mask, D, 0) for mask in masks}
        high = self._build(2 * D, limit // 2)
        tensor = self.K(D)
        out = {}
        bD = len(labels(self.a, D))
        for mask in masks:
            square = {}
            for c in self.masks():
                a_mask = tuple(s ^ t for s, t in zip(c, mask))
                sh = 2 * (self.mu(c) + self.mu(a_mask) - self.mu(mask))
                if sh > limit:
                    continue
                # Phase corrections from Section 2.3.
                corr = 1
                if self.phase is not None:
                    if D == 1:
                        # Both children have the same mask gamma; multiply by G(gamma).
                        corr = self.phase.G_of_mask(c)
                    elif D == 2:
                        corr = inv_mod(self.phase.G_of_mask(mask), p)
                for (i, j), U in high[a_mask].items():
                    for (l, h), V in high[c].items():
                        k = sh + 2 * (i + l)
                        if k > limit:
                            continue
                        T = termwise_pair(U, V, p)
                        # Flatten T to 2 x (b_high^2), then apply K_D^T.
                        flat0 = _flat_matrix(T[0])
                        flat1 = _flat_matrix(T[1])
                        outvec = _mat_vec_T([flat0, flat1], tensor, p)
                        if corr != 1:
                            outvec = _vec_scale(outvec, corr, p)
                        # outvec length b_D^2 -> reshape as b_D x b_D
                        M0 = [outvec[0][r * bD:(r + 1) * bD] for r in range(bD)]
                        M1 = [outvec[1][r * bD:(r + 1) * bD] for r in range(bD)]
                        key = (k, 2 * j)
                        if key in square:
                            square[key] = [[(square[key][0][r][t] + M0[r][t]) % p for t in range(bD)]
                                          for r in range(bD)], \
                                         [[(square[key][1][r][t] + M1[r][t]) % p for t in range(bD)]
                                          for r in range(bD)]
                        else:
                            square[key] = (M0, M1)
            # D=2 phase correction divides the RHS by G(delta).  We already
            # applied `corr` per contribution above; square_root then uses it.
            tab = self.square_root(mask, D, limit, square)
            # Verify against direct enumeration when limit is modest.
            if limit <= 20:
                expected = self.direct(mask, D, limit)
                if set(tab) != set(expected):
                    raise ExactRingError(
                        f"support mismatch at p={p}, D={D}, mask={mask}: "
                        f"{len(tab)} vs {len(expected)}")
                for k in tab:
                    if tab[k] != expected[k]:
                        raise ExactRingError(
                            f"coefficient mismatch at p={p}, D={D}, mask={mask}, key={k}")
            out[mask] = tab
            self.seen_vectors += len(tab)
            v0 = [0] * len(labels(self.a, D))
            for (ti, tj), V in tab.items():
                if ti == 0:
                    for idx0, x in enumerate(V[0]):
                        v0[idx0] = (v0[idx0] + x) % p
            self.vanishing_unmarked_minima += int(not any(v0))
        self.max_degree_built = max(self.max_degree_built, D)
        return out

    def run(self, cutoff: int = 4):
        return self.build(1, cutoff)


def recovering_k_from_frames(p: int, frames):
    """Recover the bidegree-(2,2) tensor K from a frame orbit.

    Accepts (C, dC) where every C[j] has `a` coordinates.  G rows returned
    from ExactRing.inner_inverse are single-component tuples; convert at the
    seam so this routine works identically with PurePy and FLINT adapters.
    """
    C, dC = frames
    a = len(C[0])
    r = len(C)
    zero = [0] * a
    S = [monomials(x, zero, 2, p)[0] for x in C]
    ring = PurePyReferenceAdapter(p)
    G, rank = ring.inner_inverse(S)
    b2 = len(labels(a, 2))
    if rank != b2:
        raise ExactRingError("frame evaluation matrix rank < b_2")
    Gint = [[int(v[0]) % p for v in row] for row in G]
    values = [[[[C[(i + j) % r][u] * C[(i - j) % r][v] % p
                  for v in range(a)] for u in range(a)]
               for j in range(r)] for i in range(r)]
    Kout = [[[[0] * b2 for _ in range(b2)] for _ in range(a)] for _ in range(a)]
    for i in range(a):
        for j in range(a):
            for m in range(b2):
                for n in range(b2):
                    s = 0
                    for x in range(r):
                        gx = Gint[m][x]
                        if not gx:
                            continue
                        for y in range(r):
                            gy = Gint[n][y]
                            if gy:
                                s += gx * values[x][y][i][j] * gy
                    Kout[i][j][m][n] = s % p
    return Kout
