"""ExactRing: exact finite-field and square-zero dual ring arithmetic.

Every operation is overflow-free for arbitrary-size primes.  Two adapters
are provided behind the same small interface:
  * FlintAdapter: uses python-flint fmpz_mod arithmetic (arbitrary precision).
  * PurePyReferenceAdapter: uses Python int and modular inverse (independent).
"""
from __future__ import annotations

from typing import Iterable, Sequence


class ExactRingError(ValueError):
    """Raised when an exact algebraic requirement (unit, shape, ...) fails."""


class ExactRing:
    """Minimal exact arithmetic seam over F_p and square-zero extensions."""

    def __init__(self, p: int, c: int = 0):
        if p < 3 or p % 2 == 0:
            raise ExactRingError(f"p must be an odd prime >= 3, got {p}")
        self.p = int(p)
        self.c = int(c)
        if self.c < 0:
            raise ExactRingError("number of nilpotents must be nonnegative")

    # Elements are represented by adapters; these methods define the seam.
    def zero(self):
        raise NotImplementedError

    def one(self):
        raise NotImplementedError

    def from_int(self, x: int):
        raise NotImplementedError

    def to_int(self, x) -> int:
        raise NotImplementedError

    def add(self, a, b):
        raise NotImplementedError

    def sub(self, a, b):
        raise NotImplementedError

    def mul(self, a, b):
        raise NotImplementedError

    def inv(self, a):
        raise NotImplementedError

    def neg(self, a):
        raise NotImplementedError

    def pow(self, a, n: int):
        raise NotImplementedError

    def is_zero(self, a) -> bool:
        raise NotImplementedError

    def is_unit(self, a) -> bool:
        raise NotImplementedError

    # Matrices are lists of lists of ring elements.
    def mat_mul(self, A, B):
        n, k, m = len(A), len(B), len(B[0])
        if len(A[0]) != k:
            raise ExactRingError("matrix shape mismatch")
        out = [[self.zero() for _ in range(m)] for _ in range(n)]
        for i in range(n):
            for j in range(m):
                s = self.zero()
                for t in range(k):
                    s = self.add(s, self.mul(A[i][t], B[t][j]))
                out[i][j] = s
        return out

    def inner_inverse(self, A):
        """Return (G, rank) with A G A = A over the residue field.

        Works over the residue field F_p only (dual-ring derivative lifting is
        handled separately in FormalDoubler).  A may be rectangular.
        """
        n = len(A)
        width = len(A[0]) if n else 0
        # Build augmented matrix [A | I] over the ring's residue field.
        aug = []
        for i in range(n):
            row = [self.from_int(self.to_int(A[i][j]) % self.p) for j in range(width)]
            row += [self.one() if i == j else self.zero() for j in range(n)]
            aug.append(row)
        pivots = []
        for col in range(width):
            i = len(pivots)
            if i >= n:
                break
            pivot_row = None
            for j in range(i, n):
                if not self.is_zero(aug[j][col]):
                    # Require a unit in the residue field (not merely nilpotent).
                    if self.is_unit(aug[j][col]):
                        pivot_row = j
                        break
            if pivot_row is None:
                continue
            aug[i], aug[pivot_row] = aug[pivot_row], aug[i]
            pivinv = self.inv(aug[i][col])
            aug[i] = [self.mul(x, pivinv) for x in aug[i]]
            for j in range(n):
                if j == i:
                    continue
                f = aug[j][col]
                if not self.is_zero(f):
                    aug[j] = [self.sub(aug[j][t], self.mul(f, aug[i][t]))
                              for t in range(len(aug[j]))]
            pivots.append(col)
        G = [[self.zero() for _ in range(n)] for _ in range(width)]
        for row_idx, col in enumerate(pivots):
            for j in range(n):
                G[col][j] = aug[row_idx][width + j]
        return G, len(pivots)


class PurePyReferenceAdapter(ExactRing):
    """Pure arbitrary-precision Python implementation.

    Elements are tuples (a0, a1, ..., ac) of ints in [0,p).  Multiplication in
    R = F_p[eps_1,...,eps_c]/(eps_i eps_j) is (a0*b0, a0*b_i + b0*a_i).
    """

    def __init__(self, p: int, c: int = 0):
        super().__init__(p, c)

    def _norm(self, x: int) -> int:
        return int(x) % self.p

    def zero(self):
        return (0,) * (self.c + 1)

    def one(self):
        return (1,) + (0,) * self.c

    def from_int(self, x: int):
        x = int(x)
        if self.c == 0:
            return (self._norm(x),)
        # From a base-field integer: higher nilpotent components zero.
        return (self._norm(x),) + (0,) * self.c

    def from_components(self, comps: Sequence[int]):
        if len(comps) != self.c + 1:
            raise ExactRingError("component count mismatch")
        return tuple(self._norm(v) for v in comps)

    def to_int(self, x) -> int:
        return int(x[0]) if isinstance(x, tuple) else int(x)

    def add(self, a, b):
        return tuple((x + y) % self.p for x, y in zip(a, b))

    def sub(self, a, b):
        return tuple((x - y) % self.p for x, y in zip(a, b))

    def neg(self, a):
        return tuple((-x) % self.p for x in a)

    def mul(self, a, b):
        if self.c == 0:
            return ((a[0] * b[0]) % self.p,)
        a0, b0 = a[0], b[0]
        return (a0 * b0 % self.p,) + tuple(
            (a0 * b[i] + b0 * a[i]) % self.p for i in range(1, self.c + 1))

    def inv(self, a):
        a0 = a[0]
        if a0 % self.p == 0:
            raise ExactRingError("non-unit: residue component vanishes")
        inv0 = pow(a0, -1, self.p)
        if self.c == 0:
            return (inv0,)
        # (a0 + eps)^-1 = a0^-1 - a0^-2 eps because eps^2 = 0.
        coef = (-inv0 * inv0) % self.p
        return (inv0,) + tuple((coef * a[i]) % self.p for i in range(1, self.c + 1))

    def pow(self, a, n: int):
        if n < 0:
            return self.pow(self.inv(a), -n)
        if n == 0:
            return self.one()
        # exponentiation by squaring
        out, base = self.one(), a
        e = n
        while e:
            if e & 1:
                out = self.mul(out, base)
            base = self.mul(base, base)
            e >>= 1
        return out

    def is_zero(self, a) -> bool:
        return all(v == 0 for v in a)

    def is_unit(self, a) -> bool:
        return a[0] % self.p != 0


class FlintAdapter(PurePyReferenceAdapter):
    """FLINT-backed adapter with arbitrary-precision fmpz_mod arithmetic.

    We use python-flint's fmpz_mod_ctx scalars for all arithmetic and keep a
    tuple representation compatible with the seam.  Matrix inversion and
    scalar operations are exact; no int64 truncation occurs anywhere.
    """

    def __init__(self, p: int, c: int = 0):
        super().__init__(p, c)
        try:
            from flint import fmpz_mod_ctx
        except Exception as exc:  # pragma: no cover - dependency guard
            raise ExactRingError(f"python-flint is required: {exc}") from exc
        self._ctx = fmpz_mod_ctx(self.p)

    def _mod(self, x: int):
        from flint import fmpz_mod
        return fmpz_mod(int(x) % self.p, self._ctx)

    def from_int(self, x: int):
        if self.c == 0:
            return (int(self._mod(x)),)
        return (int(self._mod(x)),) + (0,) * self.c

    def from_components(self, comps: Sequence[int]):
        if len(comps) != self.c + 1:
            raise ExactRingError("component count mismatch")
        return tuple(int(self._mod(v)) for v in comps)

    def add(self, a, b):
        return tuple(int(self._mod(x) + self._mod(y)) for x, y in zip(a, b))

    def sub(self, a, b):
        return tuple(int(self._mod(x) - self._mod(y)) for x, y in zip(a, b))

    def neg(self, a):
        return tuple(int(-self._mod(x)) for x in a)

    def mul(self, a, b):
        if self.c == 0:
            return (int(self._mod(a[0]) * self._mod(b[0])),)
        a0, b0 = self._mod(a[0]), self._mod(b[0])
        out0 = int(a0 * b0)
        out = [out0]
        for i in range(1, self.c + 1):
            out.append(int(a0 * self._mod(b[i]) + b0 * self._mod(a[i])))
        return tuple(out)

    def inv(self, a):
        if a[0] % self.p == 0:
            raise ExactRingError("non-unit: residue component vanishes")
        inv0 = self._mod(a[0]) ** -1
        if self.c == 0:
            return (int(inv0),)
        inv0i = int(inv0)
        coef = (-inv0i * inv0i) % self.p
        return (inv0i,) + tuple((coef * a[i]) % self.p for i in range(1, self.c + 1))

    def is_zero(self, a) -> bool:
        return all(int(self._mod(v)) == 0 for v in a)

    def is_unit(self, a) -> bool:
        return int(self._mod(a[0])) != 0
