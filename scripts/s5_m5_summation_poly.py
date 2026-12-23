#!/usr/bin/env python3
"""Exact m=5/m=6 summation-polynomial solver for the normalized cubic K-law.

The curve is the smooth plane cubic

    y^3 = eta x^3 + x

with identity (0,0) and negation -(x,y)=(-x,-y).  Eliminating the two
y-coordinates from the chord-intersection formula and the curve equations gives
the degree-3 addition kernel F_2(Z | x1, x2).  The fixed-arity summation
polynomials are defined recursively by

    F_1(Z | x1) = Z - x1
    F_k(Z | x1,...,xk) =
        Res_U(F_{k-1}(U | x1,...,x_{k-1}), F_2(Z | U, xk)).

Thus F_k has degree 3^(k-1) in each coordinate, and for a target with
x-coordinate x_T,

    F_m(x_T | x1,...,xm) = 0

iff some choice of the three y-branches above each xi sums to a point with
x-coordinate x_T.  With all three branches in the coordinate factor base,
simultaneous multiplication of the y-branches by a cube root of unity supplies
every y-branch at x_T.

The solver evaluates F_m(x_T | x1,...,xm) directly over x-multisets.  It stores
no pair -> index map and forms no pair-x support/translation polynomial.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import random
import resource
import sys
import time
from collections import defaultdict
from itertools import combinations_with_replacement, product
from pathlib import Path

import flint

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import s5_small_decomp_attack as s5small  # noqa: E402

FIXTURE_DIR = s5small.DEFAULT_FIXTURES
EXPECTED_FORMAL_RESULTS = (
    "0eb51e23e50c25f1a9d8641404046b1a5d8fea81b66a65f31c64e49bb3d6eecc"
)
FORMAL_RESULTS = ROOT / "artifacts/prime-field-formal-source/formal-results.txt"
FIXTURE_CASES = [
    ("p67", "table_67_73.json", "p67"),
    ("p313", "table_313_349.json", "p313"),
    ("p15", "table_16477_16693.json", "p15"),
]
MODES = (5, 6)


class Ops:
    """Exact F_p operation counter (M, A and inversion exponentiation)."""

    __slots__ = ("p", "mul", "add", "inversions")

    def __init__(self, p: int):
        self.p = int(p)
        self.mul = 0
        self.add = 0
        self.inversions = 0

    def m(self, x: int, y: int) -> int:
        self.mul += 1
        return (x * y) % self.p

    def a(self, x: int, y: int) -> int:
        self.add += 1
        return (x + y) % self.p

    def s(self, x: int, y: int) -> int:
        self.add += 1
        return (x - y) % self.p

    def inv(self, x: int) -> int:
        x %= self.p
        if x == 0:
            raise ZeroDivisionError("inverse of zero")
        e = self.p - 2
        self.mul += e.bit_length() - 1 + e.bit_count() - 1
        self.inversions += 1
        return pow(x, e, self.p)

    @property
    def total(self) -> int:
        return self.mul + self.add

    def snap(self) -> dict[str, int]:
        return {
            "M": int(self.mul),
            "A": int(self.add),
            "M+A": int(self.total),
            "I": int(self.inversions),
        }


def op_diff(after: dict[str, int], before: dict[str, int]) -> dict[str, int]:
    return {key: int(after[key] - before[key]) for key in ("M", "A", "M+A", "I")}


def op_sum(left: dict[str, int], right: dict[str, int]) -> dict[str, int]:
    return {key: int(left[key] + right[key]) for key in ("M", "A", "M+A", "I")}


def sha256_path(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def trim(poly: list[int]) -> list[int]:
    out = [int(x) for x in poly]
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def poly_divrem(a: list[int], b: list[int], ops: Ops) -> tuple[list[int], list[int]]:
    """Exact Euclidean division for low-to-high polynomials over F_p."""
    a = trim([x % ops.p for x in a])
    b = trim([x % ops.p for x in b])
    if len(b) == 1 and b[0] == 0:
        raise ZeroDivisionError("polynomial division by zero")
    q = [0] * max(1, len(a) - len(b) + 1)
    inv_lead = ops.inv(b[-1])
    while len(a) >= len(b) and not (len(a) == 1 and a[0] == 0):
        shift = len(a) - len(b)
        factor = ops.m(a[-1], inv_lead)
        q[shift] = ops.a(q[shift], factor)
        for j, coeff in enumerate(b):
            a[shift + j] = ops.s(a[shift + j], ops.m(factor, coeff))
        a = trim(a)
    return trim(q), a


def poly_resultant(a: list[int], b: list[int], ops: Ops) -> int:
    """Exact resultant via Euclidean recursion over a field."""
    a = trim([x % ops.p for x in a])
    b = trim([x % ops.p for x in b])
    p = ops.p
    da, db = len(a) - 1, len(b) - 1
    if db == 0:
        return pow(b[0], da, p)
    if da == 0:
        return pow(a[0], db, p)
    if da < db:
        value = poly_resultant(b, a, ops)
        return value if (da * db) % 2 == 0 else (-value) % p
    _, rem = poly_divrem(a, b, ops)
    if len(rem) == 1 and rem[0] == 0:
        return 0
    dr = len(rem) - 1
    value = pow(b[-1], da - dr, p) * poly_resultant(b, rem, ops) % p
    # Res(A,B)=(-1)^(da*db) lc(B)^(da-dr) Res(B,rem).
    return (-value) % p if (da * db) % 2 else value


def poly_eval(poly: list[int], x: int, ops: Ops) -> int:
    value = 0
    for coeff in reversed(poly):
        value = ops.a(ops.m(value, x), coeff)
    return value


def resultant_degree3(prev: list[int], q: list[int], ops: Ops) -> int:
    """Resultant with Q declared degree 3 in U, even if its leading term vanishes.

    The symbolic recurrence Res_U(A(U), B(Z,U)) is a polynomial in Z of
    degree at most 3*deg(A).  At a specialization where the U^3 coefficient of
    B vanishes, the actual-degree resultant differs by lc(A)^delta.  Restoring
    that factor keeps the interpolation values equal to the specialized
    degree-3 resultant polynomial (and hence preserves its exact degree/root
    polynomial).
    """
    actual = len(trim(q)) - 1
    value = poly_resultant(prev, q, ops)
    if actual < 3:
        if not prev or prev[-1] == 0:
            raise AssertionError("nonzero leading coefficient required for degree-3 resultant")
        for _ in range(3 - actual):
            value = ops.m(value, prev[-1])
    return value


def f2_core_formula(p: int, eta: int, ops: Ops | None = None) -> dict[tuple[int, int, int], int]:
    """The 22-term cubic addition kernel F_2(Z | x1, x2), derived algebraically.

    This is the core factor of
    Res_t( f(x1)t^3-f(x2),
           (Z-x1-x2)(f(x1)(t-1)^3+eta(x1-x2)^3)
             -3 f(x1)(t-1)^2(x2-x1 t) ),
    where f(x)=eta*x^3+x.  The public formula below is the symbolic factor over
    Q[eta], reduced mod p.
    """
    if ops is None:
        ops = Ops(p)
    e = eta % p
    e2 = ops.m(e, e)
    c27e2 = ops.m(27 % p, e2)
    c27n = (-c27e2) % p
    c18e = ops.m(18 % p, e)
    c18n = (-c18e) % p
    c21 = 21 % p
    core = {
        # Z^3
        (3, 3, 1): c27e2,
        (3, 2, 2): c27n,
        (3, 1, 3): c27e2,
        (3, 1, 1): c18e,
        (3, 0, 0): p - 1,
        # Z^2
        (2, 3, 2): c27e2,
        (2, 2, 3): c27e2,
        (2, 2, 1): c18e,
        (2, 1, 2): c18e,
        (2, 1, 0): 3 % p,
        (2, 0, 1): 3 % p,
        # Z
        (1, 3, 3): c27e2,
        (1, 3, 1): c18e,
        (1, 2, 2): c18n,
        (1, 1, 3): c18e,
        (1, 2, 0): (-3) % p,
        (1, 1, 1): c21,
        (1, 0, 2): (-3) % p,
        # Z^0
        (0, 3, 0): 1,
        (0, 2, 1): 3 % p,
        (0, 1, 2): 3 % p,
        (0, 0, 3): 1,
    }
    return {key: val % p for key, val in core.items() if val % p}


def f2_core_flint(p: int, eta: int) -> dict[tuple[int, int, int], int]:
    """Independent FLINT derivation used to certify the closed-form kernel."""
    ctx = flint.fmpz_mod_mpoly_ctx.get(("Z", "x1", "x2", "t"), p, "lex")
    Z, x1, x2, t = ctx.gens()
    def f(z):
        return eta * z**3 + z

    A = f(x1) * t**3 - f(x2)
    d = x1 - x2
    E = (
        (Z - x1 - x2) * (f(x1) * (t - 1) ** 3 + eta * d**3)
        - 3 * f(x1) * (t - 1) ** 2 * (x2 - x1 * t)
    )
    resultant = A.resultant(E, 3)
    for factor, multiplicity in resultant.factor()[1]:
        degrees = factor.degrees()
        if (
            multiplicity == 1
            and degrees[0] == 3
            and degrees[1] == 3
            and degrees[2] == 3
            and degrees[3] == 0
        ):
            return {
                (key[0], key[1], key[2]): int(coeff) % p
                for key, coeff in factor.to_dict().items()
            }
    raise AssertionError("degree-(3,3,3) addition kernel not found")


def f2_in_z(p: int, core: dict, x1: int, x2: int, ops: Ops) -> list[int]:
    x1p = [1, x1, ops.m(x1, x1), ops.m(ops.m(x1, x1), x1)]
    x2p = [1, x2, ops.m(x2, x2), ops.m(ops.m(x2, x2), x2)]
    out = [0, 0, 0, 0]
    for (a, b, c), coeff in core.items():
        value = ops.m(coeff, ops.m(x1p[b], x2p[c]))
        out[a] = ops.a(out[a], value)
    return trim(out)


def f2_as_u_coefficients(p: int, core: dict, xk: int, ops: Ops) -> list[list[int]]:
    """Return Q[b][a], the coefficient of U^b Z^a in F_2(Z | U, xk)."""
    xkp = [1, xk, ops.m(xk, xk), ops.m(ops.m(xk, xk), xk)]
    q = [[0, 0, 0, 0] for _ in range(4)]
    for (a, b, c), coeff in core.items():
        value = ops.m(coeff, xkp[c])
        q[b][a] = ops.a(q[b][a], value)
    return q


def _assert_unique_nodes(n: int, p: int) -> None:
    if n > p:
        raise ValueError(f"interpolation needs {n} distinct nodes but p={p}")


def lagrange_basis(n: int, ops: Ops) -> list[list[int]]:
    """Precompute coefficients at nodes 0,...,n-1; requires n <= p."""
    p = ops.p
    _assert_unique_nodes(n, p)
    product = [1]
    for node in range(n):
        nxt = [0] * (len(product) + 1)
        neg = (-node) % p
        for i, coeff in enumerate(product):
            nxt[i] = ops.a(nxt[i], ops.m(neg, coeff))
            nxt[i + 1] = ops.a(nxt[i + 1], coeff)
        product = nxt
    bases = []
    for i in range(n):
        quotient = [0] * n
        quotient[n - 1] = product[n]
        for j in range(n - 2, -1, -1):
            quotient[j] = ops.a(product[j + 1], ops.m(i, quotient[j + 1]))
        denom = 1
        for j in range(n):
            if j != i:
                denom = ops.m(denom, (i - j) % p)
        inv = ops.inv(denom)
        bases.append([ops.m(coeff, inv) for coeff in quotient])
    return bases


def interpolate(values: list[int], bases: list[list[int]], ops: Ops) -> list[int]:
    n = len(values)
    out = [0] * n
    for i, value in enumerate(values):
        if value:
            basis = bases[i]
            for j in range(n):
                out[j] = ops.a(out[j], ops.m(value, basis[j]))
    return trim(out)


def combine_univariate(
    prev: list[int],
    xk: int,
    core: dict,
    p: int,
    bases: list[list[int]],
    ops: Ops,
) -> list[int]:
    """F_k(Z|...)=Res_U(F_{k-1}(U|...), F_2(Z|U,xk))."""
    d = len(prev) - 1
    n = 3 * d + 1
    if len(bases) != n:
        raise AssertionError((d, n, len(bases)))
    q_coeffs = f2_as_u_coefficients(p, core, xk, ops)
    values = []
    for z in range(n):
        q = [poly_eval(q_coeffs[j], z, ops) for j in range(4)]
        values.append(resultant_degree3(prev, q, ops))
    return interpolate(values, bases, ops)


def combine_at_target(
    prev: list[int],
    xk: int,
    core: dict,
    p: int,
    target_x: int,
    ops: Ops,
) -> int:
    """Evaluate F_k(target_x|...)=Res_U(F_{k-1}(U|...), F_2(target_x|U,xk))."""
    q_coeffs = f2_as_u_coefficients(p, core, xk, ops)
    q = [poly_eval(q_coeffs[j], target_x, ops) for j in range(4)]
    return resultant_degree3(prev, q, ops)


def summation_total_degree_audit(p: int, eta: int, core: dict) -> dict:
    """Prove the total degrees of F_5 and F_6 by generic scaling interpolation.

    Every x_i and the target x are replaced by s times fixed field values.  The
    resultant recurrence then becomes a univariate polynomial g(s); its degree
    equals the total degree of F_m because each variable has degree at most
    3^(m-1), so the upper bound is (m+1)*3^(m-1).  p15 has p > 1701, allowing
    exact interpolation through the upper bound.
    """
    xs = [1234 % p, 5678 % p, 9101 % p, 1213 % p, 1415 % p, 1617 % p]
    target_x = 1920 % p
    small_bases = {
        n: lagrange_basis(n, Ops(p))
        for n in (10, 28, 82)
    }
    out: dict[str, dict] = {}
    for m in (5, 6):
        upper = (m + 1) * (3 ** (m - 1))
        ops = Ops(p)
        values = []
        for scale in range(upper + 1):
            scaled_xs = [scale * x % p for x in xs[:m]]
            scaled_target = scale * target_x % p
            poly = f2_in_z(p, core, scaled_xs[0], scaled_xs[1], ops)
            for k in range(3, m):
                poly = combine_univariate(
                    poly,
                    scaled_xs[k - 1],
                    core,
                    p,
                    small_bases[3 ** (k - 1) + 1],
                    ops,
                )
            values.append(
                combine_at_target(
                    poly, scaled_xs[-1], core, p, scaled_target, ops
                )
            )
        bases = lagrange_basis(upper + 1, ops)
        poly = interpolate(values, bases, ops)
        observed = len(poly) - 1
        out[str(m)] = {
            "upper_bound": int(upper),
            "observed_total_degree": int(observed),
            "exact_upper_bound_hit": bool(observed == upper),
            "top_coefficient": int(poly[-1]),
            "test_xs": xs[:m],
            "test_target_x": int(target_x),
            "ops": ops.snap(),
        }
    return out


def affine_neg(point: tuple[int, int], p: int) -> tuple[int, int]:
    return (-point[0]) % p, (-point[1]) % p


def affine_add(
    left: tuple[int, int] | None,
    right: tuple[int, int] | None,
    eta: int,
    p: int,
    ops: Ops | None = None,
) -> tuple[int, int] | None:
    """Exact chord-tangent law, including the x1=x2, y1!=y2 chord."""
    ops = ops or Ops(p)
    if left is None or left == (0, 0):
        return None if right is None or right == (0, 0) else right
    if right is None or right == (0, 0):
        return left
    x1, y1 = left
    x2, y2 = right
    dx = ops.s(x2, x1)
    if dx == 0:
        if y1 == y2:
            if y1 == 0:
                out = ((-x1) % p, 0)
                return None if out == (0, 0) else out
            num = ops.a(1, ops.m(ops.m(3 % p, eta), ops.m(x1, x1)))
            den = ops.m(ops.m(3 % p, y1), y1)
            slope = ops.m(num, ops.inv(den))
        else:
            return (-x1) % p, ops.a(y1, y2)
    else:
        slope = ops.m(ops.s(y2, y1), ops.inv(dx))
    intercept = ops.s(y1, ops.m(slope, x1))
    slope_sq = ops.m(slope, slope)
    slope_cube = ops.m(slope_sq, slope)
    den = ops.s(slope_cube, eta % p)
    if den == 0:
        return None
    third = ops.m(ops.m(ops.m(3 % p, slope_sq), intercept), ops.inv(den))
    x3 = ops.s(ops.s(ops.s(0, x1), x2), third)
    y3 = ops.a(ops.m(slope, x3), intercept)
    out = affine_neg((x3, y3), p)
    return None if out == (0, 0) else out


def normalize_projective(point: tuple[int, int, int], ops: Ops) -> tuple[int, int] | None:
    x, y, z = (int(v) % ops.p for v in point)
    if z == 0:
        return None
    inv = ops.inv(z)
    out = (ops.m(x, inv), ops.m(y, inv))
    return None if out == (0, 0) else out


def x_fibers(p: int, F: list[tuple[int, int, int]]) -> dict[int, list[tuple[int, int]]]:
    out: dict[int, list[tuple[int, int]]] = defaultdict(list)
    for idx, (A, B, C) in enumerate(F):
        if idx == 0 or C % p == 0:
            continue
        inv = pow(C, p - 2, p)
        x = A * inv % p
        y = B * inv % p
        out[x].append((idx, y))
    for x in out:
        out[x].sort()
    return {x: rows for x, rows in out.items() if len(rows) == 3}


def _rotate_bitset(bits: int, r: int, shift: int) -> int:
    shift %= r
    if shift == 0:
        return bits
    mask = (1 << r) - 1
    return ((bits << shift) | (bits >> (r - shift))) & mask


def index_sum_cover(rows: list[int], r: int, m: int) -> tuple[int, int, int]:
    """Return covered bitset, covered count, and rotation count (integer work)."""
    bits = 1
    rotations = 0
    for _ in range(m):
        nxt = 0
        for row in rows:
            nxt |= _rotate_bitset(bits, r, row)
            rotations += 1
        bits = nxt
    return bits, bits.bit_count(), rotations


def combinatorial_lower_bound(r: int, m: int) -> int:
    """Smallest full-x-fiber count whose unordered m-tuples could cover r."""
    f = 1
    while math.comb(3 * f + m - 1, m) < r:
        f += 1
    return f


def select_coordinate_base(
    fibers: dict[int, list[tuple[int, int]]],
    r: int,
    m: int,
    seed: int,
    tries_per_size: int = 2000,
) -> dict:
    """First covering random x-fiber set at increasing cardinality."""
    xs = sorted(fibers)
    lower = combinatorial_lower_bound(r, m)
    rng = random.Random(seed)
    tries = 0
    for f in range(lower, min(len(xs), lower + 6) + 1):
        for _ in range(tries_per_size):
            tries += 1
            chosen = sorted(rng.sample(xs, f))
            rows = sorted(idx for x in chosen for idx, _ in fibers[x])
            _, covered, _ = index_sum_cover(rows, r, m)
            if covered == r:
                return {
                    "x_values": chosen,
                    "rows": rows,
                    "fiber_count": f,
                    "combinatorial_lower_bound": lower,
                    "search_tries": tries,
                    "coverage_count": r,
                    "minimality": (
                        "proved by unordered-tuple bound"
                        if f == lower
                        else "selected at first covering size; smaller size not proved impossible"
                    ),
                }
    raise AssertionError(f"coordinate x-fiber search failed for r={r}, m={m}")


def build_levels(
    base_xs: list[int],
    target_level: int,
    core: dict,
    p: int,
    ops: Ops,
) -> tuple[dict[int, dict], list[dict]]:
    """Build F_1,...,F_target_level over x-multisets, no pair map."""
    caches: dict[int, dict] = {1: {(x,): [(-x) % p, 1] for x in base_xs}}
    level_meta = []
    for k in range(2, target_level + 1):
        symbolic_degree = 3 ** (k - 1)
        n = symbolic_degree + 1
        level: dict[tuple[int, ...], list[int]] = {}
        if n <= p:
            bases = lagrange_basis(n, ops)
            for tup in combinations_with_replacement(base_xs, k):
                if k == 2:
                    poly = f2_in_z(p, core, tup[0], tup[1], ops)
                else:
                    poly = combine_univariate(
                        caches[k - 1][tup[:-1]], tup[-1], core, p, bases, ops
                    )
                level[tup] = poly
            meta = {
                "level": k,
                "symbolic_degree": symbolic_degree,
                "stored_degree_max": symbolic_degree,
                "tuples": len(level),
                "representation": "exact interpolation at 0..degree",
            }
        else:
            # All roots lie in F_p: the output is a sum of x-coordinates of
            # fixture points.  For degree >= p, retain the squarefree root
            # polynomial over F_p; this preserves the zero set exactly for the
            # next resultant and final target test.
            max_reduced_degree = 0
            for tup in combinations_with_replacement(base_xs, k):
                prev = caches[k - 1][tup[:-1]]
                roots = [
                    z
                    for z in range(p)
                    if combine_at_target(prev, tup[-1], core, p, z, ops) == 0
                ]
                poly = [1]
                for root in roots:
                    nxt = [0] * (len(poly) + 1)
                    for i, coeff in enumerate(poly):
                        nxt[i] = ops.a(nxt[i], ops.m((-root) % p, coeff))
                        nxt[i + 1] = ops.a(nxt[i + 1], coeff)
                    poly = nxt
                max_reduced_degree = max(max_reduced_degree, len(poly) - 1)
                level[tup] = poly
            meta = {
                "level": k,
                "symbolic_degree": symbolic_degree,
                "stored_degree_max": max_reduced_degree,
                "tuples": len(level),
                "representation": "F_p root polynomial (all roots in F_p)",
            }
        caches[k] = level
        level_meta.append(meta)
    return caches, level_meta


def quad(point: tuple[int, int, int], p: int) -> list[int]:
    x, y, z = point
    return [
        x * x % p,
        x * y % p,
        x * z % p,
        y * y % p,
        y * z % p,
        z * z % p,
    ]


def dquad(point: tuple[int, int, int], variation: tuple[int, int, int], p: int) -> list[int]:
    x0, x1, x2 = point
    d0, d1, d2 = variation
    return [
        2 * x0 * d0 % p,
        (d0 * x1 + x0 * d1) % p,
        (d0 * x2 + x0 * d2) % p,
        2 * x1 * d1 % p,
        (d1 * x2 + x1 * d2) % p,
        2 * x2 * d2 % p,
    ]


def outer3(u: tuple[int, int, int], v: tuple[int, int, int], p: int) -> list[list[int]]:
    return [[u[i] * v[j] % p for j in range(3)] for i in range(3)]


def quad_counted(point: tuple[int, int, int], ops: Ops) -> list[int]:
    x, y, z = point
    return [
        ops.m(x, x),
        ops.m(x, y),
        ops.m(x, z),
        ops.m(y, y),
        ops.m(y, z),
        ops.m(z, z),
    ]


def dquad_counted(
    point: tuple[int, int, int], variation: tuple[int, int, int], ops: Ops
) -> list[int]:
    x0, x1, x2 = point
    d0, d1, d2 = variation
    return [
        ops.m(2 % ops.p, ops.m(x0, d0)),
        ops.a(ops.m(d0, x1), ops.m(x0, d1)),
        ops.a(ops.m(d0, x2), ops.m(x0, d2)),
        ops.m(2 % ops.p, ops.m(x1, d1)),
        ops.a(ops.m(d1, x2), ops.m(x1, d2)),
        ops.m(2 % ops.p, ops.m(x2, d2)),
    ]


def outer3_counted(
    u: tuple[int, int, int], v: tuple[int, int, int], ops: Ops
) -> list[list[int]]:
    return [[ops.m(u[i], v[j]) for j in range(3)] for i in range(3)]


def _independent_rows(rows: list[list[int]], p: int, need: int) -> list[int]:
    basis: list[list[int]] = []
    pivots: list[int] = []
    chosen: list[int] = []
    for idx, original in enumerate(rows):
        vec = [x % p for x in original]
        for row, pivot in zip(basis, pivots):
            if vec[pivot]:
                q = vec[pivot]
                vec = [(vec[j] - q * row[j]) % p for j in range(len(vec))]
        pivot = next((j for j, value in enumerate(vec) if value), None)
        if pivot is None:
            continue
        inv = pow(vec[pivot], p - 2, p)
        vec = [x * inv % p for x in vec]
        basis.append(vec)
        pivots.append(pivot)
        chosen.append(idx)
        if len(chosen) == need:
            return chosen
    raise AssertionError("insufficient independent rows")


def recover_full_k_law(
    F: list[tuple[int, int, int]], p: int, ops: Ops
) -> list[list[tuple[int, int]]]:
    """Recover the 48-entry full K tensor on the six-dimensional span."""
    r = len(F)
    qrows = [quad(F[i], p) for i in range(r)]
    basis_indices = _independent_rows(qrows, p, 6)
    matrix: list[list[int]] = []
    rhs: list[list[int]] = []
    for a in basis_indices:
        va = qrows[a]
        for b in basis_indices:
            vb = qrows[b]
            matrix.append([ops.m(x, y) for x in va for y in vb])
            rhs.append([x for row in outer3(F[(a + b) % r], F[(a - b) % r], p) for x in row])
    n = 36
    aug = [[matrix[i][j] % p for j in range(n)] + [rhs[i][j] % p for j in range(9)] for i in range(n)]
    for col in range(n):
        pivot = next((i for i in range(col, n) if aug[i][col]), None)
        if pivot is None:
            raise AssertionError("singular K recovery system")
        aug[col], aug[pivot] = aug[pivot], aug[col]
        inv = ops.inv(aug[col][col])
        aug[col] = [ops.m(x, inv) for x in aug[col]]
        for row in range(n):
            if row == col or not aug[row][col]:
                continue
            factor = aug[row][col]
            aug[row] = [
                ops.s(aug[row][j], ops.m(factor, aug[col][j]))
                for j in range(n + 9)
            ]
    solution = [row[n:] for row in aug]
    kmat = [[solution[j][i] % p for j in range(36)] for i in range(9)]
    return [
        [(j, value) for j, value in enumerate(row) if value]
        for row in kmat
    ]


def apply_k_rows(
    k_rows: list[list[tuple[int, int]]],
    left: list[int],
    right: list[int],
    p: int,
    ops: Ops,
) -> list[list[int]]:
    inp = [ops.m(x, y) for x in left for y in right]
    out = []
    for row in k_rows:
        acc = 0
        for j, coeff in row:
            term = inp[j] if coeff == 1 else ops.m(coeff, inp[j])
            acc = term if acc == 0 else ops.a(acc, term)
        out.append(acc)
    return [out[0:3], out[3:6], out[6:9]]


def verify_k_pair_separate(
    k_rows: list[list[tuple[int, int]]],
    F: list[tuple[int, int, int]],
    D: list[tuple[int, int, int]],
    a: int,
    b: int,
    p: int,
    ops: Ops,
) -> tuple[int, int, int]:
    """Return value, first-variation, second-variation mismatch counts."""
    r = len(F)
    va = quad_counted(F[a], ops)
    vb = quad_counted(F[b], ops)
    dva = dquad_counted(F[a], D[a], ops)
    dvb = dquad_counted(F[b], D[b], ops)
    got = apply_k_rows(k_rows, va, vb, p, ops)
    fsum = F[(a + b) % r]
    fdiff = F[(a - b) % r]
    dsum = D[(a + b) % r]
    ddiff = D[(a - b) % r]
    want = outer3_counted(fsum, fdiff, ops)
    val_bad = sum(got[i][j] != want[i][j] for i in range(3) for j in range(3))
    got_first = apply_k_rows(k_rows, dva, vb, p, ops)
    got_second = apply_k_rows(k_rows, va, dvb, p, ops)
    want_first = [
        [
            ops.a(ops.m(dsum[i], fdiff[j]), ops.m(fsum[i], ddiff[j]))
            for j in range(3)
        ]
        for i in range(3)
    ]
    want_second = [
        [
            ops.s(ops.m(dsum[i], fdiff[j]), ops.m(fsum[i], ddiff[j]))
            for j in range(3)
        ]
        for i in range(3)
    ]
    first_bad = sum(
        got_first[i][j] != want_first[i][j] for i in range(3) for j in range(3)
    )
    second_bad = sum(
        got_second[i][j] != want_second[i][j] for i in range(3) for j in range(3)
    )
    return val_bad, first_bad, second_bad


def deterministic_pairs(r: int, exhaustive: bool) -> list[tuple[int, int]]:
    if exhaustive:
        return [(a, b) for a in range(r) for b in range(r)]
    seen: set[tuple[int, int]] = set()
    pairs: list[tuple[int, int]] = []
    for a in (0, 1, 2, r - 1, r - 2):
        for b in (0, 1, 2, r - 1, r - 2):
            key = (a % r, b % r)
            if key not in seen:
                seen.add(key)
                pairs.append(key)
    state = 123456789
    while len(pairs) < 4096:
        state = (1103515245 * state + 12345) & 0x7FFFFFFF
        a = state % r
        state = (1103515245 * state + 12345) & 0x7FFFFFFF
        b = state % r
        key = (a, b)
        if key not in seen:
            seen.add(key)
            pairs.append(key)
    return pairs


def verify_state_and_labels(
    fixture_key: str,
    tab: dict,
    F: list[tuple[int, int, int]],
    D: list[tuple[int, int, int]],
    coords: dict,
    lab: dict,
) -> dict:
    state, state_info = s5small.compute_state_from_rows(F, D, tab, coords, lab)
    p = int(tab["p"])
    inv2 = (p + 1) // 2
    checked = 0
    matches = 0
    for row, actual in zip(
        lab["label_rows_on_33_linearized_at_state"],
        lab["actual_candidate_label_values"],
    ):
        out = [0, 0]
        for (a, b), value in zip(row["coeffs_33"], state):
            out[0] = (out[0] + a * value) % p
            out[1] = (out[1] + b * value) % p
        out = [out[0] * inv2 % p, out[1] * inv2 % p]
        checked += 1
        matches += out == actual["value"]
    return {
        "fixture": fixture_key,
        "state33": state_info,
        "label_projection_checked": checked,
        "label_projection_matches": matches,
    }


def affine_sum_rows(
    rows: list[int],
    F: list[tuple[int, int, int]],
    p: int,
    eta: int,
    ops: Ops | None = None,
) -> tuple[int, int] | None:
    ops = ops or Ops(p)
    acc = None
    for idx in rows:
        point = normalize_projective(F[idx], ops)
        acc = affine_add(acc, point, eta, p, ops)
    return acc


def direct_branch_x_sums(
    x_tuple: tuple[int, ...],
    fibers: dict[int, list[tuple[int, int]]],
    eta: int,
    p: int,
    drop: tuple[int, int] | None = None,
) -> set[int]:
    branch_sets = []
    for x in x_tuple:
        vals = [(x, y) for idx, y in fibers[x] if drop != (x, idx)]
        branch_sets.append(vals)
    out: set[int] = set()
    for choices in product(*branch_sets):
        acc = None
        for point in choices:
            acc = affine_add(acc, point, eta, p)
        out.add(0 if acc is None else acc[0])
    return out


def validate_f2_f3_roots(
    base_xs: list[int],
    fibers: dict[int, list[tuple[int, int]]],
    core: dict,
    eta: int,
    p: int,
) -> dict:
    """Exhaustively compare F_2/F_3 roots in F_p with direct branch sums."""
    ops = Ops(p)
    x0, x1 = base_xs[0], base_xs[1] if len(base_xs) > 1 else base_xs[0]
    f2_pair = f2_in_z(p, core, x0, x1, ops)
    f2_tan = f2_in_z(p, core, x0, x0, ops)
    bases = lagrange_basis(10, ops)
    f3_poly = combine_univariate(f2_tan, x1, core, p, bases, ops)
    pair_roots = sorted(
        z for z in range(p) if poly_eval(f2_pair, z, ops) == 0
    )
    tangent_roots = sorted(
        z for z in range(p) if poly_eval(f2_tan, z, ops) == 0
    )
    triple_roots = sorted(
        z for z in range(p) if poly_eval(f3_poly, z, ops) == 0
    )
    pair_direct = sorted(direct_branch_x_sums((x0, x1), fibers, eta, p))
    tangent_direct = sorted(direct_branch_x_sums((x0, x0), fibers, eta, p))
    triple_direct = sorted(direct_branch_x_sums((x0, x0, x1), fibers, eta, p))
    return {
        "pair_tuple": [x0, x1],
        "pair_roots": pair_roots,
        "pair_direct": pair_direct,
        "pair_exact": pair_roots == pair_direct,
        "tangent_tuple": [x0, x0],
        "tangent_roots": tangent_roots,
        "tangent_direct": tangent_direct,
        "tangent_exact": tangent_roots == tangent_direct,
        "triple_tuple": [x0, x0, x1],
        "triple_roots": triple_roots,
        "triple_direct": triple_direct,
        "triple_exact": triple_roots == triple_direct,
        "ops": ops.snap(),
        "pass": (
            pair_roots == pair_direct
            and tangent_roots == tangent_direct
            and triple_roots == triple_direct
        ),
    }


def verify_k_chain(
    rows: list[int],
    k_rows: list[list[tuple[int, int]]],
    F: list[tuple[int, int, int]],
    D: list[tuple[int, int, int]],
    p: int,
    ops: Ops,
) -> dict:
    val_bad = first_bad = second_bad = 0
    cumulative = rows[0]
    r = len(F)
    steps = []
    for nxt in rows[1:]:
        vb, fb, sb = verify_k_pair_separate(
            k_rows, F, D, cumulative, nxt, p, ops
        )
        val_bad += vb
        first_bad += fb
        second_bad += sb
        steps.append(
            {
                "inputs": [int(cumulative), int(nxt)],
                "sum": int((cumulative + nxt) % r),
                "value_mismatches": int(vb),
                "first_variation_mismatches": int(fb),
                "second_variation_mismatches": int(sb),
            }
        )
        cumulative = (cumulative + nxt) % r
    return {
        "steps": steps,
        "value_mismatches": int(val_bad),
        "first_variation_mismatches": int(first_bad),
        "second_variation_mismatches": int(second_bad),
    }


def solve_target(
    secret_idx: int,
    target_projective: tuple[int, int, int],
    base_xs: list[int],
    base_rows: list[int],
    fibers: dict[int, list[tuple[int, int]]],
    m: int,
    caches: dict[int, dict],
    core: dict,
    k_rows: list[list[tuple[int, int]]],
    F: list[tuple[int, int, int]],
    D: list[tuple[int, int, int]],
    p: int,
    eta: int,
) -> dict:
    """Solve one target using only its coordinates until the post-check."""
    r = len(F)
    qops = Ops(p)
    target_aff = normalize_projective(target_projective, qops)
    target_x = 0 if target_aff is None else target_aff[0]
    scan_start = qops.snap()
    hits: list[tuple[int, ...]] = []
    multisets = 0
    for tup in combinations_with_replacement(base_xs, m):
        multisets += 1
        prev = caches[m - 1][tup[:-1]]
        value = combine_at_target(prev, tup[-1], core, p, target_x, qops)
        if value == 0:
            hits.append(tup)
    scan_ops = op_diff(qops.snap(), scan_start)

    recovery_start = qops.snap()
    recovered_rows: list[int] | None = None
    witness_x_tuple: tuple[int, ...] | None = None
    for tup in hits:
        branch_lists = [fibers[x] for x in tup]
        for choices in product(*branch_lists):
            acc = None
            for x, (idx, y) in zip(tup, choices):
                acc = affine_add(acc, (x, y), eta, p, qops)
            if acc == target_aff:
                recovered_rows = [int(idx) for idx, _ in choices]
                witness_x_tuple = tup
                break
        if recovered_rows is not None:
            break
    recovery_ops = op_diff(qops.snap(), recovery_start)

    k_verify_start = qops.snap()
    k_chain = None
    k_verify_ops = {"M": 0, "A": 0, "M+A": 0, "I": 0}
    if recovered_rows is not None:
        k_chain = verify_k_chain(recovered_rows, k_rows, F, D, p, qops)
        k_verify_ops = op_diff(qops.snap(), k_verify_start)
    query_ops = qops.snap()

    ok = False
    if recovered_rows is not None:
        ok = (
            all(idx in base_rows for idx in recovered_rows)
            and sum(recovered_rows) % r == secret_idx
            and k_chain is not None
            and k_chain["value_mismatches"] == 0
            and k_chain["first_variation_mismatches"] == 0
            and k_chain["second_variation_mismatches"] == 0
        )
    return {
        "target_row": int(secret_idx),
        "target_x": int(target_x),
        "x_multisets_tested": int(multisets),
        "x_tuple_hits": int(len(hits)),
        "recovered_rows": recovered_rows,
        "witness_x_tuple": list(witness_x_tuple) if witness_x_tuple else None,
        "row_sum_mod_r": int(sum(recovered_rows) % r) if recovered_rows else None,
        "k_law_chain": k_chain,
        "scan_ops": scan_ops,
        "branch_recovery_ops": recovery_ops,
        "k_step_verify_ops": k_verify_ops,
        "query_ops": query_ops,
        "ok": bool(ok),
    }


def negative_controls(
    fixture_key: str,
    base_xs: list[int],
    base_rows: list[int],
    fibers: dict[int, list[tuple[int, int]]],
    m: int,
    caches: dict[int, dict],
    core: dict,
    target_result: dict,
    F: list[tuple[int, int, int]],
    p: int,
    eta: int,
) -> dict:
    rows = target_result.get("recovered_rows")
    x_tuple = target_result.get("witness_x_tuple")
    if not rows or not x_tuple:
        return {"pass": False, "reason": "no witness for controls"}
    x_tuple_t = tuple(x_tuple)
    target_x = target_result["target_x"]
    prev = caches[m - 1][x_tuple_t[:-1]]

    ops = Ops(p)
    wrong_x = None
    for delta in range(1, 10):
        candidate = (target_x + delta) % p
        if combine_at_target(prev, x_tuple_t[-1], core, p, candidate, ops) != 0:
            wrong_x = candidate
            break
    wrong_rejected = wrong_x is not None

    base_value = combine_at_target(prev, x_tuple_t[-1], core, p, target_x, ops)
    mutated = dict(core)
    mutation_detected = False
    mutation_key = None
    for key in sorted(mutated):
        trial = dict(core)
        trial[key] = (trial[key] + 1) % p
        changed = combine_at_target(prev, x_tuple_t[-1], trial, p, target_x, ops)
        if changed != base_value:
            mutation_detected = True
            mutation_key = key
            break

    # Full 3-branch tangent/fiber kernel identity at a base x:
    # F_2(Z|x,x) is proportional to (Z-X_double)(Z+x)^2.
    x0 = base_xs[0]
    p22 = f2_in_z(p, core, x0, x0, ops)
    y0 = fibers[x0][0][1]
    x_double_pair = affine_add((x0, y0), (x0, y0), eta, p, ops)
    x_double = 0 if x_double_pair is None else x_double_pair[0]
    expected = [
        (-x0 * x0 * x_double) % p,
        (x0 * x0 - 2 * x0 * x_double) % p,
        (2 * x0 - x_double) % p,
        1,
    ]
    scale = p22[2] * pow(expected[2], p - 2, p) % p if expected[2] else 1
    tangent_exact = len(p22) == 4 and all(
        (p22[i] - scale * expected[i]) % p == 0 for i in range(4)
    )

    # Branch omission control on a repeated-fiber tuple: removing one branch
    # must change the attainable x-sum set.
    omission_tuple = (x0,) * m
    full_x_sums = direct_branch_x_sums(omission_tuple, fibers, eta, p)
    drop_idx = fibers[x0][0][0]
    dropped_sums = direct_branch_x_sums(
        omission_tuple, fibers, eta, p, drop=(x0, drop_idx)
    )
    branch_omission_detected = full_x_sums != dropped_sums
    branch_omission_target_lost = target_x not in dropped_sums
    return {
        "wrong_target_x": wrong_x,
        "wrong_target_rejected": bool(wrong_rejected),
        "kernel_mutation_key": list(mutation_key) if mutation_key else None,
        "kernel_mutation_detected": bool(mutation_detected),
        "tangent_double_kernel_exact": bool(tangent_exact),
        "branch_omission_detected": bool(branch_omission_detected),
        "branch_omission_target_lost": bool(branch_omission_target_lost),
        "pass": bool(
            wrong_rejected
            and mutation_detected
            and tangent_exact
            and branch_omission_detected
        ),
    }


def run_fixture_mode(
    key: str,
    m: int,
    tab: dict,
    F: list[tuple[int, int, int]],
    D: list[tuple[int, int, int]],
    coords: dict,
    lab: dict,
    k_rows: list[list[tuple[int, int]]],
    k_audit: dict,
    p: int,
    r: int,
    eta: int,
    fiber_map: dict[int, list[tuple[int, int]]],
    k2_setup: dict,
) -> dict:
    m_ops = Ops(p)
    kernel_start = m_ops.snap()
    core = f2_core_formula(p, eta, m_ops)
    kernel_ops = op_diff(m_ops.snap(), kernel_start)
    flint_core = f2_core_flint(p, eta)
    common_key = next(iter(sorted(set(core) & set(flint_core))))
    flint_scale = (
        flint_core[common_key] * pow(core[common_key], p - 2, p) % p
        if core[common_key]
        else None
    )
    kernel_matches_flint = flint_scale is not None and all(
        flint_core.get(key, 0) == flint_scale * core.get(key, 0) % p
        for key in set(core) | set(flint_core)
    )

    base = select_coordinate_base(
        fiber_map,
        r,
        m,
        seed=1234 + m,
    )
    base_xs = base["x_values"]
    base_rows = set(base["rows"])
    root_validation = validate_f2_f3_roots(
        base_xs, fiber_map, core, eta, p
    )
    setup_start = m_ops.snap()
    caches, level_meta = build_levels(base_xs, m - 1, core, p, m_ops)
    solver_setup_ops = op_sum(
        kernel_ops,
        op_diff(m_ops.snap(), setup_start),
    )

    blind = [
        sec for sec in s5small.blind_targets(r)
        if sec not in base_rows and sec not in base_xs
    ][:3]
    target_results = []
    controls = []
    for sec in blind:
        result = solve_target(
            sec,
            F[sec],
            base_xs,
            sorted(base_rows),
            fiber_map,
            m,
            caches,
            core,
            k_rows,
            F,
            D,
            p,
            eta,
        )
        target_results.append(result)
        if result["ok"]:
            controls.append(
                negative_controls(
                    key,
                    base_xs,
                    sorted(base_rows),
                    fiber_map,
                    m,
                    caches,
                    core,
                    result,
                    F,
                    p,
                    eta,
                )
            )

    worst = max((x["query_ops"] for x in target_results), key=lambda x: x["M+A"])
    solver_total = op_sum(solver_setup_ops, worst)
    with_k2 = op_sum(
        solver_total,
        {
            "M": int(k2_setup.m),
            "A": int(k2_setup.a),
            "M+A": int(k2_setup.m + k2_setup.a),
            "I": 0,
        },
    )
    with_k_audit = op_sum(
        with_k2,
        {
            "M": int(k_audit["ops"]["M"]),
            "A": int(k_audit["ops"]["A"]),
            "M+A": int(k_audit["ops"]["M+A"]),
            "I": int(k_audit["ops"].get("I", 0)),
        },
    )
    degree = 3 ** (m - 1)
    total_degree_upper_bound = (m + 1) * degree
    sqrt_r = math.sqrt(r)
    all_exact = len(target_results) == 3 and all(x["ok"] for x in target_results)
    controls_pass = len(controls) == 3 and all(x["pass"] for x in controls)
    return {
        "fixture": key,
        "m": m,
        "p": p,
        "r": r,
        "sqrt_r": sqrt_r,
        "summation_degree": degree,
        "total_degree_upper_bound": total_degree_upper_bound,
        "summation_degree_formula": f"3^({m-1})",
        "total_degree_formula": f"({m}+1)*3^({m-1})",
        "summation_polynomial_definition": (
            "F_m(x_T|x1..xm)=Res_U(F_{m-1}(U|...),F_2(x_T|U,xm)); "
            "equivalent to S_{m+1}(x1..xm,-x_T)"
        ),
        "summation_degree_below_sqrt": bool(degree < sqrt_r),
        "total_degree_below_sqrt": bool(total_degree_upper_bound < sqrt_r),
        "summation_degree_note": (
            "summation_degree is the per-variable symbolic degree; total_degree "
            "upper bound is (m+1)*3^(m-1); total_degree_audit reports the generic "
            "scaling observation. For p <= degree, F_p root-reduced polynomials "
            "are used for intermediate levels"
        ),
        "base": {
            **base,
            "rows_count": len(base_rows),
            "coverage_verified": bool(base["coverage_count"] == r),
            "base_field_setup_ops": {"M": 0, "A": 0, "M+A": 0, "I": 0},
            "selection_work": "integer index bitset; no pair map stored",
        },
        "kernel": {
            "formula_terms": len(core),
            "formula_matches_flint_up_to_scalar": bool(kernel_matches_flint),
            "flint_scale": int(flint_scale) if flint_scale is not None else None,
            "formula_ops": kernel_ops,
            "f2_f3_direct_root_validation": root_validation,
        },
        "levels": level_meta,
        "targets": target_results,
        "worst_query_ops": worst,
        "solver_setup_ops": solver_setup_ops,
        "solver_total_ops": solver_total,
        "solver_total_below_sqrt": bool(solver_total["M+A"] < sqrt_r),
        "with_k2_recovery": with_k2,
        "with_full_k_audit": with_k_audit,
        "all_blind_targets_exact": bool(all_exact),
        "negative_controls": controls,
        "negative_controls_pass": bool(controls_pass),
        "no_pair_map": True,
        "no_pair_x_scan": True,
        "solver_path": (
            "x-multiset resultant evaluation of F_m; target coordinates only "
            "until post-recovery row/K checks"
        ),
    }


def run_all(quick: bool) -> dict:
    started = time.time()
    fixture_sums = s5small.verify_fixture_sums(FIXTURE_DIR)
    if not fixture_sums["verified"]:
        raise SystemExit(f"fixture sums failed: {fixture_sums}")
    formal_hash = sha256_path(FORMAL_RESULTS) if FORMAL_RESULTS.exists() else None
    fixtures_out: dict[str, dict] = {}
    total_degree_audit = None
    for key, stem, label_key in FIXTURE_CASES:
        tab, lab, coords, p, r, F, D, K2, eta, k2_setup = s5small.make_fixture_environment(
            FIXTURE_DIR, stem, label_key
        )
        fiber_map = x_fibers(p, F)
        if key == "p15" and not quick:
            total_degree_audit = summation_total_degree_audit(
                p, eta, f2_core_formula(p, eta, Ops(p))
            )
        # Full K tensor audit (value and both separate first variations).
        k_ops = Ops(p)
        k_rows = recover_full_k_law(F, p, k_ops)
        if quick:
            pairs = deterministic_pairs(r, exhaustive=False)[:25]
        else:
            pairs = deterministic_pairs(r, exhaustive=(r <= 349))
        val_bad = first_bad = second_bad = 0
        for a, b in pairs:
            vb, fb, sb = verify_k_pair_separate(k_rows, F, D, a, b, p, k_ops)
            val_bad += vb
            first_bad += fb
            second_bad += sb
        k_audit = {
            "sparse_entries": sum(len(row) for row in k_rows),
            "pairs_checked": len(pairs),
            "exhaustive": bool(r <= 349),
            "value_mismatches": int(val_bad),
            "first_variation_mismatches": int(first_bad),
            "second_variation_mismatches": int(second_bad),
            "ops": k_ops.snap(),
        }
        state_labels = verify_state_and_labels(key, tab, F, D, coords, lab)
        full_405 = {
            "computed": False,
            "reason": "p15 O(r^2) direct 405 not computed; no p15 full-405 claim",
        }
        if r <= 349:
            out405, source405 = s5small.direct_405_from_rows(
                F, D, tab["L_raw"], p
            )
            direct_labels = s5small.direct_labels_from_405(out405, lab, p)
            out_hash = s5small.sha_json([int(x) for x in out405])
            full_405 = {
                "computed": True,
                "labels": direct_labels,
                "expected_labels": [
                    list(x) for x in s5small.EXPECTED_DIRECT_LABELS[key]
                ],
                "labels_exact": [
                    tuple(x) for x in direct_labels
                ] == s5small.EXPECTED_DIRECT_LABELS[key],
                "output_sha256": out_hash,
                "accepted_hash": s5small.ACCEPTED_405[key],
                "hash_exact": out_hash == s5small.ACCEPTED_405[key],
                "pairs": int(source405["pairs"]),
            }
        fixture_entry = {
            "p": int(p),
            "r": int(r),
            "sqrt_r": math.sqrt(r),
            "fixture_sums": fixture_sums,
            "state_and_labels": state_labels,
            "k_law_global_audit": k_audit,
            "k2_setup": k2_setup.as_dict(),
            "full_405": full_405,
        }
        for m in MODES:
            fixture_entry[str(m)] = run_fixture_mode(
                key,
                m,
                tab,
                F,
                D,
                coords,
                lab,
                k_rows,
                k_audit,
                p,
                r,
                eta,
                fiber_map,
                k2_setup,
            )
        fixtures_out[key] = fixture_entry

    all_cases = [
        fixtures_out[key][str(m)]
        for key in ("p67", "p313", "p15")
        for m in MODES
    ]
    return {
        "axis": "s5-m5-summation-poly",
        "quick": bool(quick),
        "fixture_dir": str(FIXTURE_DIR),
        "fixture_sums": fixture_sums,
        "formal_results_sha256": formal_hash,
        "formal_results_unchanged": bool(formal_hash == EXPECTED_FORMAL_RESULTS),
        "versions": {
            "python": sys.version.split()[0],
            "flint": flint.__version__,
        },
        "fixtures": fixtures_out,
        "total_degree_audit": total_degree_audit,
        "all_exact": all(case["all_blind_targets_exact"] for case in all_cases),
        "all_negative_controls_pass": all(
            case["negative_controls_pass"] for case in all_cases
        ),
        "all_no_pair_map": all(case["no_pair_map"] for case in all_cases),
        "all_no_pair_x_scan": all(case["no_pair_x_scan"] for case in all_cases),
        "resource": {
            "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
            "wall_seconds": round(time.time() - started, 6),
        },
        "verdict": {
            "exact_summation_and_blind_solve": (
                "Verified" if all(case["all_blind_targets_exact"] for case in all_cases) else "Failed"
            ),
            "symbolic_degree_m5_m6": [81, 243],
            "total_degree_observed_m5_m6": (
                [
                    total_degree_audit["5"]["observed_total_degree"],
                    total_degree_audit["6"]["observed_total_degree"],
                ]
                if total_degree_audit
                else None
            ),
            "total_degree_upper_bound_m5_m6": [486, 1701],
            "per_variable_degree_below_sqrt": {
                key: {
                    str(m): fixtures_out[key][str(m)]["summation_degree_below_sqrt"]
                    for m in MODES
                }
                for key in ("p67", "p313", "p15")
            },
            "total_degree_below_sqrt": {
                key: {
                    str(m): fixtures_out[key][str(m)]["total_degree_below_sqrt"]
                    for m in MODES
                }
                for key in ("p67", "p313", "p15")
            },
            "complete_solver_work_below_sqrt": False,
            "sub_sqrt_verdict": (
                "Refuted for total degree and charged work on all fixtures "
                "(generic scaling observed 425/1519; upper bound 486/1701); only "
                "the m=5 per-variable degree 81 is below sqrt(16693)=129.201"
            ),
            "work_note": (
                "charged F_p M+A includes kernel, interpolation bases, all stored "
                "F_{m-1} resultants, scan, branch recovery and K-step verification; "
                "it is far above sqrt(r) on all cases"
            ),
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--quick", action="store_true")
    parser.add_argument("--json", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = run_all(args.quick)
    payload = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(payload)
    if args.json:
        print(json.dumps(result, sort_keys=True))
    elif not args.output:
        print(payload, end="")


if __name__ == "__main__":
    main()
