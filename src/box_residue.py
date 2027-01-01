"""Exact BoxResidue primitives for formal.tex Sections 3--4.

All arithmetic is exact Python integer arithmetic.  The residue solver uses
univariate residue-class polynomial DP followed by sparse Gaussian elimination
over F_p.  `expand_box_sum` implements the l-step sign-shrinking identity of
Section 4 and checks it against brute-force box summation.
"""
from __future__ import annotations

from dataclasses import dataclass
from itertools import product
from math import isqrt
from typing import Iterable, Sequence


def _ceil_div(a: int, b: int) -> int:
    return -((-a) // b)


def ceil_cuberoot(n: int) -> int:
    """Smallest integer b with b**3 >= n (n >= 0)."""
    if n <= 0:
        return 0
    lo, hi = 0, 1
    while hi**3 < n:
        hi *= 2
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid**3 >= n:
            hi = mid
        else:
            lo = mid
    return hi


def residue_cutoff(d: int, b: int, mode: str = "standard") -> int:
    if d < 2 or d % 2 or b < 2:
        raise ValueError("require even d>=2 and b>=2")
    if mode == "standard":
        return (d * (4 * b * b) ** 2) // 24
    if mode == "tight":
        return (d * b**3) // 4
    raise ValueError("mode must be 'standard' or 'tight'")


def _coordinate_polys(b: int, H: int) -> list[dict[int, int]]:
    """P_r[j] = #{x == r mod b : x^2 = j <= H}."""
    lim = isqrt(H)
    out: list[dict[int, int]] = [dict() for _ in range(b)]
    for x in range(-lim, lim + 1):
        j = x * x
        if j <= H:
            r = x % b
            out[r][j] = out[r].get(j, 0) + 1
    return out


def _row_counts(d: int, b: int, H: int, p: int) -> dict[tuple[int, ...], dict[int, int]]:
    """Univariate-DP counts a_j(z) mod p for every residue tuple z."""
    coord = _coordinate_polys(b, H)
    states: dict[tuple[int, ...], dict[int, int]] = {(): {0: 1}}
    for _ in range(d):
        nxt: dict[tuple[int, ...], dict[int, int]] = {}
        for z, poly in states.items():
            for r in range(b):
                q = coord[r]
                out: dict[int, int] = {}
                for i, ai in poly.items():
                    for j, bj in q.items():
                        k = i + j
                        if k <= H:
                            out[k] = (out.get(k, 0) + ai * bj) % p
                nxt[z + (r,)] = {k: v for k, v in out.items() if v}
        states = nxt
    return states


@dataclass(frozen=True)
class ResidueWeights:
    d: int
    b: int
    p: int
    mode: str
    H: int
    coeffs: tuple[int, ...]
    rank: int

    def verify(self, rows: dict[tuple[int, ...], dict[int, int]]) -> bool:
        for poly in rows.values():
            s = sum(self.coeffs[j] * a for j, a in poly.items()) % self.p
            if s != 1:
                return False
        return True


def _sparse_eliminate(rows: dict[tuple[int, ...], dict[int, int]], p: int):
    """RREF of augmented rows in dict form; returns (coeffs, rank, ok)."""
    aug: list[tuple[dict[int, int], int]] = []
    for poly in rows.values():
        row = {j: a % p for j, a in poly.items() if a % p}
        aug.append((row, 1))
    todo = aug
    pivots: list[tuple[dict[int, int], int, int]] = []
    while todo:
        rows_nonzero = [(r, b) for r, b in todo if r]
        if not rows_nonzero:
            if any(b % p for _, b in todo):
                return None, len(pivots), False
            break
        # Pick the smallest available pivot column and a row containing it.
        col = min(min(r) for r, _ in rows_nonzero)
        idx = next(i for i, (r, _) in enumerate(todo) if r.get(col, 0))
        row, rhs = todo.pop(idx)
        inv = pow(row[col], -1, p)
        row = {j: (v * inv) % p for j, v in row.items() if (v * inv) % p}
        rhs = rhs * inv % p
        pivots.append((row, col, rhs))
        ntodo = []
        for r, b in todo:
            f = r.get(col, 0)
            if f:
                for j, v in row.items():
                    nv = (r.get(j, 0) - f * v) % p
                    if nv:
                        r[j] = nv
                    else:
                        r.pop(j, None)
                b = (b - f * rhs) % p
            if r:
                ntodo.append((r, b))
            elif b % p:
                return None, len(pivots), False
        todo = ntodo
    # Back substitution. Free columns are set to zero.
    coeffs: dict[int, int] = {}
    for row, col, rhs in reversed(pivots):
        val = rhs
        for j, v in row.items():
            if j != col:
                val = (val - v * coeffs.get(j, 0)) % p
        coeffs[col] = val * pow(row[col], -1, p) % p
    return coeffs, len(pivots), True


def solve_residue_weights(
    d: int, b: int, p: int, mode: str = "standard"
) -> ResidueWeights:
    """Find c_j with sum_{j<=H} c_j a_j(z) = 1 (mod p) for every wheel cover."""
    if p % 2 == 0 or (2 * b) % p == 0:
        raise ValueError("require odd prime p not dividing 2b")
    H = residue_cutoff(d, b, mode)
    rows = _row_counts(d, b, H, p)
    coeffs, rank, ok = _sparse_eliminate(rows, p)
    if not ok or coeffs is None:
        raise ValueError(f"no residue solution: d={d} b={b} p={p} mode={mode}")
    full = tuple(coeffs.get(j, 0) for j in range(H + 1))
    out = ResidueWeights(d, b, p, mode, H, full, rank)
    if not out.verify(rows):
        raise AssertionError("residue weights fail the defining identity")
    return out


def _next_W(W: int) -> int:
    """ceil(5 * W^(2/3)), computed without floating point."""
    return ceil_cuberoot(125 * W * W)


def _ceil_log2(n: int) -> int:
    if n <= 1:
        return 0
    return (n - 1).bit_length()


def default_steps(B: int) -> int:
    """Section 4.1 choice of l: first l with (2/3)^l ceil(log2(2B)) <= 1."""
    if B <= 0:
        return 0
    t = _ceil_log2(2 * B)
    l = 0
    while t * (2**l) > 3**l:
        l += 1
    return l


def _points_in_ball(d: int, rad2: int) -> Iterable[tuple[int, ...]]:
    R = isqrt(rad2)
    ranges = [range(-R, R + 1)] * d
    for x in product(*ranges):
        if sum(v * v for v in x) <= rad2:
            yield x


def _w_candidates(y: tuple[int, ...], b: int, H: int) -> Iterable[tuple[tuple[int, ...], int]]:
    """Enumerate exactly {w : sum_i (y_i - b w_i)^2 <= H}.

    This is the inner loop of Section 4.  Recursive branch-and-bound uses the
    remaining squared-length budget instead of materializing the full product
    box (which is 20--100x larger for the 4D test boxes).
    """
    d = len(y)
    cur = [0] * d

    def rec(i: int, acc: int):
        if i == d:
            yield tuple(cur), acc
            return
        rem = H - acc
        radius = isqrt(rem)
        yi = y[i]
        lo = _ceil_div(yi - radius, b)
        hi = (yi + radius) // b
        for wi in range(lo, hi + 1):
            cost = (yi - b * wi) ** 2
            if cost <= rem:
                cur[i] = wi
                yield from rec(i + 1, acc + cost)

    yield from rec(0, 0)


from functools import lru_cache


@lru_cache(maxsize=None)
def _subset_bits(m: int) -> tuple[tuple[int, ...], ...]:
    return [tuple((mask >> i) & 1 for i in range(m)) for mask in range(1 << m)]


def expand_indicator(
    y: Sequence[int],
    p: int,
    W_seq: Sequence[int],
    mode: str,
    steps: int,
    memo: dict | None = None,
    residue_cache: dict | None = None,
) -> int:
    """Evaluate the l-step Section 4 expansion of prod_i H(y_i) mod p."""
    if memo is None:
        memo = {}
    if residue_cache is None:
        residue_cache = {}
    d = len(y)
    key = (steps, tuple(y))
    if key in memo:
        return memo[key]
    if steps == len(W_seq) - 1:
        val = 1 if all(v >= 0 for v in y) and sum(v * v for v in y) <= d * W_seq[steps] ** 2 else 0
        memo[key] = val
        return val
    W = W_seq[steps]
    b = ceil_cuberoot(W)
    H = residue_cutoff(d, b, mode)
    cache_key = (d, b, p, mode)
    if cache_key not in residue_cache:
        residue_cache[cache_key] = solve_residue_weights(d, b, p, mode).coeffs
    coeffs = residue_cache[cache_key]
    total = 0
    for w, R in _w_candidates(tuple(y), b, H):
        c = coeffs[R]
        if not c:
            continue
        # J consists of coordinates where the difference H(y_i)-H(w_i) is
        # expanded; K is the subset of J choosing H(y_i).
        for Jbits in _subset_bits(d):
            J = [i for i, bit in enumerate(Jbits) if bit]
            if sum(y[i] * y[i] for i in J) > H:
                continue
            # Product of H(w_i) for i outside J.
            if any(w[i] < 0 for i in range(d) if not Jbits[i]):
                continue
            for Kbits in _subset_bits(len(J)):
                valid = True
                # prod_{i in J} (H(y_i) - H(w_i)) has sign
                # (-1)^{|J|-|K|} when K selects H(y_i) and J-K selects
                # H(w_i).
                sign = -1 if len(J) % 2 else 1
                yn = list(w)
                for idx, i in enumerate(J):
                    if Kbits[idx]:
                        sign = -sign
                        if y[i] < 0:
                            valid = False
                            break
                        yn[i] = y[i]
                if not valid:
                    continue
                sub = expand_indicator(
                    tuple(yn), p, W_seq, mode, steps + 1, memo, residue_cache
                )
                total = (total + c * sign * sub) % p
    memo[key] = total
    return total


def brute_box_sum(
    intervals: Sequence[tuple[int, int]],
    p: int,
    summand,
) -> int:
    d = len(intervals)
    total = 0
    for x in product(*(range(A, B) for A, B in intervals)):
        total = (total + summand(x)) % p
    return total


def expand_box_sum(
    intervals: Sequence[tuple[int, int]],
    p: int,
    B: int,
    summand,
    steps: int | None = None,
    mode: str = "standard",
) -> int:
    """Compute a box sum via the Section 4 multi-step sign expansion.

    The ball used in the endpoint expansion is ||x||^2 <= d B^2, with
    W_0 = 2B as in Section 4.1.  `steps` may be forced to test l >= 2.
    """
    d = len(intervals)
    if d % 2 or d < 2:
        raise ValueError("require even d >= 2")
    W0 = 2 * B
    l = default_steps(B) if steps is None else steps
    W_seq = [W0]
    for _ in range(l):
        W_seq.append(_next_W(W_seq[-1]))
    memo: dict = {}
    residue_cache: dict = {}
    total = 0
    ball_rad2 = d * B * B
    for x in _points_in_ball(d, ball_rad2):
        fx = summand(x) % p
        if not fx:
            continue
        for endpoint in product(*intervals):  # A_i or B_i
            # sign (-1)^{number of B endpoints}, with B_i > A_i
            sign = 1
            for a, (A, Bv) in zip(endpoint, intervals):
                if a == Bv and Bv != A:
                    sign = -sign
            y = tuple(xi - ai for xi, ai in zip(x, endpoint))
            ind = expand_indicator(y, p, W_seq, mode, 0, memo, residue_cache)
            total = (total + sign * fx * ind) % p
    return total


def half_lattice_points(
    weights: Sequence[int],
    H: int,
    masks: Sequence[tuple[int, ...]],
) -> Iterable[tuple[tuple[int, ...], int, int]]:
    """Enumerate exact half-lattice points N(2z)-mu <= H.

    Returns (delta, u=2z, R=N(u)-mu_delta) where u_i == delta_i mod 2.
    """
    m = len(weights)
    for delta in masks:
        mu = sum(w * bit for w, bit in zip(weights, delta))
        budget = H + mu
        cur = [0] * m

        def rec(i: int, acc: int):
            if i == m:
                yield tuple(cur), acc - mu
                return
            w = weights[i]
            bit = delta[i]
            # u_i = bit + 2*q, q in Z; weight*u_i^2 <= remaining budget.
            rem = budget - acc
            qmax = isqrt(rem // w)
            qlo = -(qmax // 2 + 2)
            for q in range(-qmax, qmax + 1):
                u = bit + 2 * q
                cost = w * u * u
                if cost <= rem:
                    cur[i] = u
                    yield from rec(i + 1, acc + cost)

        for u, R in rec(0, 0):
            yield delta, u, R


def check_half_lattice_support(
    weights: Sequence[int],
    M: Sequence[int],
    d: int,
    H: int,
    masks: Sequence[tuple[int, ...]] | None = None,
    bound_factor_sq: int | None = None,
) -> tuple[int, bool]:
    """Check |u_i| <= floor(sqrt(5*m*d))*M_i for every enumerated point."""
    m = len(weights)
    if masks is None:
        masks = list(product((0, 1), repeat=m))
    if bound_factor_sq is None:
        bound_factor_sq = 5 * m * d
    count = 0
    ok = True
    for _, u, _ in half_lattice_points(weights, H, masks):
        count += 1
        if any(abs(ui) ** 2 > bound_factor_sq * Mi * Mi for ui, Mi in zip(u, M)):
            ok = False
            break
    return count, ok


def diagonal_weights(M: Sequence[int]) -> tuple[tuple[int, ...], int]:
    """Return integer weights (M0'/M_i)^2 and H=4*m*d*(M0')^2."""
    if not M or any(x <= 0 for x in M):
        raise ValueError("M must be positive")
    M0p = max(M)
    if any(M0p % x for x in M):
        raise ValueError("M_i must divide M0' so weights are integers")
    weights = tuple((M0p // x) ** 2 for x in M)
    return weights, 4 * len(M) * len(M) * M0p * M0p

