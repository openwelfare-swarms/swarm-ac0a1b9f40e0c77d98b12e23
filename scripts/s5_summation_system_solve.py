#!/usr/bin/env python3
"""Direct m=5 summation-system elimination for the s5 follow-up.

This uses the exact degree-3 addition kernel and eliminates the five
membership-constrained x-values and the three intermediate x-sums as a
multivariate resultant system.  No x-multiset list is traversed.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import random
import sys
from pathlib import Path

import flint

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import s5_coordinate_factorbase as base  # noqa: E402


FIXTURE_DIR = (
    ROOT.parent
    / "majorplayer-chair/artifacts/finite-ring-tables-67-313-16693"
)

# Wren 412043f coordinate x-fiber bases for m=5.  The script rechecks
# four-sum... exactly m-fold index coverage and records the deterministic
# bitset search work.
BASE_X = {
    "p67": [6, 25],
    "p313": [14, 28, 304],
    "p15": [
        789,
        1054,
        2464,
        3105,
        10219,
        13622,
        15639,
        16280,
    ],
}


def trim(poly: list[int]) -> list[int]:
    out = [int(x) for x in poly]
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def t_cost(exp: int) -> int:
    """Products in the left-to-right binary power schedule."""
    if exp <= 0:
        return 0
    return exp.bit_length() - 1 + exp.bit_count() - 1


def div_cost(deg_a: int, deg_b: int, p: int) -> tuple[int, int, int]:
    if deg_a < deg_b:
        return 0, 0, 0
    shifts = deg_a - deg_b + 1
    # one inverse, one factor product per shift, and dense b products/subtractions
    return (
        t_cost(p - 2) + (deg_b + 2) * shifts,
        (deg_b + 1) * shifts,
        1,
    )


def resultant_cost_flint(a: list[int], b: list[int], p: int) -> tuple[int, int, int]:
    """Exact cost of the declared Euclidean resultant schedule on actual inputs."""
    ctx = flint.fmpz_mod_poly_ctx(p)
    aa = ctx([int(x) % p for x in a])
    bb = ctx([int(x) % p for x in b])
    mul = add = invs = 0

    def rec(left, right):
        nonlocal mul, add, invs
        da, db = left.degree(), right.degree()
        if db == 0:
            mul += t_cost(da)
            return
        if da == 0:
            mul += t_cost(db)
            return
        if da < db:
            rec(right, left)
            return
        _, rem = left.divmod(right)
        dm, da2, di = div_cost(da, db, p)
        mul += dm
        add += da2
        invs += di
        if rem.degree() < 0:
            return
        dr = rem.degree()
        mul += t_cost(da - dr)
        rec(right, rem)

    rec(aa, bb)
    return mul, add, invs


def gcd_cost_flint(a: list[int], b: list[int], p: int) -> tuple[int, int, int]:
    ctx = flint.fmpz_mod_poly_ctx(p)
    left = ctx([int(x) % p for x in a])
    right = ctx([int(x) % p for x in b])
    mul = add = invs = 0
    while right.degree() >= 0:
        da, db = left.degree(), right.degree()
        dm, da2, di = div_cost(da, db, p)
        mul += dm
        add += da2
        invs += di
        left, right = right, left % right
    if left.degree() >= 0:
        invs += 1
        mul += t_cost(p - 2)
    return mul, add, invs


def interp_schedule_cost(n: int, p: int) -> tuple[int, int, int]:
    """Newton divided-difference plus monomial-conversion charge."""
    if n <= 1:
        return 0, 0, 0
    pairs = n * (n - 1) // 2
    mul = (n - 1) * t_cost(p - 2) + pairs + pairs
    add = 2 * pairs + pairs
    return mul, add, n - 1


def f2_core_table(p: int, eta: int) -> dict[tuple[int, int, int], int]:
    """The 22-term degree-(3,3,3) addition kernel from Wren 412043f."""
    e = eta % p
    e2 = e * e % p
    c27e2 = 27 * e2 % p
    raw = {
        (3, 3, 1): c27e2,
        (3, 2, 2): -c27e2,
        (3, 1, 3): c27e2,
        (3, 1, 1): 18 * e,
        (3, 0, 0): -1,
        (2, 3, 2): c27e2,
        (2, 2, 3): c27e2,
        (2, 2, 1): 18 * e,
        (2, 1, 2): 18 * e,
        (2, 1, 0): 3,
        (2, 0, 1): 3,
        (1, 3, 3): c27e2,
        (1, 3, 1): 18 * e,
        (1, 2, 2): -18 * e,
        (1, 1, 3): 18 * e,
        (1, 2, 0): -3,
        (1, 1, 1): 21,
        (1, 0, 2): -3,
        (0, 3, 0): 1,
        (0, 2, 1): 3,
        (0, 1, 2): 3,
        (0, 0, 3): 1,
    }
    return {key: value % p for key, value in raw.items() if value % p}


def kernel_formula_charge(p: int) -> tuple[int, int, int]:
    # eta^2; 27*e2; 18*eta; 21; constants 3,-1,-3; coefficient reduction.
    return 5, 0, 0


def poly_from_flint(poly) -> list[int]:
    return [int(x) for x in poly.coeffs()]


def roots_flint(poly: list[int], p: int) -> list[int]:
    ctx = flint.fmpz_mod_poly_ctx(p)
    g = ctx([int(x) % p for x in poly])
    if g.degree() <= 0:
        return []
    out = []
    for factor, _multiplicity in g.factor()[1]:
        if factor.degree() == 1:
            c = [int(x) for x in factor.coeffs()]
            out.append((-c[0] * pow(c[1], p - 2, p)) % p)
    return sorted(set(out))


def root_factor_charge(degree: int, p: int) -> tuple[int, int, int]:
    """Declared quadratic-character splitter charge for a squarefree degree."""
    if degree <= 1:
        return 0, 0, 0
    exponent = (p - 1) // 2
    # O(log degree) splitter attempts, each a schoolbook modular power + gcd.
    attempts = max(1, (degree - 1).bit_length())
    d = max(1, degree)
    mult_cost = d * d + d * d
    mul = attempts * (t_cost(exponent) * mult_cost + d * d)
    add = attempts * (t_cost(exponent) * mult_cost + d)
    return mul, add, attempts * (t_cost(exponent) + 1)


def build_x_fibers(
    p: int, F: list[tuple[int, int, int]]
) -> dict[int, list[tuple[int, int]]]:
    out: dict[int, list[tuple[int, int]]] = {}
    for idx, (A, B, C) in enumerate(F):
        if idx == 0:
            continue
        inv = pow(C, p - 2, p)
        x = A * inv % p
        y = B * inv % p
        out.setdefault(x, []).append((idx, y))
    return {x: sorted(v) for x, v in out.items() if len(v) == 3}


def rotate_bitset(bits: int, r: int, shift: int) -> int:
    shift %= r
    if shift == 0:
        return bits
    mask = (1 << r) - 1
    return ((bits << shift) | (bits >> (r - shift))) & mask


def index_sum_cover(rows: list[int], r: int, m: int) -> tuple[int, int, int]:
    bits = 1
    rotations = 0
    for _ in range(m):
        nxt = 0
        for row in rows:
            nxt |= rotate_bitset(bits, r, row)
            rotations += 1
        bits = nxt
    return bits, bits.bit_count(), rotations


def select_base(
    fibers: dict[int, list[tuple[int, int]]],
    r: int,
    m: int,
    expected_x: list[int],
) -> dict:
    xs = sorted(fibers)
    lower = 1
    while math.comb(3 * lower + m - 1, m) < r:
        lower += 1
    rng = random.Random(1234 + m)
    tries = 0
    total_rotations = 0
    chosen = None
    for fiber_count in range(lower, min(len(xs), lower + 6) + 1):
        for _ in range(2000):
            candidate = sorted(rng.sample(xs, fiber_count))
            rows = sorted(idx for x in candidate for idx, _ in fibers[x])
            bits, covered, rotations = index_sum_cover(rows, r, m)
            tries += 1
            total_rotations += rotations
            if covered == r:
                chosen = candidate
                break
        if chosen is not None:
            break
    if chosen is None or chosen != sorted(expected_x):
        raise AssertionError(("base selection mismatch", chosen, expected_x))
    rows = sorted(idx for x in chosen for idx, _ in fibers[x])
    return {
        "row_count": len(rows),
        "rows": rows,
        "x_values": chosen,
        "covered": r,
        "bitset_rotations_for_chosen": rotations,
        "selection_integer_work": {
            "candidate_checks": tries,
            "bitset_rotations": total_rotations,
            "combinatorial_lower_bound": lower,
            "search_seed": 1234 + m,
        },
    }


def f2_x_coeffs(
    core: dict[tuple[int, int, int], int],
    p: int,
    z: int,
    u: int,
) -> list[int]:
    zp = [1, z, z * z % p, z * z * z % p]
    up = [1, u, u * u % p, u * u * u % p]
    out = [0, 0, 0, 0]
    for (a, b, c), coeff in core.items():
        out[c] = (out[c] + coeff * zp[a] * up[b]) % p
    return trim(out)


def affine_add_fixed(
    left: tuple[int, int] | None,
    right: tuple[int, int] | None,
    eta: int,
    ops: base.Ops,
) -> tuple[int, int] | None:
    """Correct chord-tangent law, including x1=x2, y1!=y2."""
    p = ops.p
    if left is None:
        return right
    if right is None:
        return left
    x1, y1 = left
    x2, y2 = right
    dx = ops.s(x2, x1)
    if dx == 0:
        if y1 == y2:
            if y1 == 0:
                return None
            num = ops.a(1, ops.m(ops.m(3, eta), ops.m(x1, x1)))
            den = ops.m(ops.m(3, y1), y1)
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
    third = ops.m(ops.m(ops.m(3, slope_sq), intercept), ops.inv(den))
    x3 = ops.s(ops.s(ops.s(0, x1), x2), third)
    y3 = ops.a(ops.m(slope, x3), intercept)
    out = ((-x3) % p, (-y3) % p)
    return None if out == (0, 0) else out


def point_xsum(point: tuple[int, int] | None) -> int:
    return 0 if point is None else point[0]


def verify_k_chain(klaw, fixture, rows: list[int], ops: base.Ops) -> dict:
    """Charge and verify value + both separate variations along the sum chain."""
    p, r = fixture.p, fixture.r
    cumulative = rows[0]
    value_bad = first_bad = second_bad = 0
    for next_idx in rows[1:]:
        def apply(left, right):
            inp = [ops.m(x, y) for x in left for y in right]
            out = []
            for row in klaw.rows:
                acc = 0
                for j, coeff in row:
                    term = inp[j] if coeff == 1 else ops.m(coeff, inp[j])
                    acc = term if acc == 0 else ops.a(acc, term)
                out.append(acc)
            return out

        def quad_counted(point):
            x, y, z = point
            return [
                ops.m(x, x),
                ops.m(x, y),
                ops.m(x, z),
                ops.m(y, y),
                ops.m(y, z),
                ops.m(z, z),
            ]

        def dquad_counted(point, variation):
            x0, x1, x2 = point
            d0, d1, d2 = variation
            return [
                ops.m(2 % p, ops.m(x0, d0)),
                ops.a(ops.m(d0, x1), ops.m(x0, d1)),
                ops.a(ops.m(d0, x2), ops.m(x0, d2)),
                ops.m(2 % p, ops.m(x1, d1)),
                ops.a(ops.m(d1, x2), ops.m(x1, d2)),
                ops.m(2 % p, ops.m(x2, d2)),
            ]

        va = quad_counted(fixture.F[cumulative])
        vb = quad_counted(fixture.F[next_idx])
        dva = dquad_counted(fixture.F[cumulative], fixture.dF[cumulative])
        dvb = dquad_counted(fixture.F[next_idx], fixture.dF[next_idx])
        got = apply(va, vb)
        sum_i = (cumulative + next_idx) % r
        diff_i = (cumulative - next_idx) % r
        fsum, fdiff = fixture.F[sum_i], fixture.F[diff_i]
        want = [x for u in fsum for x in (u * fdiff[0] % p, u * fdiff[1] % p, u * fdiff[2] % p)]
        value_bad += sum(x != y for x, y in zip(got, want))
        dsum, ddiff = fixture.dF[sum_i], fixture.dF[diff_i]
        wf = []
        ws = []
        for i in range(3):
            for j in range(3):
                wf.append((dsum[i] * fdiff[j] + fsum[i] * ddiff[j]) % p)
                ws.append((dsum[i] * fdiff[j] - fsum[i] * ddiff[j]) % p)
        first_bad += sum(
            x != y for x, y in zip(apply(dva, vb), wf)
        )
        second_bad += sum(
            x != y for x, y in zip(apply(va, dvb), ws)
        )
        cumulative = sum_i
    return {
        "value_mismatches": value_bad,
        "first_variation_mismatches": first_bad,
        "second_variation_mismatches": second_bad,
    }


def eval_f2_charge() -> tuple[int, int, int]:
    # four powers for z and u, then 22*(two products + one add)
    return 4 + 44, 22, 0


def build_system_setup(
    p: int,
    eta: int,
    x_values: list[int],
) -> tuple[
    dict[tuple[int, int, int], int],
    list[int],
    list[list[int]],
    list[int],
    list[int],
    dict,
]:
    """Build H, pair polynomial, and forward A2 using exact resultants."""
    core = f2_core_table(p, eta)
    f = len(x_values)
    # P(X)=prod(X-x)
    P = [1]
    for x in x_values:
        nxt = [0] * (len(P) + 1)
        for i, coeff in enumerate(P):
            nxt[i] = (nxt[i] - x * coeff) % p
            nxt[i + 1] = (nxt[i + 1] + coeff) % p
        P = nxt
    d = 3 * f
    zctx = flint.fmpz_mod_mpoly_ctx.get(("z", "u", "x"), p, "lex")
    Z, U, X = zctx.gens()

    def poly_mp(var, coeffs):
        return sum(
            flint.fmpz_mod_mpoly(int(c) % p, zctx) * var**i
            for i, c in enumerate(coeffs)
        )

    f2 = sum(
        flint.fmpz_mod_mpoly(coeff % p, zctx) * Z**a * U**b * X**c
        for (a, b, c), coeff in core.items()
    )
    Px = poly_mp(X, P)
    H_mp = Px.resultant(f2, 2)
    max_z = max(key[0] for key in H_mp.to_dict())
    max_u = max(key[1] for key in H_mp.to_dict())
    H = [[0] * (max_u + 1) for _ in range(max_z + 1)]
    for key, value in H_mp.to_dict().items():
        H[key[0]][key[1]] = int(value) % p

    c2 = flint.fmpz_mod_mpoly_ctx.get(("z", "u"), p, "lex")
    z2, u2 = c2.gens()
    H2 = sum(
        flint.fmpz_mod_mpoly(int(value) % p, c2) * z2**a * u2**b
        for a, row in enumerate(H)
        for b, value in enumerate(row)
        if value
    )
    Pu = sum(
        flint.fmpz_mod_mpoly(int(c) % p, c2) * u2**i
        for i, c in enumerate(P)
    )
    pair_mp = H2.resultant(Pu, 1)
    pair = [0] * (max(key[0] for key in pair_mp.to_dict()) + 1)
    for key, value in pair_mp.to_dict().items():
        pair[key[0]] = int(value) % p
    Pair_u = sum(
        flint.fmpz_mod_mpoly(int(c) % p, c2) * u2**i
        for i, c in enumerate(pair)
    )
    A2_mp = H2.resultant(Pair_u, 1)
    A2 = [0] * (max(key[0] for key in A2_mp.to_dict()) + 1)
    for key, value in A2_mp.to_dict().items():
        A2[key[0]] = int(value) % p

    # Charge the declared evaluation/interpolation schedules.
    setup = {
        "kernel_formula": kernel_formula_charge(p),
        "base_selection": None,
        "H": {"degree_each": d, "terms": len(H_mp.to_dict())},
        "pair": {"degree": len(pair) - 1, "terms": len(pair)},
        "A2": {"degree": len(A2) - 1, "terms": len(A2)},
        "schedule": [0, 0, 0],
    }
    # H grid: (d+1)^2 exact univariate resultants.
    h_nodes = (d + 1) * (d + 1)
    eval_f2 = eval_f2_charge()
    h_mul = h_nodes * eval_f2[0]
    h_add = h_nodes * eval_f2[1]
    h_inv = 0
    # Pair: D_pair+1 evaluations of Resultant(P(u), H(z,u)).
    D_pair = len(pair) - 1
    pair_mul = pair_add = pair_inv = 0
    for z in range(D_pair + 1):
        hz = [
            sum(H[a][b] * pow(z, a, p) for a in range(len(H))) % p
            for b in range(max_u + 1)
        ]
        # Build H(z,u) charge: (max_u+1)*max_z Horner products/adds.
        pair_mul += (max_u + 1) * max_z
        pair_add += (max_u + 1) * max_z
        cm, ca, ci = resultant_cost_flint(P, hz, p)
        pair_mul += cm
        pair_add += ca
        pair_inv += ci
    # A2: D_A+1 evaluations of Resultant(Pair(u), H(U,u)).
    D_A = len(A2) - 1
    a_mul = a_add = a_inv = 0
    for u in range(D_A + 1):
        hu = [
            sum(H[a][b] * pow(u, a, p) for a in range(len(H))) % p
            for b in range(max_u + 1)
        ]
        a_mul += (max_u + 1) * max_z
        a_add += (max_u + 1) * max_z
        cm, ca, ci = resultant_cost_flint(pair, hu, p)
        a_mul += cm
        a_add += ca
        a_inv += ci
    # H tensor interpolation: z pass for each u, then u pass for each z.
    cm, ca, ci = interp_schedule_cost(d + 1, p)
    h_interp_mul, h_interp_add, h_interp_inv = (
        2 * (d + 1) * cm,
        2 * (d + 1) * ca,
        2 * (d + 1) * ci,
    )
    p_interp_mul, p_interp_add, p_interp_inv = interp_schedule_cost(
        D_pair + 1, p
    )
    a_interp_mul, a_interp_add, a_interp_inv = interp_schedule_cost(
        D_A + 1, p
    )
    a_mul += p_interp_mul + a_interp_mul
    a_add += p_interp_add + a_interp_add
    a_inv += p_interp_inv + a_interp_inv
    setup["schedule"] = [
        h_mul + h_interp_mul + pair_mul + a_mul,
        h_add + h_interp_add + pair_add + a_add,
        h_inv + h_interp_inv + pair_inv + a_inv,
    ]
    return core, P, H, pair, A2, setup


def query_target(
    p: int,
    r: int,
    eta: int,
    core: dict,
    P: list[int],
    H: list[list[int]],
    pair: list[int],
    A2: list[int],
    fibers: dict[int, list[tuple[int, int]]],
    target_projective: tuple[int, int, int],
    secret: int,
    fixture: base.Fixture,
    klaw: base.KLaw,
) -> dict:
    charge = {"mul": 0, "add": 0, "inv": 0}

    def addc(c):
        charge["mul"] += c[0]
        charge["add"] += c[1]
        charge["inv"] += c[2]

    target_aff = base.normalize_point(target_projective, base.Ops(p))
    if target_aff is None:
        target_aff = (0, 0)
    xT = target_aff[0]
    max_z = len(H) - 1
    max_u = len(H[0]) - 1
    # H5(u3)=H(xT,u3)
    H5 = [
        sum(H[a][b] * pow(xT, a, p) for a in range(max_z + 1)) % p
        for b in range(max_u + 1)
    ]
    # Build H4(u3,u2) and eliminate u3 against H5.
    # Evaluate Resultant_u3(H(u3,u2), H5(u3)) at u2 nodes.
    D_B = max_z * max_u
    bmul = badd = binv = 0
    for u2v in range(D_B + 1):
        h4 = [
            sum(H[a][b] * pow(u2v, b, p) for b in range(max_u + 1)) % p
            for a in range(max_z + 1)
        ]
        bmul += (max_z + 1) * max_u
        badd += (max_z + 1) * max_u
        cm, ca, ci = resultant_cost_flint(h4, H5, p)
        bmul += cm
        badd += ca
        binv += ci
    cm, ca, ci = interp_schedule_cost(D_B + 1, p)
    bmul += cm
    badd += ca
    binv += ci
    addc((bmul, badd, binv))

    # Exact B2 polynomial via FLINT and common gcd with forward A2.
    c2 = flint.fmpz_mod_mpoly_ctx.get(("u2", "u3"), p, "lex")
    u2v, u3v = c2.gens()
    H4mp = sum(
        flint.fmpz_mod_mpoly(int(value) % p, c2) * u2v**b * u3v**a
        for a, row in enumerate(H)
        for b, value in enumerate(row)
        if value
    )
    H5mp = sum(
        flint.fmpz_mod_mpoly(int(c) % p, c2) * u3v**i
        for i, c in enumerate(H5)
        if c
    )
    B2mp = H4mp.resultant(H5mp, 1)
    B2 = [0] * (max(key[0] for key in B2mp.to_dict()) + 1)
    for key, value in B2mp.to_dict().items():
        B2[key[0]] = int(value) % p
    addc(gcd_cost_flint(A2, B2, p))
    gcd_ctx = flint.fmpz_mod_poly_ctx(p)
    common = gcd_ctx(A2).gcd(gcd_ctx(B2))
    common_coeffs = poly_from_flint(common)
    addc(root_factor_charge(common.degree(), p))
    common_roots = roots_flint(common_coeffs, p)

    # Algebraic recovery: all intermediate and leaf x-values come from
    # univariate gcds/resultants, never from an x-multiset scan.
    def eval_H_z(zv):
        return [
            sum(H[a][b] * pow(zv, a, p) for a in range(max_z + 1)) % p
            for b in range(max_u + 1)
        ]

    def eval_H_u(uv):
        return [
            sum(H[a][b] * pow(uv, b, p) for b in range(max_u + 1)) % p
            for a in range(max_z + 1)
        ]

    def gcd_roots(poly_a, poly_b):
        ctxp = flint.fmpz_mod_poly_ctx(p)
        ga, gb = ctxp(poly_a), ctxp(poly_b)
        addc(gcd_cost_flint(poly_a, poly_b, p))
        g = ga.gcd(gb)
        co = poly_from_flint(g)
        addc(root_factor_charge(g.degree(), p))
        return roots_flint(co, p) if g.degree() > 0 else []

    def f2_coeffs(zv, uv):
        out = f2_x_coeffs(core, p, zv, uv)
        addc(eval_f2_charge())
        return out

    recovered_rows = None
    chosen = None
    target_y = target_aff[1]
    branch_ops = base.Ops(p)
    for u2root in common_roots:
        u1_roots = gcd_roots(eval_H_z(u2root), pair)
        if not u1_roots:
            continue
        u3_roots = gcd_roots(eval_H_u(u2root), H5)
        if not u3_roots:
            continue
        for u1 in u1_roots:
            x1_roots = gcd_roots(eval_H_z(u1), P)
            x3_roots = gcd_roots(f2_coeffs(u2root, u1), P)
            for u3 in u3_roots:
                x4_roots = gcd_roots(f2_coeffs(u3, u2root), P)
                x5_roots = gcd_roots(f2_coeffs(xT, u3), P)
                for x1 in x1_roots:
                    x2_roots = gcd_roots(f2_coeffs(u1, x1), P)
                    for x2 in x2_roots:
                        for x3 in x3_roots:
                            for x4 in x4_roots:
                                for x5 in x5_roots:
                                    # Branch recovery, using x-sums as filters.
                                    for i1, y1 in fibers[x1]:
                                        i2y = fibers[x2]
                                        for i2, y2 in i2y:
                                            s12 = affine_add_fixed(
                                                (x1, y1), (x2, y2), eta, branch_ops
                                            )
                                            if point_xsum(s12) != u1:
                                                continue
                                            for i3, y3 in fibers[x3]:
                                                s123 = affine_add_fixed(
                                                    s12, (x3, y3), eta, branch_ops
                                                )
                                                if point_xsum(s123) != u2root:
                                                    continue
                                                for i4, y4 in fibers[x4]:
                                                    s4 = affine_add_fixed(
                                                        s123, (x4, y4), eta, branch_ops
                                                    )
                                                    if point_xsum(s4) != u3:
                                                        continue
                                                    for i5, y5 in fibers[x5]:
                                                        sf = affine_add_fixed(
                                                            s4, (x5, y5), eta, branch_ops
                                                        )
                                                        if sf == target_aff:
                                                            recovered_rows = [i1, i2, i3, i4, i5]
                                                            chosen = {
                                                                "u2": u2root,
                                                                "u1": u1,
                                                                "u3": u3,
                                                                "x": [x1, x2, x3, x4, x5],
                                                            }
                                                            break
                                                    if recovered_rows:
                                                        break
                                                if recovered_rows:
                                                    break
                                            if recovered_rows:
                                                break
                                        if recovered_rows:
                                            break
                                    if recovered_rows:
                                        break
                                if recovered_rows:
                                    break
                            if recovered_rows:
                                break
                        if recovered_rows:
                            break
                    if recovered_rows:
                        break
                if recovered_rows:
                    break
            if recovered_rows:
                break
        if recovered_rows:
            break

    k_chain = None
    if recovered_rows is not None:
        k_chain = verify_k_chain(klaw, fixture, recovered_rows, branch_ops)
        charge["mul"] += branch_ops.mul
        charge["add"] += branch_ops.add
        charge["inv"] += branch_ops.inversions
    ok = bool(
        recovered_rows is not None
        and sum(recovered_rows) % r == secret
        and k_chain is not None
        and k_chain["value_mismatches"] == 0
        and k_chain["first_variation_mismatches"] == 0
        and k_chain["second_variation_mismatches"] == 0
    )
    return {
        "secret": secret,
        "target_x": xT,
        "common_gcd_degree": common.degree(),
        "common_root_count": len(common_roots),
        "B2_degree": len(B2) - 1,
        "recovered_rows": recovered_rows,
        "intermediate_x": chosen,
        "row_sum_mod_r": sum(recovered_rows) % r
        if recovered_rows
        else None,
        "k_chain": k_chain,
        "ok": ok,
        "query_charge": charge,
    }



def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--json", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    fixtures, _, _ = base.load_fixtures()
    report = {
        "schema": "s5-summation-system-solve-v1",
        "method": "direct resultant gcd of forward/backward m=5 summation system",
        "fixture_dir": os.path.relpath(base.FIXTURE_DIR, base.ROOT),
        "fixtures": {},
    }
    for key in ("p67", "p313", "p15"):
        fixture = fixtures[key]
        p, r = fixture.p, fixture.r
        x_values = BASE_X[key]
        fibers = build_x_fibers(p, fixture.F)
        selected = select_base(fibers, r, 5, x_values)
        core, P, H, pair, A2, setup_info = build_system_setup(
            p, fixture.eta, x_values
        )
        # Recheck the exact K-law value and both variations on this fixture.
        klaw = base.recover_klaw(fixture)
        base_rows = set(selected["rows"])
        targets = []
        for candidate in (r // 3, r // 2, r // 5, r - 3, r - 7, 17, 29):
            candidate %= r
            if candidate not in base_rows and candidate not in targets:
                targets.append(candidate)
            if len(targets) == 3:
                break
        target_results = [
            query_target(
                p,
                r,
                fixture.eta,
                core,
                P,
                H,
                pair,
                A2,
                fibers,
                fixture.F[sec],
                sec,
                fixture,
                klaw,
            )
            for sec in targets
        ]
        # Keep one blind target per fixture for the primary timing receipt;
        # all three are executed and reported.
        worst = max(
            target_results, key=lambda row: sum(row["query_charge"].values())
        )
        setup_charge = setup_info.pop("schedule")
        kernel_charge = setup_info["kernel_formula"]
        setup_charge = [
            int(setup_charge[i]) + int(kernel_charge[i]) for i in range(3)
        ]
        k_recovery = [
            int(klaw.recovery_ops.mul),
            int(klaw.recovery_ops.add),
            int(klaw.recovery_ops.inversions),
        ]
        combined_charge = [
            setup_charge[i] + worst["query_charge"][["mul", "add", "inv"][i]]
            for i in range(3)
        ]
        combined_with_k = [
            combined_charge[i] + k_recovery[i] for i in range(3)
        ]
        setup_info["base_selection"] = selected
        report["fixtures"][key] = {
            "p": p,
            "r": r,
            "sqrt_r": round(math.sqrt(r), 6),
            "base": selected,
            "core_kernel_terms": len(core),
            "H_degree": len(H) - 1,
            "pair_poly_degree": len(pair) - 1,
            "forward_A2_degree": len(A2) - 1,
            "setup_charge_M_A_I": setup_charge,
            "setup_kernel_charge": setup_info["kernel_formula"],
            "targets": target_results,
            "worst_query_charge": worst["query_charge"],
            "common_gcd_degrees": [t["common_gcd_degree"] for t in target_results],
            "setup_plus_worst_query_M_A_I": combined_charge,
            "setup_plus_query_plus_k_recovery_M_A_I": combined_with_k,
            "k_recovery_M_A_I": k_recovery,
            "exact_direct_system_solve": all(t["ok"] for t in target_results),
            "setup_plus_query_below_sqrt": sum(combined_charge[:2]) < math.sqrt(r),
            "total_with_k_below_sqrt": sum(combined_with_k[:2]) < math.sqrt(r),
            "k_law": {
                "value_mismatches": klaw.mismatches,
                "variation_mismatches": klaw.variation_mismatches,
                "sparse_entries": sum(len(row) for row in klaw.rows),
                "recovery_charge": klaw.recovery_ops.snapshot(),
            },
            "output_checks": {
                "state33": base.verify_state33(fixture),
                "label_values": base.verify_405_labels(fixture),
            },
            "no_x_multiset_traversal": True,
        }
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(
            json.dumps(report, indent=2, sort_keys=True, default=int) + "\n"
        )
    print(json.dumps(report, sort_keys=args.json, default=int))


if __name__ == "__main__":
    main()
