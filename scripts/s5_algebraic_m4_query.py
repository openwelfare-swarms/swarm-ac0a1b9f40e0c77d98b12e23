#!/usr/bin/env python3
"""True algebraic m=4 K-law/resultant query follow-up for s5.

Unlike the b8a4049 pair-map solver, this query stores no pair->index map.
It builds the pair-sum x membership polynomial, translates the target through
the exact cubic addition law, forms the translation polynomial, and takes an
exact polynomial gcd.  Pair decomposition then uses factor-base membership
only and a K-law certificate.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
from pathlib import Path


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import s5_coordinate_factorbase as base  # noqa: E402


ROOT = HERE.parent
FIXTURE_DIR = (
    ROOT.parent
    / "majorplayer-chair/artifacts/finite-ring-tables-67-313-16693"
)

# Minimal cardinality sets found by exact search over projective x-values;
# each value has all three cubic y-branches.  They cover every residue by a
# four-sum and are rechecked by the script.
OPTIMIZED_X = {
    "p67": [12, 29],
    "p313": [28, 104, 250, 293],
    "p15": [
        1498,
        2293,
        3495,
        5948,
        7158,
        8047,
        8285,
        10653,
        10979,
        11383,
        14376,
        15548,
        15794,
    ],
}


def neg_aff(point: tuple[int, int], ops: base.Ops) -> tuple[int, int]:
    p = ops.p
    return (-point[0]) % p, (-point[1]) % p


def add_aff_fixed(
    left: tuple[int, int],
    right: tuple[int, int],
    eta: int,
    ops: base.Ops,
) -> tuple[int, int] | None:
    """Exact cubic group law including the x1=x2, y1!=y2 vertical chord."""
    p = ops.p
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
            # Vertical chord x=x1 has third point (x1,-(y1+y2)); negate it.
            return (-x1) % p, ops.a(y1, y2)
    else:
        slope = ops.m(ops.s(y2, y1), ops.inv(dx))
    intercept = ops.s(y1, ops.m(slope, x1))
    slope_sq = ops.m(slope, slope)
    slope_cube = ops.m(slope_sq, slope)
    den = ops.s(slope_cube, eta % p)
    if den == 0:
        return None
    third = ops.m(
        ops.m(ops.m(3, slope_sq), intercept),
        ops.inv(den),
    )
    x3 = ops.s(ops.s(ops.s(0, x1), x2), third)
    y3 = ops.a(ops.m(slope, x3), intercept)
    return neg_aff((x3, y3), ops)


def sub_aff_fixed(
    left: tuple[int, int],
    right: tuple[int, int],
    eta: int,
    ops: base.Ops,
) -> tuple[int, int] | None:
    return add_aff_fixed(left, neg_aff(right, ops), eta, ops)


def poly_trim(poly: list[int]) -> list[int]:
    while len(poly) > 1 and poly[-1] == 0:
        poly.pop()
    return poly


def poly_mul_linear(poly: list[int], root: int, ops: base.Ops) -> list[int]:
    """Multiply a low-to-high polynomial by (X-root)."""
    p = ops.p
    root %= p
    out = [0] * (len(poly) + 1)
    for i, coeff in enumerate(poly):
        out[i] = ops.a(out[i], ops.s(0, ops.m(root, coeff)))
        out[i + 1] = ops.a(out[i + 1], coeff)
    return out


def poly_eval(poly: list[int], x: int, ops: base.Ops) -> int:
    p = ops.p
    value = poly[-1] % p
    for coeff in reversed(poly[:-1]):
        value = ops.a(ops.m(value, x), coeff)
    return value


def poly_gcd(left: list[int], right: list[int], ops: base.Ops) -> list[int]:
    """Exact Euclidean gcd for low-to-high polynomials."""
    p = ops.p
    a = poly_trim([x % p for x in left])
    b = poly_trim([x % p for x in right])
    while not (len(b) == 1 and b[0] % p == 0):
        # Euclidean division a = q*b + r, with a's degree >= b's degree.
        if len(a) < len(b):
            a, b = b, a
        r = a[:]
        inv_lead = ops.inv(b[-1])
        while len(r) >= len(b) and not (len(r) == 1 and r[0] % p == 0):
            shift = len(r) - len(b)
            factor = ops.m(r[-1], inv_lead)
            for j, coeff in enumerate(b):
                r[shift + j] = ops.s(r[shift + j], ops.m(factor, coeff))
            poly_trim(r)
        a, b = b, r
    # Normalise only for a canonical receipt; normalisation is not needed for
    # the root test but is charged.
    if len(a) > 1:
        inv = ops.inv(a[-1])
        a = [ops.m(x, inv) for x in a]
    return a


def build_factor_base(
    fixture: base.Fixture,
    x_values: list[int],
) -> tuple[list[int], list[tuple[int, int]], dict[int, list[int]]]:
    p = fixture.p
    rows = []
    points = []
    branches: dict[int, list[int]] = {}
    for idx, (A, B, C) in enumerate(fixture.F):
        if idx == 0:
            continue
        x = A * pow(C, p - 2, p) % p
        if x not in x_values:
            continue
        y = B * pow(C, p - 2, p) % p
        rows.append(idx)
        points.append((x, y))
        branches.setdefault(x, []).append(y)
    return rows, points, branches


def verify_four_coverage(rows: list[int], r: int) -> dict[str, int | bool]:
    pair = {(a + b) % r for a in rows for b in rows}
    four = {(a + b) % r for a in pair for b in pair}
    return {
        "base_size": len(rows),
        "pair_index_count": len(pair),
        "four_sum_residues": len(four),
        "covers_all": len(four) == r,
    }


def build_pair_coordinate_support(
    fixture: base.Fixture,
    klaw: base.KLaw,
    rows: list[int],
    points: list[tuple[int, int]],
    branches: dict[int, list[int]],
    ops: base.Ops,
) -> tuple[list[tuple[int, int]], list[int], list[int], list[list[int]]]:
    """Build coordinate support and its x-polynomial; no pair->index map."""
    pair_points: set[tuple[int, int]] = set()
    pair_projective: dict[tuple[int, int], tuple[int, int, int]] = {}
    for i_pos, _ in enumerate(rows):
        for j_pos in range(i_pos, len(rows)):
            summed = base.k_sum_point(
                klaw,
                fixture.F[rows[i_pos]],
                fixture.F[rows[j_pos]],
                ops,
            )
            xy = base.normalize_point(summed, ops)
            pair_points.add(xy)
            pair_projective[xy] = summed
    pair_points_list = sorted(pair_points)
    pair_x = sorted({x for x, _ in pair_points_list})
    poly = [1]
    for x in pair_x:
        poly = poly_mul_linear(poly, x, ops)
    # Every x in the x-set factor base has all three branches; verify the
    # pair support has the same property before claiming x-only membership.
    branches_by_x: dict[int, list[int]] = {}
    for x, y in pair_points_list:
        branches_by_x.setdefault(x, []).append(y)
    if any(len(branches_by_x[x]) != 3 for x in pair_x):
        raise AssertionError("pair-sum x support is not full triple")
    return pair_points_list, pair_x, poly, [
        branches_by_x[x] for x in pair_x
    ]


def point_in_x_filter(point: tuple[int, int, int], x_values: set[int], ops: base.Ops) -> tuple[bool, tuple[int, int] | None]:
    try:
        xy = base.normalize_point(point, ops)
    except ZeroDivisionError:
        return False, None
    return xy[0] in x_values, xy


def decompose_pair(
    fixture: base.Fixture,
    klaw: base.KLaw,
    target: tuple[int, int],
    rows: list[int],
    points: list[tuple[int, int]],
    factor_poly: list[int],
    x_values: set[int],
    factor_index_by_point: dict[tuple[int, int], int],
    ops: base.Ops,
) -> list[int] | None:
    """Find target=P+Q in the factor base using membership polynomial only."""
    p, eta = fixture.p, fixture.eta
    target_proj = (target[0], target[1], 1)
    for pos, source_point in enumerate(points):
        complement = sub_aff_fixed(target, source_point, eta, ops)
        if complement is None:
            continue
        x_comp = complement[0]
        # Exact factor-base membership polynomial Q(x)=0.
        if poly_eval(factor_poly, x_comp, ops) != 0:
            continue
        _ok, xy_comp = point_in_x_filter(
            (complement[0], complement[1], 1), x_values, ops
        )
        if xy_comp is None:
            continue
        mate = factor_index_by_point.get(xy_comp)
        if mate is None:
            continue
        if base.verify_k_sum(
            klaw,
            fixture,
            fixture.F[rows[pos]],
            fixture.F[mate],
            target_proj,
            ops,
        ):
            return [rows[pos], mate]
    return None


def algebraic_query(
    fixture: base.Fixture,
    klaw: base.KLaw,
    rows: list[int],
    points: list[tuple[int, int]],
    branches: dict[int, list[int]],
    pair_points: list[tuple[int, int]],
    pair_x: list[int],
    pair_poly: list[int],
    secret: int,
) -> dict:
    """One exact resultant/gcd query without a pair-map lookup."""
    p, eta = fixture.p, fixture.eta
    ops = base.Ops(p)
    target_projective = fixture.F[secret]
    target_aff = base.normalize_point(target_projective, ops)
    # Build R_T(X) = product over pair sums S of (X - x(T-S)).
    translation_poly = [1]
    for s_point in pair_points:
        v = sub_aff_fixed(target_aff, s_point, eta, ops)
        if v is None:
            continue
        translation_poly = poly_mul_linear(translation_poly, v[0], ops)
    common = poly_gcd(pair_poly, translation_poly, ops)
    common_degree = len(common) - 1

    x0 = None
    if common_degree > 0:
        for x in pair_x:
            if poly_eval(common, x, ops) == 0:
                x0 = x
                break
    found_pair_sums = None
    if x0 is not None:
        pair_support = set(pair_points)
        for y_v in branches[x0]:
            v_point = (x0, y_v)
            s_point = sub_aff_fixed(target_aff, v_point, eta, ops)
            if s_point in pair_support:
                found_pair_sums = (s_point, v_point)
                break
    elimination_snapshot = ops.snapshot()

    found_four = None
    if found_pair_sums is not None:
        # Map a normalized point to its small factor-base row.  This is a
        # factor-base map of size f, not a full-table lookup or a pair map.
        factor_index_by_point = {
            point: row for row, point in zip(rows, points)
        }
        factor_poly = [1]
        for x in sorted({x for x, _ in points}):
            factor_poly = poly_mul_linear(factor_poly, x, ops)
        x_values = {x for x, _ in points}
        first = decompose_pair(
            fixture,
            klaw,
            found_pair_sums[0],
            rows,
            points,
            factor_poly,
            x_values,
            factor_index_by_point,
            ops,
        )
        second = decompose_pair(
            fixture,
            klaw,
            found_pair_sums[1],
            rows,
            points,
            factor_poly,
            x_values,
            factor_index_by_point,
            ops,
        )
        if first is not None and second is not None:
            candidate = first + second
            if sum(candidate) % fixture.r == secret:
                # Final K-law cancellation: S + V = T projectively.
                s_proj = (
                    found_pair_sums[0][0],
                    found_pair_sums[0][1],
                    1,
                )
                v_proj = (
                    found_pair_sums[1][0],
                    found_pair_sums[1][1],
                    1,
                )
                if base.verify_k_sum(
                    klaw, fixture, s_proj, v_proj, target_projective, ops
                ):
                    found_four = candidate
    total_snapshot = ops.snapshot()
    recovery_snapshot = {
        key: total_snapshot[key] - elimination_snapshot[key]
        for key in ("mul", "add", "total", "inversions")
    }
    return {
        "secret": secret,
        "common_gcd_degree": common_degree,
        "common_x": x0,
        "recovered": found_four,
        "ok": found_four is not None
        and sum(found_four) % fixture.r == secret,
        "elimination_ops": elimination_snapshot,
        "recovery_ops": recovery_snapshot,
        "query_ops": total_snapshot,
        "query_units": {
            "pair_sum_coordinates": len(pair_points),
            "pair_x_degree": len(pair_x),
            "translation_poly_degree": len(translation_poly) - 1,
        },
        "no_pair_map": True,
    }


def run_fixture(fixture: base.Fixture) -> dict:
    x_values = OPTIMIZED_X[fixture.key]
    rows, points, branches = build_factor_base(fixture, x_values)
    coverage = verify_four_coverage(rows, fixture.r)
    if not coverage["covers_all"]:
        raise AssertionError((fixture.key, coverage))
    klaw = base.recover_klaw(fixture)
    if klaw.mismatches or klaw.variation_mismatches:
        raise AssertionError((fixture.key, "K-law verification failed"))

    setup_ops = base.Ops(fixture.p)
    pair_points, pair_x, pair_poly, pair_branches = build_pair_coordinate_support(
        fixture,
        klaw,
        rows,
        points,
        branches,
        setup_ops,
    )
    # This branch map is coordinate support for the polynomial query; no pair
    # indices are stored.
    pair_branch_map = {
        x: ys for x, ys in zip(pair_x, pair_branches)
    }

    # Three blind targets per fixture, independent of the base rows.
    base_set = set(rows)
    targets = []
    for candidate in (
        fixture.r // 3,
        fixture.r // 2,
        fixture.r // 5,
        fixture.r - 3,
        fixture.r - 7,
        17,
        29,
    ):
        candidate %= fixture.r
        if candidate not in base_set and candidate not in targets:
            targets.append(candidate)
        if len(targets) == 3:
            break
    results = []
    for secret in targets:
        results.append(
            algebraic_query(
                fixture,
                klaw,
                rows,
                points,
                pair_branch_map,
                pair_points,
                pair_x,
                pair_poly,
                secret,
            )
        )
    worst = max(
        (row["query_ops"] for row in results),
        key=lambda row: row["total"],
    )
    setup_snapshot = setup_ops.snapshot()
    combined = {
        "mul": setup_snapshot["mul"] + worst["mul"],
        "add": setup_snapshot["add"] + worst["add"],
        "total": setup_snapshot["total"] + worst["total"],
        "inversions": setup_snapshot["inversions"] + worst["inversions"],
    }
    with_k_recovery = {
        "mul": klaw.recovery_ops.mul + combined["mul"],
        "add": klaw.recovery_ops.add + combined["add"],
        "total": klaw.recovery_ops.total + combined["total"],
        "inversions": klaw.recovery_ops.inversions + combined["inversions"],
    }
    return {
        "fixture": fixture.key,
        "p": fixture.p,
        "r": fixture.r,
        "sqrt_r": round(math.sqrt(fixture.r), 6),
        "py_optimized_x_count": len(x_values),
        "py_optimized_x": x_values,
        "base": {
            "rows": len(rows),
            "rows_list": rows,
            "four_sum_coverage": coverage,
        },
        "k_law": {
            "sparse_entries": sum(len(row) for row in klaw.rows),
            "recovery_ops": klaw.recovery_ops.snapshot(),
            "verified_pairs": klaw.checked_pairs,
            "mismatches": klaw.mismatches,
            "variation_mismatches": klaw.variation_mismatches,
        },
        "output_checks": {
            "state33": base.verify_state33(fixture),
            "label_values": base.verify_405_labels(fixture),
        },
        "pair_support": {
            "points": len(pair_points),
            "distinct_x": len(pair_x),
            "polynomial_degree": len(pair_poly) - 1,
            "branch_map_size": sum(len(v) for v in pair_branches),
        },
        "setup_ops": setup_snapshot,
        "targets": results,
        "worst_query_ops": worst,
        "setup_plus_worst_query": combined,
        "with_k_recovery": with_k_recovery,
        "beats_sqrt_by_query_units": len(pair_points) < math.sqrt(fixture.r),
        "beats_sqrt_by_charged_query": worst["total"] < math.sqrt(fixture.r),
        "beats_sqrt_by_setup_plus_query": combined["total"] < math.sqrt(fixture.r),
        "beats_sqrt_with_k_recovery": with_k_recovery["total"] < math.sqrt(fixture.r),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--json", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    # Keep the same canonical fixture directory as b8a4049.
    fixtures, _, _ = base.load_fixtures()
    report = {
        "schema": "s5-algebraic-m4-query-v1",
        "fixture_dir": os.path.relpath(
            base.FIXTURE_DIR, base.ROOT
        ),
        "fixtures": {
            key: run_fixture(fixtures[key])
            for key in ("p67", "p313", "p15")
        },
    }
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(
            json.dumps(report, indent=2, sort_keys=True) + "\n"
        )
    print(json.dumps(report, sort_keys=args.json))


if __name__ == "__main__":
    main()
