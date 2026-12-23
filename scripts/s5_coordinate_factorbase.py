#!/usr/bin/env python3
"""Exact coordinate-selected K-law factor-base prototype for the s5 axis.

The script uses only small-coordinate filtered rows, exact K-law tensor
recovery, algebraic rank-one summation, and affine complement membership.
It reports complete field-operation charges and compares the resulting
search work with sqrt(r).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable


ROOT = Path(__file__).resolve().parents[1]
CHAIR = ROOT.parent / "majorplayer-chair"
FIXTURE_DIR = CHAIR / "artifacts/finite-ring-tables-67-313-16693"


@dataclass(frozen=True)
class Fixture:
    key: str
    stem: str
    p: int
    r: int
    F: list[tuple[int, int, int]]
    dF: list[tuple[int, int, int]]
    lam: int
    omega_roots: list[int]
    eta: int
    stored_state: list[int]
    label_rows: dict
    coordinates: dict


class Ops:
    """Exact F_p operation counter under the stated bridge convention."""

    def __init__(self, p: int):
        self.p = p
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
        if x % self.p == 0:
            raise ZeroDivisionError("inverse of zero")
        # T(p-2) from the fixture convention: floor(log2(p-2)) + popcount(p-2) - 1.
        e = self.p - 2
        self.mul += e.bit_length() - 1 + e.bit_count() - 1
        self.inversions += 1
        return pow(x % self.p, e, self.p)

    @property
    def total(self) -> int:
        return self.mul + self.add

    def copy(self) -> "Ops":
        other = Ops(self.p)
        other.mul, other.add, other.inversions = self.mul, self.add, self.inversions
        return other

    def snapshot(self) -> dict[str, int]:
        return {
            "mul": self.mul,
            "add": self.add,
            "total": self.total,
            "inversions": self.inversions,
        }


def add_snapshot(a: Ops, b: Ops) -> dict[str, int]:
    return {
        "mul": a.mul + b.mul,
        "add": a.add + b.add,
        "total": a.total + b.total,
        "inversions": a.inversions + b.inversions,
    }


def max_snapshot(values: Iterable[dict[str, int]]) -> dict[str, int]:
    values = list(values)
    if not values:
        return {"mul": 0, "add": 0, "total": 0, "inversions": 0}
    return {
        key: max(value[key] for value in values)
        for key in ("mul", "add", "total", "inversions")
    }


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_fixtures() -> tuple[dict[str, Fixture], dict[str, str], dict]:
    if not FIXTURE_DIR.is_dir():
        raise SystemExit(f"fixture directory not found: {FIXTURE_DIR}")
    expected_hashes = {}
    for line in (FIXTURE_DIR / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        expected_hashes[name.strip()] = digest
    coordinates = json.loads((FIXTURE_DIR / "coordinates33.json").read_text())
    labels = json.loads((FIXTURE_DIR / "label_rows.json").read_text())["pairs"]
    specs = (
        ("p67", "67_73"),
        ("p313", "313_349"),
        ("p15", "16477_16693"),
    )
    fixtures: dict[str, Fixture] = {}
    for key, stem in specs:
        path = FIXTURE_DIR / f"table_{stem}.json"
        raw = json.loads(path.read_text())
        p, r = raw["p"], raw["r"]
        F = [tuple(x) for x in raw["F"]]
        dF = [tuple(x) for x in raw["dF"]]
        A, B, C = F[1]
        eta = (B**3 - A * C * C) * pow(A**3, p - 2, p) % p
        if eta not in (p - 2, p - 10):
            raise AssertionError((key, "unexpected cubic coefficient", eta))
        fixtures[key] = Fixture(
            key=key,
            stem=stem,
            p=p,
            r=r,
            F=F,
            dF=dF,
            lam=raw["lambda"],
            omega_roots=list(raw["omega_roots"]),
            eta=eta,
            stored_state=list(labels[key]["state"]),
            label_rows=labels[key],
            coordinates=coordinates,
        )
    return fixtures, expected_hashes, coordinates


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


def mat_vec_tensor(
    left: list[int], right: list[int]
) -> list[int]:
    return [x * y for x in left for y in right]


def outer3(u: tuple[int, int, int], v: tuple[int, int, int], p: int) -> list[int]:
    return [u[i] * v[j] % p for i in range(3) for j in range(3)]


def independent_vector_rows(rows: list[list[int]], p: int, need: int) -> tuple[list[int], list[int]]:
    """Return indices and a row echelon basis for at most `need` rows."""
    basis: list[list[int]] = []
    pivots: list[int] = []
    chosen: list[int] = []
    for idx, original in enumerate(rows):
        v = [x % p for x in original]
        for row, pivot in zip(basis, pivots):
            if v[pivot]:
                q = v[pivot]
                v = [(v[j] - q * row[j]) % p for j in range(len(v))]
        pivot = next((j for j, x in enumerate(v) if x), None)
        if pivot is None:
            continue
        inv = pow(v[pivot], p - 2, p)
        v = [x * inv % p for x in v]
        basis.append(v)
        pivots.append(pivot)
        chosen.append(idx)
        if len(chosen) == need:
            break
    if len(chosen) < need:
        raise ValueError("insufficient independent rows")
    return chosen, pivots


def solve_full_system(
    matrix: list[list[int]], rhs: list[list[int]], p: int, ops: Ops
) -> list[list[int]]:
    """Solve a full-rank square system with a counted Gauss-Jordan elimination."""
    n = len(matrix)
    width = n + len(rhs[0])
    aug = [[x % p for x in matrix[i]] + [x % p for x in rhs[i]] for i in range(n)]
    for col in range(n):
        pivot = next((i for i in range(col, n) if aug[i][col]), None)
        if pivot is None:
            raise ValueError("singular system")
        aug[col], aug[pivot] = aug[pivot], aug[col]
        inv = ops.inv(aug[col][col])
        aug[col] = [ops.m(x, inv) for x in aug[col]]
        for row in range(n):
            if row == col or not aug[row][col]:
                continue
            factor = aug[row][col]
            aug[row] = [
                ops.s(aug[row][j], ops.m(factor, aug[col][j]))
                for j in range(width)
            ]
    return [row[n:] for row in aug]


@dataclass
class KLaw:
    p: int
    rows: list[list[tuple[int, int]]]
    basis_indices: list[int]
    recovery_ops: Ops
    checked_pairs: int
    mismatches: int
    variation_mismatches: int


def dquad(
    point: tuple[int, int, int], variation: tuple[int, int, int], p: int
) -> list[int]:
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


def apply_k_rows_raw(
    rows: list[list[tuple[int, int]]],
    left: list[int],
    right: list[int],
    p: int,
) -> list[list[int]]:
    inp = [x * y % p for x in left for y in right]
    out = [
        sum(coeff * inp[j] for j, coeff in row) % p
        for row in rows
    ]
    return [out[0:3], out[3:6], out[6:9]]


def recover_klaw(fixture: Fixture) -> KLaw:
    p, r, F = fixture.p, fixture.r, fixture.F
    ops = Ops(p)
    qrows = [quad(F[i], p) for i in range(r)]
    basis_indices, _ = independent_vector_rows(qrows, p, 6)
    matrix: list[list[int]] = []
    rhs: list[list[int]] = []
    for a in basis_indices:
        va = qrows[a]
        for b in basis_indices:
            vb = qrows[b]
            matrix.append(mat_vec_tensor(va, vb))
            rhs.append(outer3(F[(a + b) % r], F[(a - b) % r], p))
    solution = solve_full_system(matrix, rhs, p, ops)
    # solution is 36-by-9 in input-tensor order; transpose to 9-by-36.
    kmat = [[solution[j][i] % p for j in range(36)] for i in range(9)]
    rows = [
        [(j, value) for j, value in enumerate(row) if value]
        for row in kmat
    ]

    # Exact basis proof plus deterministic sample verification.  p67/p313
    # are small enough to check exhaustively; p15 uses boundary + LCG samples.
    if r <= 349:
        pairs = ((a, b) for a in range(r) for b in range(r))
    else:
        seen = set()
        samples = []
        for a in (0, 1, 2, r - 1, r - 2):
            for b in (0, 1, 2, r - 1, r - 2):
                key = (a % r, b % r)
                if key not in seen:
                    seen.add(key)
                    samples.append(key)
        state = 123456789
        while len(samples) < 4096:
            state = (1103515245 * state + 12345) & 0x7FFFFFFF
            a = state % r
            state = (1103515245 * state + 12345) & 0x7FFFFFFF
            b = state % r
            if (a, b) not in seen:
                seen.add((a, b))
                samples.append((a, b))
        pairs = iter(samples)
    checked = 0
    mismatches = 0
    variation_mismatches = 0
    checked_pairs: list[tuple[int, int]] = []
    for a, b in pairs:
        inp = mat_vec_tensor(qrows[a], qrows[b])
        lhs = [
            sum(value * inp[j] for j, value in row) % p for row in rows
        ]
        want = outer3(F[(a + b) % r], F[(a - b) % r], p)
        mismatches += sum(x != y for x, y in zip(lhs, want))
        checked += 1
        checked_pairs.append((a, b))
    # The two separate first-variation identities use dV and K on one
    # differentiated argument.
    for a, b in checked_pairs:
        va = qrows[a]
        vb = qrows[b]
        dva = dquad(F[a], fixture.dF[a], p)
        dvb = dquad(F[b], fixture.dF[b], p)
        first = apply_k_rows_raw(rows, dva, vb, p)
        second = apply_k_rows_raw(rows, va, dvb, p)
        sum_point = F[(a + b) % r]
        diff_point = F[(a - b) % r]
        dsum = fixture.dF[(a + b) % r]
        ddiff = fixture.dF[(a - b) % r]
        want_first = [
            [
                (dsum[i] * diff_point[j] + sum_point[i] * ddiff[j]) % p
                for j in range(3)
            ]
            for i in range(3)
        ]
        want_second = [
            [
                (dsum[i] * diff_point[j] - sum_point[i] * ddiff[j]) % p
                for j in range(3)
            ]
            for i in range(3)
        ]
        variation_mismatches += sum(
            x != y
            for block, wanted in ((first, want_first), (second, want_second))
            for row, wanted_row in zip(block, wanted)
            for x, y in zip(row, wanted_row)
        )
    return KLaw(
        p,
        rows,
        basis_indices,
        ops,
        checked,
        mismatches,
        variation_mismatches,
    )


def k_tensor(klaw: KLaw, left: list[int], right: list[int], ops: Ops) -> list[list[int]]:
    p = klaw.p
    inp = [ops.m(x, y) for x in left for y in right]
    out = []
    for row in klaw.rows:
        acc = 0
        for j, coeff in row:
            term = inp[j] if coeff == 1 else ops.m(coeff, inp[j])
            acc = term if acc == 0 else ops.a(acc, term)
        out.append(acc)
    return [out[0:3], out[3:6], out[6:9]]


def projective_equal(
    u: tuple[int, int, int], v: tuple[int, int, int], ops: Ops
) -> bool:
    p = ops.p
    for i, j in ((0, 1), (0, 2), (1, 2)):
        lhs = ops.m(u[i], v[j])
        rhs = ops.m(u[j], v[i])
        if ops.s(lhs, rhs) % p:
            return False
    return True


def k_sum_point(
    klaw: KLaw, left: tuple[int, int, int], right: tuple[int, int, int], ops: Ops
) -> tuple[int, int, int]:
    """Recover F(a+b) projectively from K(V(a),V(b))."""
    p = klaw.p
    tensor = k_tensor(klaw, quad(left, p), quad(right, p), ops)
    # Exact rank-one resultant minors (2x2 minors around a nonzero pivot).
    pivot = next(
        ((i, j) for i in range(3) for j in range(3) if tensor[i][j]),
        None,
    )
    if pivot is None:
        raise ValueError("zero K tensor")
    i0, j0 = pivot
    for i in range(3):
        for j in range(3):
            if i == i0 or j == j0:
                continue
            lhs = ops.m(tensor[i0][j0], tensor[i][j])
            rhs = ops.m(tensor[i][j0], tensor[i0][j])
            if ops.s(lhs, rhs) % p:
                raise AssertionError("K-law tensor is not rank one")
    column = next(
        j for j in range(3) if any(tensor[i][j] for i in range(3))
    )
    return tuple(tensor[i][column] % p for i in range(3))


def normalize_point(
    point: tuple[int, int, int], ops: Ops
) -> tuple[int, int]:
    p = ops.p
    if point[2] % p == 0:
        raise ZeroDivisionError("point outside the C chart")
    inv = ops.inv(point[2])
    return ops.m(point[0], inv), ops.m(point[1], inv)


def neg_aff(point: tuple[int, int], ops: Ops) -> tuple[int, int]:
    p = ops.p
    return (-point[0]) % p, (-point[1]) % p


def add_aff(
    left: tuple[int, int],
    right: tuple[int, int],
    eta: int,
    ops: Ops,
) -> tuple[int, int] | None:
    """Exact group law on y^3 = eta*x^3 + x; None is the identity."""
    p = ops.p
    x1, y1 = left
    x2, y2 = right
    dx = ops.s(x2, x1)
    if dx == 0:
        if ops.a(y1, y2) == 0:
            return None
        if y1 == 0:
            return None
        num = ops.a(1, ops.m(ops.m(3, eta), ops.m(x1, x1)))
        den = ops.m(ops.m(3, y1), y1)
        slope = ops.m(num, ops.inv(den))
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


def sub_aff(
    left: tuple[int, int],
    right: tuple[int, int],
    eta: int,
    ops: Ops,
) -> tuple[int, int] | None:
    return add_aff(left, neg_aff(right, ops), eta, ops)


def coverage_sets(indices: list[int], r: int, m: int) -> tuple[set[int], int]:
    """Return m-fold index sums and the number of integer tuple tests."""
    if m == 1:
        return set(indices), len(indices)
    pair_sums = {(a + b) % r for a in indices for b in indices}
    work = len(indices) * len(indices)
    if m == 2:
        return pair_sums, work
    if m == 3:
        sums = {(s + c) % r for s in pair_sums for c in indices}
        return sums, work + len(pair_sums) * len(indices)
    if m == 4:
        sums = {(s + t) % r for s in pair_sums for t in pair_sums}
        return sums, work + len(pair_sums) * len(pair_sums)
    raise ValueError(m)


def select_factor_base(
    fixture: Fixture, m: int
) -> tuple[int, list[int], int, int]:
    """Smallest numeric threshold whose A/B/C union covers all m-sums."""
    r = fixture.r
    total_work = 0
    row_checks = 0
    for threshold in range(fixture.p):
        row_checks += r
        indices = [
            i
            for i, (A, B, C) in enumerate(fixture.F)
            if i != 0 and (A <= threshold or B <= threshold or C <= threshold)
        ]
        if not indices:
            continue
        sums, work = coverage_sets(indices, r, m)
        total_work += work
        if len(sums) == r:
            return threshold, indices, total_work, row_checks
    raise AssertionError("coordinate filter failed to cover all residues")


@dataclass
class PairEntry:
    point: tuple[int, int, int]
    left: int
    right: int


def build_base_setup(
    fixture: Fixture,
    base: list[int],
    ops: Ops,
) -> tuple[dict[tuple[int, int], int], list[tuple[int, int]], list[tuple[int, int, int]]]:
    point_to_index: dict[tuple[int, int], int] = {}
    affine: list[tuple[int, int]] = []
    for idx in base:
        xy = normalize_point(fixture.F[idx], ops)
        point_to_index[xy] = idx
        affine.append(xy)
    return point_to_index, affine, [fixture.F[idx] for idx in base]


def secret_targets(fixture: Fixture, base: list[int]) -> list[int]:
    base_set = set(base)
    candidates = []
    for value in (
        fixture.r // 3,
        fixture.r // 2,
        fixture.r // 5,
        fixture.r - 3,
        fixture.r - 7,
        fixture.r - 11,
        17,
        29,
    ):
        value %= fixture.r
        if value not in base_set and value not in candidates:
            candidates.append(value)
        if len(candidates) == 3:
            return candidates
    for value in range(fixture.r):
        if value not in base_set and value not in candidates:
            candidates.append(value)
            if len(candidates) == 3:
                return candidates
    raise AssertionError("could not choose three blind targets")


def verify_k_sum(
    klaw: KLaw,
    fixture: Fixture,
    left: tuple[int, int, int],
    right: tuple[int, int, int],
    target: tuple[int, int, int],
    ops: Ops,
) -> bool:
    summed = k_sum_point(klaw, left, right, ops)
    return projective_equal(summed, target, ops)


def solve_m2(
    fixture: Fixture,
    klaw: KLaw,
    base: list[int],
    threshold: int,
    targets: list[int],
    setup_ops: Ops,
) -> tuple[list[dict], dict]:
    p, eta = fixture.p, fixture.eta
    base_ops = Ops(p)
    point_to_index, affine, projective = build_base_setup(fixture, base, base_ops)
    affine_to_pos = {point: pos for pos, point in enumerate(affine)}
    results = []
    for secret in targets:
        ops = Ops(p)
        target_projective = fixture.F[secret]
        target_aff = normalize_point(target_projective, ops)
        found = None
        for pos, idx in enumerate(base):
            complement = sub_aff(target_aff, affine[pos], eta, ops)
            if complement is None:
                continue
            mate_pos = affine_to_pos.get(complement)
            if mate_pos is not None:
                mate = base[mate_pos]
                if verify_k_sum(
                    klaw,
                    fixture,
                    projective[pos],
                    projective[mate_pos],
                    target_projective,
                    ops,
                ):
                    found = [idx, mate]
                    break
        results.append(
            {
                "secret": secret,
                "recovered": found,
                "ok": found is not None and sum(found) % fixture.r == secret,
                "query_ops": ops.snapshot(),
            }
        )
    return results, {
        "base_entries": len(base),
        "setup_ops": base_ops.snapshot(),
        "membership_scans": len(base),
    }


def build_pair_map(
    fixture: Fixture,
    klaw: KLaw,
    base: list[int],
    ops: Ops,
) -> tuple[dict[tuple[int, int], PairEntry], int]:
    pair_map: dict[tuple[int, int], PairEntry] = {}
    entries = 0
    for i_pos, i in enumerate(base):
        for j_pos in range(i_pos, len(base)):
            j = base[j_pos]
            summed = k_sum_point(klaw, fixture.F[i], fixture.F[j], ops)
            key = normalize_point(summed, ops)
            entries += 1
            pair_map.setdefault(key, PairEntry(summed, i, j))
    return pair_map, entries


def solve_m3(
    fixture: Fixture,
    klaw: KLaw,
    base: list[int],
    targets: list[int],
    setup_ops: Ops,
) -> tuple[list[dict], dict]:
    p, eta = fixture.p, fixture.eta
    pair_ops = Ops(p)
    pair_map, entries = build_pair_map(fixture, klaw, base, pair_ops)
    results = []
    for secret in targets:
        ops = Ops(p)
        target = fixture.F[secret]
        target_aff = normalize_point(target, ops)
        found = None
        for pos, third in enumerate(base):
            third_aff = normalize_point(fixture.F[third], ops)
            complement = sub_aff(target_aff, third_aff, eta, ops)
            if complement is None:
                continue
            entry = pair_map.get(complement)
            if entry is None:
                continue
            if verify_k_sum(
                klaw,
                fixture,
                entry.point,
                fixture.F[third],
                target,
                ops,
            ):
                found = [entry.left, entry.right, third]
                break
        results.append(
            {
                "secret": secret,
                "recovered": found,
                "ok": found is not None and sum(found) % fixture.r == secret,
                "query_ops": ops.snapshot(),
            }
        )
    return results, {
        "base_entries": len(base),
        "pair_map_entries": len(pair_map),
        "pair_sum_candidates": entries,
        "pair_map_build_ops": pair_ops.snapshot(),
    }


def solve_m4(
    fixture: Fixture,
    klaw: KLaw,
    base: list[int],
    targets: list[int],
    setup_ops: Ops,
) -> tuple[list[dict], dict]:
    p, eta = fixture.p, fixture.eta
    pair_ops = Ops(p)
    pair_map, entries = build_pair_map(fixture, klaw, base, pair_ops)
    pair_items = list(pair_map.items())
    results = []
    for secret in targets:
        ops = Ops(p)
        target = fixture.F[secret]
        target_aff = normalize_point(target, ops)
        found = None
        for key, entry in pair_items:
            comp_aff = sub_aff(target_aff, normalize_point(entry.point, ops), eta, ops)
            if comp_aff is None:
                continue
            other = pair_map.get(comp_aff)
            if other is None:
                continue
            if verify_k_sum(
                klaw,
                fixture,
                entry.point,
                other.point,
                target,
                ops,
            ):
                found = [entry.left, entry.right, other.left, other.right]
                break
        results.append(
            {
                "secret": secret,
                "recovered": found,
                "ok": found is not None and sum(found) % fixture.r == secret,
                "query_ops": ops.snapshot(),
            }
        )
    return results, {
        "base_entries": len(base),
        "pair_map_entries": len(pair_map),
        "pair_sum_candidates": entries,
        "pair_map_build_ops": pair_ops.snapshot(),
    }


def verify_state33(fixture: Fixture) -> dict:
    coords = fixture.coordinates
    r, p = fixture.r, fixture.p
    lam = fixture.lam
    omega = fixture.omega_roots[0]
    W = [
        [fixture.F[x][c] for x in range(r)] for c in range(3)
    ] + [
        [fixture.dF[x][c] for x in range(r)] for c in range(3)
    ]
    state = []
    for entry in coords["inner_specs"]:
        total = 0
        for scale, (i, j, k) in entry:
            value = 0
            for x in range(1, (r - 1) // 2 + 1):
                value = (
                    value
                    + W[i][x]
                    * W[j][(omega * x) % r]
                    * W[k][(omega * omega * x) % r]
                ) % p
            total = (total + scale * value) % p
        total = 2 * total % p
        if len(state) == 3:
            total = (total + 1) % p
        state.append(total)
    for entry in coords["outer_specs"]:
        i, (j, k, l) = entry
        value = 0
        for x in range(1, (r - 1) // 2 + 1):
            value = (
                value
                + W[i][(lam * x) % r] * W[j][x] * W[k][x] * W[l][x]
            ) % p
        total = 2 * value % p
        if entry in ([2, [2, 2, 2]], [4, [2, 2, 2]]):
            total = (total + 1) % p
        state.append(total)
    mismatches = sum(x != y for x, y in zip(state, fixture.stored_state))
    return {
        "state_coordinates": len(state),
        "state_mismatches": mismatches,
        "omega": omega,
    }


def verify_405_labels(fixture: Fixture) -> dict:
    """Check the three 405 label projections stored with the fixture."""
    p = fixture.p
    inv2 = (p + 1) // 2
    state = fixture.stored_state
    checked = 0
    matches = 0
    for row, actual in zip(
        fixture.label_rows["label_rows_on_33_linearized_at_state"],
        fixture.label_rows["actual_candidate_label_values"],
    ):
        out = [0, 0]
        for (a, b), value in zip(row["coeffs_33"], state):
            out[0] = (out[0] + a * value) % p
            out[1] = (out[1] + b * value) % p
        out = [out[0] * inv2 % p, out[1] * inv2 % p]
        checked += 1
        matches += out == actual["value"]
    return {
        "label_values_checked": checked,
        "label_values_matches": matches,
        "label_projection_scale": "1/2 from the stored 33->405 bilinear map",
    }


def run_fixture(fixture: Fixture) -> dict:
    # Injective projective row map.
    projective_rows = {}
    direct_rows = set()
    for idx, (A, B, C) in enumerate(fixture.F):
        direct_rows.add((A, B))
        inv_c = pow(C, fixture.p - 2, fixture.p)
        projective_rows[(A * inv_c % fixture.p, B * inv_c % fixture.p)] = idx
    row_map_injective = len(projective_rows) == fixture.r
    klaw = recover_klaw(fixture)
    mutated_rows = [row[:] for row in klaw.rows]
    for row in mutated_rows:
        if row:
            j, coeff = row[0]
            row[0] = (j, (coeff + 1) % fixture.p)
            break
    mutated = KLaw(
        klaw.p,
        mutated_rows,
        klaw.basis_indices,
        Ops(fixture.p),
        klaw.checked_pairs,
        klaw.mismatches,
        klaw.variation_mismatches,
    )
    try:
        mutated_sum = k_sum_point(
            mutated, fixture.F[1], fixture.F[1], Ops(fixture.p)
        )
        negative_control = not projective_equal(
            mutated_sum, fixture.F[2], Ops(fixture.p)
        )
    except AssertionError:
        negative_control = True

    state_check = verify_state33(fixture)
    label_check = verify_405_labels(fixture)
    sqrt_r = math.sqrt(fixture.r)

    result = {
        "fixture": fixture.key,
        "p": fixture.p,
        "r": fixture.r,
        "sqrt_r": round(sqrt_r, 6),
        "direct_AB_row_map_injective": len(direct_rows) == fixture.r,
        "projective_xy_row_map_injective": row_map_injective,
        "k_law": {
            "basis_rows": klaw.basis_indices,
            "sparse_entries": sum(len(row) for row in klaw.rows),
            "recovery_ops": klaw.recovery_ops.snapshot(),
            "verified_pairs": klaw.checked_pairs,
            "verification_mismatches": klaw.mismatches,
            "variation_mismatches": klaw.variation_mismatches,
            "verification_scope": (
                "all pairs" if fixture.r <= 349 else "boundary plus 4096 LCG pairs"
            ),
            "rank_one_minors_checked_per_sum": 4,
        },
        "output_checks": {
            "state33": state_check,
            "label_values": label_check,
            "full_405_vector_at_p15": "skipped: O(r^2) direct vector not materialized",
        },
        "negative_controls": {
            "perturbed_k_coefficient_rejected": negative_control,
        },
        "modes": {},
    }

    # Keep the common sweep bounded: the verifier can trim for interactive use.
    for m in (2, 3, 4):
        threshold, base, coverage_work, row_checks = select_factor_base(fixture, m)
        targets = secret_targets(fixture, base)
        setup_ops = Ops(fixture.p)
        if m == 2:
            solved, extra = solve_m2(
                fixture, klaw, base, threshold, targets, setup_ops
            )
        elif m == 3:
            solved, extra = solve_m3(
                fixture, klaw, base, targets, setup_ops
            )
        else:
            solved, extra = solve_m4(
                fixture, klaw, base, targets, setup_ops
            )
        query_snapshots = [row["query_ops"] for row in solved]
        worst_query = max_snapshot(query_snapshots)
        setup_snapshot = extra.get(
            "pair_map_build_ops", extra.get("setup_ops", {"mul": 0, "add": 0, "total": 0, "inversions": 0})
        )
        charged = {
            "setup_mul": setup_snapshot["mul"],
            "setup_add": setup_snapshot["add"],
            "setup_total": setup_snapshot["total"],
            "worst_query_mul": worst_query["mul"],
            "worst_query_add": worst_query["add"],
            "worst_query_total": worst_query["total"],
            "one_query_mul": setup_snapshot["mul"] + worst_query["mul"],
            "one_query_add": setup_snapshot["add"] + worst_query["add"],
            "one_query_total": setup_snapshot["total"] + worst_query["total"],
            "with_k_recovery_mul": klaw.recovery_ops.mul + setup_snapshot["mul"] + worst_query["mul"],
            "with_k_recovery_add": klaw.recovery_ops.add + setup_snapshot["add"] + worst_query["add"],
            "with_k_recovery_total": klaw.recovery_ops.total + setup_snapshot["total"] + worst_query["total"],
        }
        query_units = (
            len(base)
            if m == 2
            else len(base) * (len(base) + 1) // 2
        )
        result["modes"][str(m)] = {
            "threshold": threshold,
            "base_size": len(base),
            "base_indices": base,
            "coverage_all_residues": True,
            "coverage_integer_work": coverage_work,
            "threshold_search_row_checks": row_checks,
            "table_rows_scanned": fixture.r,
            "query_units": query_units,
            "beats_sqrt_by_units": query_units < sqrt_r,
            "charged": charged,
            "beats_sqrt_by_one_query_total": charged["one_query_total"] < sqrt_r,
            "beats_sqrt_with_k_recovery": charged["with_k_recovery_total"] < sqrt_r,
            "targets": solved,
            **extra,
        }
    return result


def main() -> None:
    global FIXTURE_DIR
    parser = argparse.ArgumentParser()
    parser.add_argument("--fixtures", type=Path, default=FIXTURE_DIR)
    parser.add_argument("--keys", nargs="*", default=["p67", "p313", "p15"])
    parser.add_argument("--json", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    FIXTURE_DIR = args.fixtures
    fixtures, hashes, _ = load_fixtures()
    required = {
        f"table_{fixtures[key].stem}.json" for key in args.keys
    } | {"coordinates33.json", "label_rows.json"}
    hash_checks = {
        name: (sha256(FIXTURE_DIR / name) == hashes[name])
        if name in hashes
        else None
        for name in sorted(required)
    }
    if any(value is False for value in hash_checks.values()):
        raise AssertionError(hash_checks)
    report = {
        "schema": "s5-coordinate-factorbase-v1",
        "fixture_dir": os.path.relpath(FIXTURE_DIR, ROOT),
        "hash_checks": hash_checks,
        "fixtures": {
            key: run_fixture(fixtures[key]) for key in args.keys
        },
    }
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps(report, sort_keys=True if args.json else False))


if __name__ == "__main__":
    main()
