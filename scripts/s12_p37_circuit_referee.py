#!/usr/bin/env python3
"""Independent referee for gln-scout's p37/r31 orbit circuit (a2228dd)."""

from __future__ import annotations

import argparse
import collections
import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_INSTANCE = ROOT / "reports/s12-p37-referee-instance.json"
PUBLIC_FIXTURE = {
    "p": 37,
    "A": 5,
    "B": 11,
    "P": [0, 14],
    "r": 31,
    "public_t": 12,
}
PRODUCTION_P37_L = [[1, 0], [0, 1], [5, 6], [6, 26]]
# GL2-normalization of the p67 forms (L0,L1) to the first two axes.
P67_L = [[1, 0], [0, 1], [7, 60], [60, 66]]


def quad(x: list[int], p: int) -> list[int]:
    return [
        x[2] * x[2] % p,
        x[1] * x[2] % p,
        x[1] * x[1] % p,
        x[0] * x[2] % p,
        x[0] * x[1] % p,
        x[0] * x[0] % p,
    ]


def dquad(x: list[int], dx: list[int], p: int) -> list[int]:
    return [
        2 * x[2] * dx[2] % p,
        (dx[1] * x[2] + x[1] * dx[2]) % p,
        2 * x[1] * dx[1] % p,
        (dx[0] * x[2] + x[0] * dx[2]) % p,
        (dx[0] * x[1] + x[0] * dx[1]) % p,
        2 * x[0] * dx[0] % p,
    ]


def contract(K: list, u: list[int], v: list[int], p: int) -> list[int]:
    return [
        sum(
            K[k][i][j] * u[i] * v[j]
            for i in range(6)
            for j in range(6)
        )
        % p
        for k in range(9)
    ]


def verify_K_laws(instance: dict) -> dict:
    p, r = instance["p"], instance["r"]
    F, D, K = instance["F"], instance["dF"], instance["K"]
    value = first = second = 0
    for a in range(r):
        fa, da = F[a], D[a]
        for b in range(r):
            fb, db = F[b], D[b]
            want = [
                F[(a + b) % r][i] * F[(a - b) % r][j] % p
                for i in range(3)
                for j in range(3)
            ]
            assert contract(K, quad(fa, p), quad(fb, p), p) == want
            minus = (a - b) % r
            plus = (a + b) % r
            lhs = contract(K, dquad(fa, da, p), quad(fb, p), p)
            rhs = [
                (
                    D[plus][i] * F[minus][j]
                    + F[plus][i] * D[minus][j]
                )
                % p
                for i in range(3)
                for j in range(3)
            ]
            assert lhs == rhs
            value += 1
            first += 1
            lhs = contract(K, quad(fa, p), dquad(fb, db, p), p)
            rhs = [
                (
                    D[plus][i] * F[minus][j]
                    - F[plus][i] * D[minus][j]
                )
                % p
                for i in range(3)
                for j in range(3)
            ]
            assert lhs == rhs
            second += 1
    return {
        "K_value_pairs": value,
        "K_first_variation_pairs": first,
        "K_second_variation_pairs": second,
        "all_pass": True,
    }


def reconstruct_from_public_curve(instance: dict) -> dict:
    import importlib.util

    path = ROOT / "artifacts/prime-field-formal-source/check_formal.py"
    spec = importlib.util.spec_from_file_location("check_formal_referee", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    F, D = module.frames(
        PUBLIC_FIXTURE["p"],
        PUBLIC_FIXTURE["A"],
        PUBLIC_FIXTURE["B"],
        tuple(PUBLIC_FIXTURE["P"]),
        PUBLIC_FIXTURE["r"],
    )
    F = [list(map(int, row)) for row in F]
    D = [list(map(int, row)) for row in D]
    return {
        "F_mismatches": sum(
            F[i] != instance["F"][i] for i in range(instance["r"])
        ),
        "dF_mismatches": sum(
            D[i] != instance["dF"][i] for i in range(instance["r"])
        ),
        "secret_t_used": False,
    }


def solve_mod(rows: list[list[int]], rhs: list[list[int]], p: int) -> tuple[int, list]:
    a = [row[:] + [rhs[i][0]] for i, row in enumerate(rows)]
    m, n = len(a), len(rows[0])
    rank = 0
    for col in range(n):
        pivot = next((i for i in range(rank, m) if a[i][col]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        inv = pow(a[rank][col], -1, p)
        a[rank] = [x * inv % p for x in a[rank]]
        for i in range(m):
            if i != rank and a[i][col]:
                factor = a[i][col]
                a[i] = [
                    (a[i][j] - factor * a[rank][j]) % p
                    for j in range(n + 1)
                ]
        rank += 1
        if rank == m:
            break
    for i in range(rank, m):
        assert not any(a[i][:n]) and a[i][n] == 0
    solution = [a[i][n] for i in range(n)] if rank == n else None
    return rank, solution


def reconstruct_K(instance: dict) -> dict:
    p, r, F = instance["p"], instance["r"], instance["F"]
    rows = []
    targets = [[] for _ in range(9)]
    for a in range(r):
        for b in range(r):
            u, v = quad(F[a], p), quad(F[b], p)
            rows.append([x * y % p for x in u for y in v])
            plus, minus = F[(a + b) % r], F[(a - b) % r]
            for i in range(3):
                for j in range(3):
                    targets[3 * i + j].append(plus[i] * minus[j] % p)
    ranks = []
    mismatch = 0
    for out in range(9):
        rank, solution = solve_mod(
            rows, [[value] for value in targets[out]], p
        )
        ranks.append(rank)
        assert solution is not None
        for i in range(6):
            for j in range(6):
                mismatch += int(
                    solution[6 * i + j] != instance["K"][out][i][j]
                )
    return {"ranks": ranks, "mismatches": mismatch}


def signed_stabilizer(L: list[list[int]], r: int) -> list[tuple[int, int, int, int]]:
    images = [
        (sign * row[0] % r, sign * row[1] % r)
        for row in L
        for sign in (1, -1)
    ]
    images = list(dict.fromkeys(images))
    result = []
    for a, b in images:
        for c, d in images:
            if (a * d - b * c) % r == 0:
                continue
            ok = True
            for u, v in L:
                image = ((u * a + v * c) % r, (u * b + v * d) % r)
                if image not in images:
                    ok = False
                    break
            if ok:
                result.append((a, b, c, d))
    return sorted(set(result))


def point_action(M: tuple[int, int, int, int], point: tuple[int, int], r: int):
    a, b, c, d = M
    s, t = point
    return ((a * s + b * t) % r, (c * s + d * t) % r)


def orbit_partition(
    matrices: list[tuple[int, int, int, int]], r: int
) -> list[tuple[tuple[int, int], set[tuple[int, int]]]]:
    seen = set()
    result = []
    for s in range(r):
        for t in range(r):
            if (s, t) in seen:
                continue
            orbit = {point_action(M, (s, t), r) for M in matrices}
            seen |= orbit
            result.append(((s, t), orbit))
    return result


def output_rows(
    matrices: list[tuple[int, int, int, int]],
    L: list[list[int]],
    r: int,
) -> tuple[list[dict[int, int]], list[int]]:
    signed_maps = []
    for M in matrices:
        a, b, c, d = M
        factors = []
        for u, v in L:
            image = ((u * a + v * c) % r, (u * b + v * d) % r)
            factors.append(
                next(
                    (j, sign)
                    for j, row in enumerate(L)
                    for sign in (1, -1)
                    if image == (sign * row[0] % r, sign * row[1] % r)
                )
            )
        signed_maps.append(factors)

    def component_sign(component: int, varied: bool, sign: int) -> int:
        if sign == 1:
            return 1
        if varied:
            return -1 if component == 2 else 1
        return -1 if component in (0, 1) else 1

    maps = []
    for factors in signed_maps:
        source = [0] * 405
        sign_of = [1] * 405
        for dest in range(405):
            channel, coordinate = divmod(dest, 81)
            digits = [
                (coordinate // 3**k) % 3 for k in range(4)
            ]
            source_digits = [0] * 4
            sign = 1
            for i, (j, reflection) in enumerate(factors):
                source_digits[j] = digits[i]
                sign *= component_sign(
                    digits[i], channel == i + 1, reflection
                )
            source_channel = (
                0
                if channel == 0
                else factors[channel - 1][0] + 1
            )
            source_coordinate = sum(
                source_digits[k] * 3**k for k in range(4)
            )
            source[dest] = source_channel * 81 + source_coordinate
            sign_of[dest] = sign
        maps.append((source, sign_of))

    rows = []
    for dest in range(405):
        counts: collections.Counter[int] = collections.Counter()
        for source, signs in maps:
            counts[source[dest]] += signs[dest]
        rows.append({key: value for key, value in counts.items() if value})

    half_rows = []
    dest_to_half = []
    for row in rows:
        if not row:
            dest_to_half.append(-1)
            continue
        assert all(value % 2 == 0 for value in row.values())
        half = tuple(sorted((key, value // 2) for key, value in row.items()))
        if half not in half_rows:
            half_rows.append(half)
        dest_to_half.append(half_rows.index(half))
    return half_rows, dest_to_half


def tensor_at(
    F: list[list[int]],
    D: list[list[int]],
    L: list[list[int]],
    r: int,
    p: int,
    point: tuple[int, int],
) -> list[int]:
    s, t = point
    positions = [
        s,
        t,
        (L[2][0] * s + L[2][1] * t) % r,
        (L[3][0] * s + L[3][1] * t) % r,
    ]
    out = []
    for channel in range(5):
        vectors = [
            D[positions[k]] if channel == k + 1 else F[positions[k]]
            for k in range(4)
        ]
        for coordinate in range(81):
            digits = [
                (coordinate // 3**k) % 3 for k in range(4)
            ]
            value = 1
            for k in range(4):
                value = value * vectors[k][digits[k]] % p
            out.append(value)
    return out


def sparse_rank(rows: list[tuple[tuple[int, int], ...]], p: int) -> int:
    basis: dict[int, dict[int, int]] = {}
    for row in rows:
        reduced = {key: value % p for key, value in row if value % p}
        while reduced:
            pivot = min(reduced)
            if pivot not in basis:
                inv = pow(reduced[pivot], -1, p)
                basis[pivot] = {
                    key: value * inv % p for key, value in reduced.items()
                }
                break
            factor = reduced[pivot]
            for key, value in basis[pivot].items():
                reduced[key] = (reduced.get(key, 0) - factor * value) % p
                if not reduced[key]:
                    del reduced[key]
    return len(basis)


def regime_summary(L: list[list[int]], r: int) -> dict:
    matrices = signed_stabilizer(L, r)
    orbits = orbit_partition(matrices, r)
    sizes = collections.Counter(len(orbit) for _, orbit in orbits)
    return {
        "signed_stabilizer_order": len(matrices),
        "orbit_count": len(orbits),
        "orbit_sizes": {
            str(size): count for size, count in sorted(sizes.items())
        },
    }


def generation_cost(instance: dict) -> dict:
    p, K = instance["p"], instance["K"]

    def kcost(j: int) -> tuple[int, int]:
        m = a = 0
        for k in range(j, j + 9, 3):
            terms = [
                value % p
                for row in K[k]
                for value in row
                if value % p
            ]
            m += len(terms) + sum(value != 1 for value in terms)
            a += max(0, len(terms) - 1)
        return m, a

    reported_m = reported_a = 0
    for _ in range(2):
        reported_m += 18
        reported_a += 6
    for n in range(2, 31):
        km, ka = kcost(2 if n % 2 == 0 else 0)
        reported_m += 2 * km
        reported_a += 2 * ka
        if n % 2:
            reported_m += 3
            reported_a += 1
        reported_m += 18
        reported_a += 6

    # Same K-action convention, but execute both odd-row normalizations:
    # f = c0*f_raw and d = c0*(d_raw - z*f).
    actual_m = 36
    actual_a = 12
    for n in range(2, 31):
        km, ka = kcost(2 if n % 2 == 0 else 0)
        actual_m += 2 * km
        actual_a += 2 * ka
        if n % 2:
            actual_m += 9
            actual_a += 3
        actual_m += 18
        actual_a += 6
    return {
        "reported": reported_m + reported_a,
        "reported_M": reported_m,
        "reported_A": reported_a,
        "recomputed": actual_m + actual_a,
        "recomputed_M": actual_m,
        "recomputed_A": actual_a,
    }


def execute_generation(instance: dict) -> dict:
    """Run the seed recurrence independently and verify every generated row."""

    p, r = instance["p"], instance["r"]
    K, F, D = instance["K"], instance["F"], instance["dF"]
    c0 = pow(F[1][0], -1, p)
    unit = [0, 1, 0, 0, 0, 0]  # gln quadratic order: x1*x2
    d0 = [
        -c0 * value % p
        for value in contract(K, unit, quad(F[1], p), p)[::3]
    ]
    z = (D[1][0] - d0[0]) * pow(c0 * F[1][0] % p, -1, p) % p
    frames = [F[0][:], F[1][:]]
    derivs = [D[0][:], D[1][:]]
    for n in range(2, r):
        a, b = (n + 1) // 2, n // 2
        offset = 0 if n % 2 else 2
        f = contract(
            K, quad(frames[a], p), quad(frames[b], p), p
        )[offset::3]
        d = contract(
            K,
            dquad(frames[a], derivs[a], p),
            quad(frames[b], p),
            p,
        )[offset::3]
        if n % 2:
            f = [c0 * value % p for value in f]
            d = [
                c0 * (value - z * scaled) % p
                for value, scaled in zip(d, f)
            ]
        frames.append(f)
        derivs.append(d)
    f_mismatch = sum(frames[i] != F[i] for i in range(r))
    d_mismatch = sum(derivs[i] != D[i] for i in range(r))
    assert not f_mismatch and not d_mismatch
    return {
        "c0": c0,
        "z": z,
        "F_mismatches": f_mismatch,
        "dF_mismatches": d_mismatch,
        "verified": True,
    }


def run(instance_path: Path) -> dict:
    raw = instance_path.read_bytes()
    instance = json.loads(raw)
    p, r = instance["p"], instance["r"]
    L, F, D, K = instance["L"], instance["F"], instance["dF"], instance["K"]
    assert (p, r) == (PUBLIC_FIXTURE["p"], PUBLIC_FIXTURE["r"])
    dets = [
        (L[i][0] * L[j][1] - L[i][1] * L[j][0]) % r
        for i in range(4)
        for j in range(i + 1, 4)
    ]
    assert all(dets)

    public = reconstruct_from_public_curve(instance)
    assert not public["F_mismatches"]
    assert not public["dF_mismatches"]
    k_unique = reconstruct_K(instance)
    assert all(rank == 36 for rank in k_unique["ranks"])
    assert not k_unique["mismatches"]
    laws = verify_K_laws(instance)

    matrices = signed_stabilizer(L, r)
    orbits = orbit_partition(matrices, r)
    size_counts = collections.Counter(len(orbit) for _, orbit in orbits)
    assert size_counts == {1: 1, 4: 30, 8: 105}
    assert len(matrices) == 8

    half_rows, dest_to_half = output_rows(matrices, L, r)
    used_sources = {source for row in half_rows for source, _ in row}
    channel_counts = dict(
        sorted(
            collections.Counter(source // 81 for source in used_sources).items()
        )
    )
    assert len(half_rows) == 79 and len(used_sources) == 197
    assert sparse_rank(half_rows, p) == 55

    direct = [0] * 405
    for s in range(r):
        for t in range(r):
            here = tensor_at(F, D, L, r, p, (s, t))
            direct = [(x + y) % p for x, y in zip(direct, here)]

    origin = [0] * 405
    origin[80] = 1
    for channel in range(1, 5):
        digits = [2, 2, 2, 2]
        digits[channel - 1] = 1
        origin[channel * 81 + sum(digits[k] * 3**k for k in range(4))] = 1

    acc8 = [0] * 79
    acc4 = [0] * 79
    for rep, orbit in orbits:
        if len(orbit) == 1:
            continue
        tensor = tensor_at(F, D, L, r, p, rep)
        acc = acc8 if len(orbit) == 8 else acc4
        for index, row in enumerate(half_rows):
            acc[index] = (
                acc[index]
                + sum(coefficient * tensor[source] for source, coefficient in row)
            ) % p
    reconstructed = [
        (
            origin[dest]
            if half < 0
            else (2 * acc8[half] + acc4[half] + origin[dest]) % p
        )
        for dest, half in enumerate(dest_to_half)
    ]
    assert reconstructed == direct

    combine_a = sum(
        sum({1: 0, 2: 1, 4: 2}[abs(value)] for _, value in row)
        + max(0, len(row) - 1)
        + 1
        for row in half_rows
    )
    pair_m = 9 * 2 * 5
    per_rep_m = pair_m + len(used_sources)
    assert per_rep_m == 287
    assert combine_a == 313
    orbit_m = 135 * per_rep_m
    orbit_a = 135 * combine_a
    readout_a = 2 * 79 + 5
    generation = generation_cost(instance)
    generation_execution = execute_generation(instance)
    reported_orbit_total = (
        generation["reported"] + orbit_m + orbit_a + readout_a
    )
    corrected_total = (
        generation["recomputed"] + orbit_m + orbit_a + readout_a
    )
    assert reported_orbit_total == 86451
    assert corrected_total == 86563

    public_pairs = sum(len(row) for row in half_rows)
    public_words = 2 * public_pairs + len(dest_to_half)
    field_registers = 31 * 3 * 2 + 31 * 6 * 2 + 197 + 79 * 2 + 405
    assert public_words == 983
    assert field_registers == 1318

    direct_m = 961 * 459
    direct_a = 961 * 405
    reported_direct = generation["reported"] + direct_m + direct_a
    corrected_direct = generation["recomputed"] + direct_m + direct_a
    assert reported_direct == 835592
    assert corrected_direct == 835704
    p37_production = regime_summary(PRODUCTION_P37_L, PUBLIC_FIXTURE["r"])
    p67_target = regime_summary(P67_L, 73)
    assert p37_production["signed_stabilizer_order"] == 24
    assert p37_production["orbit_count"] == 51
    assert p67_target["signed_stabilizer_order"] == 8
    assert p67_target["orbit_count"] == 667

    return {
        "task": "s12-p37-circuit-referee",
        "source_commit": "a2228dde5ebe7d272a2899c806d55638c5b6083a",
        "instance_path": str(instance_path.relative_to(ROOT)),
        "instance_sha256": hashlib.sha256(raw).hexdigest(),
        "public_fixture": PUBLIC_FIXTURE,
        "public_reconstruction": public,
        "K_uniqueness": k_unique,
        "algebra": {
            **laws,
            "linear_form_determinants": dets,
            "stabilizer_order": len(matrices),
            "orbit_count": len(orbits),
            "orbit_sizes": {
                str(size): count for size, count in sorted(size_counts.items())
            },
            "half_rows": len(half_rows),
            "used_sources": len(used_sources),
            "source_channel_counts": channel_counts,
            "projection_rank": sparse_rank(half_rows, p),
            "direct_outputs": len(direct),
            "orbit_output_mismatches": sum(
                x != y for x, y in zip(reconstructed, direct)
            ),
            "output_exact": reconstructed == direct,
            "all_pass": True,
        },
        "charges": {
            "reported_generation": generation["reported"],
            "generation_recomputed": generation["recomputed"],
            "generation_execution": generation_execution,
            "generation_delta": generation["recomputed"] - generation["reported"],
            "orbit_T_M_per_rep": per_rep_m,
            "orbit_M": orbit_m,
            "orbit_combine_A_per_rep": combine_a,
            "orbit_A": orbit_a,
            "readout_A": readout_a,
            "reported_total": reported_orbit_total,
            "corrected_total": corrected_total,
            "reported_direct": reported_direct,
            "corrected_direct": corrected_direct,
            "reported_speedup_vs_direct": round(
                reported_direct / reported_orbit_total, 3
            ),
            "corrected_speedup_vs_direct": round(
                corrected_direct / corrected_total, 3
            ),
            "public_words_reported": 810,
            "public_words_recomputed": public_words,
            "field_registers_reported": 1245,
            "field_registers_recomputed": field_registers,
            "scope": (
                "Generation delta is for the same supplied K-action convention "
                "with all three derivative coordinates normalized; "
                "normalization constants are treated as public/precomputed."
            ),
        },
        "comparison": {
            "p67_reference": 253538,
            "reported_ratio": round(253538 / reported_orbit_total, 3),
            "corrected_ratio": round(253538 / corrected_total, 3),
            "same_instance": False,
        },
        "scope_comparison": {
            "reported_p37_forms": L,
            "reported_p37_regime": {
                "signed_stabilizer_order": len(matrices),
                "orbit_count": len(orbits),
                "orbit_sizes": {
                    str(size): count
                    for size, count in sorted(size_counts.items())
                },
            },
            "advisor_p37_forms": PRODUCTION_P37_L,
            "advisor_p37_regime": p37_production,
            "p67_forms": P67_L,
            "p67_regime": p67_target,
        },
        "lift_to_p67": {
            "safe_without_new_projection": False,
            "reasons": [
                "The p37 circuit uses a uniform full-period 31x31 sum; "
                "p67 uses the nonuniform N=128/196-pattern target.",
                "The signed stabilizer size matches eight, but the p67 orbit "
                "count is 667 (666 nonzero) rather than 136, so the charge "
                "does not transfer.",
                "The instance uses L=((1,0),(0,1),(5,10),(21,5)); the "
                "advisor's p37 production forms have stabilizer order 24 and "
                "51 orbits, so this is not that production target."
            ],
        },
        "verdict": (
            "Verified algebra, orbit count, 79-row/55-rank projection and "
            "405-output equality. Refuted as an exact 86,451-gate/1,245-word/"
            "810-public-word receipt: the matching recurrence costs 5,400 "
            "gates (86,563 total), and the implemented shared-row table needs "
            "1,318 field registers and 983 public words. The p37 result is "
            "not by itself a p67 reduction."
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--instance", type=Path, default=DEFAULT_INSTANCE)
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()
    result = run(args.instance)
    text = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.json_out:
        args.json_out.write_text(text)
    print(text)


if __name__ == "__main__":
    main()
