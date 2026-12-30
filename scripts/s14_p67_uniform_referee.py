#!/usr/bin/env python3
"""Independent referee for gln-scout 7284c73 p67 uniform/boundary claims."""

from __future__ import annotations

import argparse
import collections
import hashlib
import json
import re
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_INSTANCE = ROOT / "reports/s14-p67-referee-instance.json"
P = 67
R = 73
N = 128
UNITS = (1, 6, 19, 25, 48, 54, 67)
K_CTX_CANDIDATES = (
    Path("/tmp/advisor-k-law-complete-package/context/K-LAW-ORDERED-DEPTH-CONTEXT.md"),
    ROOT
    / ".workflow-probes/advisor-k-law-complete-package/context/"
    "K-LAW-ORDERED-DEPTH-CONTEXT.md",
    ROOT / "artifacts/advisor-context/K-LAW-ORDERED-DEPTH-CONTEXT.md",
)
K_CTX = next((path for path in K_CTX_CANDIDATES if path.exists()), K_CTX_CANDIDATES[0])
ONELEG_CANDIDATES = (
    Path("/tmp/one-leg-extraction/outputs.tsv"),
    ROOT / ".workflow-probes/one-leg-extraction/outputs.tsv",
)
ONELEG_OUTPUTS = next(
    (path for path in ONELEG_CANDIDATES if path.exists()), ONELEG_CANDIDATES[0]
)


def parse_K() -> tuple[list, str]:
    raw = K_CTX.read_bytes()
    text = raw.decode()
    rows = re.findall(r"row 3\*\d\+\d = \d+: (.+)", text)
    result = [
        [tuple(map(int, item)) for item in re.findall(r"\((\d+),(\d+)\)=(\d+)", row)]
        for row in rows
    ]
    assert len(result) == 9 and sum(map(len, result)) == 48
    return result, hashlib.sha256(raw).hexdigest()


def quad(x: list[int]) -> list[int]:
    pairs = ((0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2))
    return [x[a] * x[b] % P for a, b in pairs]


def dquad(x: list[int], dx: list[int]) -> list[int]:
    pairs = ((0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2))
    return [(dx[a] * x[b] + x[a] * dx[b]) % P for a, b in pairs]


def contract(K: list, u: list[int], v: list[int]) -> list[int]:
    return [
        sum(c * u[i] * v[j] for i, j, c in row) % P
        for row in K
    ]


def verify_F_D_K(instance: dict, K: list) -> dict:
    F, D = instance["F"], instance["dF"]
    assert F[0] == [0, 0, 1] and D[0] == [0, 1, 0]
    reflection = 0
    for i in range(R):
        reflection += int(
            F[-i % R] != [(-F[i][0]) % P, (-F[i][1]) % P, F[i][2]]
        )
        reflection += int(
            D[-i % R] != [D[i][0], D[i][1], (-D[i][2]) % P]
        )
    k_bad = first_bad = second_bad = 0
    for a in range(R):
        for b in range(R):
            plus, minus = (a + b) % R, (a - b) % R
            want = [
                F[plus][i] * F[minus][j] % P
                for i in range(3)
                for j in range(3)
            ]
            k_bad += contract(K, quad(F[a]), quad(F[b])) != want
            lhs = contract(K, dquad(F[a], D[a]), quad(F[b]))
            rhs = [
                (D[plus][i] * F[minus][j] + F[plus][i] * D[minus][j]) % P
                for i in range(3)
                for j in range(3)
            ]
            first_bad += lhs != rhs
            lhs = contract(K, quad(F[a]), dquad(F[b], D[b]))
            rhs = [
                (D[plus][i] * F[minus][j] - F[plus][i] * D[minus][j]) % P
                for i in range(3)
                for j in range(3)
            ]
            second_bad += lhs != rhs
    assert reflection == k_bad == first_bad == second_bad == 0
    return {
        "pairs_each": R * R,
        "value_mismatches": k_bad,
        "first_variation_mismatches": first_bad,
        "second_variation_mismatches": second_bad,
        "reflection_mismatches": reflection,
    }


def normalize_forms(L: list[list[int]]) -> tuple[list[tuple[int, int]], tuple]:
    A = [[L[0][0], L[0][1]], [L[1][0], L[1][1]]]
    det = (A[0][0] * A[1][1] - A[0][1] * A[1][0]) % R
    inv = pow(det, -1, R)
    Nmat = (
        (A[1][1] * inv % R, -A[0][1] * inv % R),
        (-A[1][0] * inv % R, A[0][0] * inv % R),
    )
    rows = [
        (
            (u * Nmat[0][0] + v * Nmat[1][0]) % R,
            (u * Nmat[0][1] + v * Nmat[1][1]) % R,
        )
        for u, v in L
    ]
    assert rows[:2] == [(1, 0), (0, 1)]
    return rows, Nmat


def allowed(Ln: list[tuple[int, int]]) -> list[tuple[int, int, int, int]]:
    return [
        (j, sg, v, sg * pow(8, v, R) % R)
        for j in range(4)
        for sg in (1, -1)
        for v in range(3)
    ]


def signed_stabilizer(
    Ln: list[tuple[int, int]]
) -> list[tuple[int, int, int, int]]:
    images = []
    for j, sg, v, scale in allowed(Ln):
        images.append(
            (scale * Ln[j][0] % R, scale * Ln[j][1] % R)
        )
    images = list(dict.fromkeys(images))
    result = []
    for a, b in images:
        for c, d in images:
            if (a * d - b * c) % R == 0:
                continue
            if all(
                ((u * a + v * c) % R, (u * b + v * d) % R) in images
                for u, v in Ln
            ):
                result.append((a, b, c, d))
    return sorted(set(result))


def factor_action(
    matrices: list[tuple[int, int, int, int]],
    Ln: list[tuple[int, int]],
) -> list[list[tuple[int, int, int]]]:
    options = allowed(Ln)
    answer = []
    for a, b, c, d in matrices:
        factors = []
        for u, v in Ln:
            image = ((u * a + v * c) % R, (u * b + v * d) % R)
            found = next(
                (j, sg, vv)
                for j, sg, vv, _scale in options
                if image == (sg * pow(8, vv, R) * Ln[j][0] % R,
                             sg * pow(8, vv, R) * Ln[j][1] % R)
            )
            factors.append(found)
        answer.append(factors)
    return answer


def f_scale(component: int, v: int, sg: int) -> int:
    value = pow(37, v, P) if component == 1 else 1
    return -value % P if sg == -1 and component in (0, 1) else value


def d_scale(component: int, v: int, sg: int) -> int:
    value = pow(29, v, P) if component in (0, 2) else 1
    return -value % P if sg == -1 and component == 2 else value


def output_maps(factors: list[list[tuple[int, int, int]]]) -> list[tuple[list[int], list[int]]]:
    result = []
    for fm in factors:
        src = [0] * 405
        scale = [0] * 405
        for ch in range(5):
            for index in range(81):
                digits = [index // 3**k % 3 for k in range(4)]
                source_digits = [0] * 4
                value = 1
                for i, (j, sg, v) in enumerate(fm):
                    source_digits[j] = digits[i]
                    value = value * (
                        d_scale(digits[i], v, sg)
                        if ch == i + 1
                        else f_scale(digits[i], v, sg)
                    ) % P
                source_channel = (
                    0 if ch == 0 else fm[ch - 1][0] + 1
                )
                source_index = sum(
                    source_digits[k] * 3**k for k in range(4)
                )
                dest = ch * 81 + index
                src[dest] = source_channel * 81 + source_index
                scale[dest] = value
        result.append((src, scale))
    return result


def act_plane(M: tuple[int, int, int, int], pt: tuple[int, int]):
    a, b, c, d = M
    s, t = pt
    return ((a * s + b * t) % R, (c * s + d * t) % R)


def orbit_reps(matrices: list[tuple[int, int, int, int]]):
    seen = set()
    reps = []
    for s in range(R):
        for t in range(R):
            if (s, t) in seen:
                continue
            orbit = {act_plane(M, (s, t)) for M in matrices}
            seen |= orbit
            reps.append(((s, t), orbit))
    return reps


def T_at(pt: tuple[int, int], F: list, D: list, Ln: list) -> list[int]:
    s, t = pt
    xs = [
        (Ln[i][0] * s + Ln[i][1] * t) % R
        for i in range(4)
    ]
    out = [0] * 405
    for ch in range(5):
        vectors = [D[xs[i]] if ch == i + 1 else F[xs[i]] for i in range(4)]
        for index in range(81):
            digits = [index // 3**k % 3 for k in range(4)]
            value = 1
            for i in range(4):
                value = value * vectors[i][digits[i]] % P
            out[ch * 81 + index] = value
    return out


def direct_sum(F: list, D: list, Ln: list, weight) -> list[int]:
    out = [0] * 405
    for s in range(R):
        for t in range(R):
            value = T_at((s, t), F, D, Ln)
            w = weight(s, t) % P
            if w:
                out = [(a + w * b) % P for a, b in zip(out, value)]
    return out


def row_matrix(
    rep: tuple[int, int],
    matrices: list[tuple[int, int, int, int]],
    maps: list[tuple[list[int], list[int]]],
    weight,
) -> list[dict[int, int]]:
    rows = [collections.Counter() for _ in range(405)]
    for i, M in enumerate(matrices):
        pt = act_plane(M, rep)
        w = weight(*pt) % P
        src, scale = maps[i]
        for dest in range(405):
            rows[dest][src[dest]] = (
                rows[dest][src[dest]] + w * scale[dest]
            ) % P
    return [{s: c for s, c in row.items() if c} for row in rows]


def sparse_rank(rows: list[dict[int, int]]) -> int:
    basis: dict[int, dict[int, int]] = {}
    for row in rows:
        vec = dict(row)
        while vec:
            pivot = min(vec)
            if pivot not in basis:
                inv = pow(vec[pivot], -1, P)
                basis[pivot] = {k: v * inv % P for k, v in vec.items()}
                break
            fac = vec[pivot]
            for k, v in basis[pivot].items():
                nv = (vec.get(k, 0) - fac * v) % P
                if nv:
                    vec[k] = nv
                elif k in vec:
                    del vec[k]
    return len(basis)


def pair_counts(sources: set[int]):
    a_keys, b_keys = set(), set()
    for source in sources:
        ch, index = divmod(source, 81)
        digits = [index // 3**k % 3 for k in range(4)]
        typ = lambda i: (i, "D" if ch == i + 1 else "F")
        a_keys.add(((typ(0), digits[0]), (typ(1), digits[1])))
        b_keys.add(((typ(2), digits[2]), (typ(3), digits[3])))
    return a_keys, b_keys


def boundary_groups(
    matrices, maps, reps, weight
):
    groups = collections.defaultdict(list)
    for rep, orbit in reps:
        if len(orbit) == 1:
            continue
        rows = row_matrix(rep, matrices, maps, weight)
        key = tuple(tuple(sorted(row.items())) for row in rows)
        groups[key].append(rep)
    ranks = []
    unique_rows = terms = dest_nonzero = 0
    for key in groups:
        rows = [dict(row) for row in key]
        distinct = {row for row in key if row}
        ranks.append(sparse_rank(rows))
        unique_rows += len(distinct)
        terms += sum(len(row) for row in distinct)
        dest_nonzero += sum(bool(row) for row in rows)
    return {
        "groups": groups,
        "matrices": len(groups),
        "multiplicities": dict(
            sorted(collections.Counter(len(v) for v in groups.values()).items())
        ),
        "rank_min": min(ranks),
        "rank_average": round(sum(ranks) / len(ranks), 3),
        "rank_max": max(ranks),
        "unique_rows": unique_rows,
        "terms": terms,
        "dest_nonzero": dest_nonzero,
    }


def apply_groups(groups: dict, tensor_at, F: list, D: list, Ln: list) -> list[int]:
    out = [0] * 405
    for key, group_reps in groups.items():
        sum_tensor = [0] * 405
        for rep in group_reps:
            tv = tensor_at(rep, F, D, Ln)
            sum_tensor = [(a + b) % P for a, b in zip(sum_tensor, tv)]
        distinct = {row for row in key if row}
        values = {
            row: sum(coef * sum_tensor[src] for src, coef in row) % P
            for row in distinct
        }
        for dest, row in enumerate(key):
            if row:
                out[dest] = (out[dest] + values[row]) % P
    return out


def oneleg_reference() -> tuple[list[int], str] | None:
    if not ONELEG_OUTPUTS.exists():
        return None
    rows = ONELEG_OUTPUTS.read_text().splitlines()[1:]
    values = [int(row.split("\t")[2]) for row in rows]
    return values, hashlib.sha256(ONELEG_OUTPUTS.read_bytes()).hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--instance", type=Path, default=DEFAULT_INSTANCE)
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()

    raw = args.instance.read_bytes()
    instance = json.loads(raw)
    assert instance["p"] == P and instance["r"] == R and instance["N"] == N
    F, D, L_raw = instance["F"], instance["dF"], instance["L_raw"]
    K, k_ctx_sha = parse_K()
    laws = verify_F_D_K(instance, K)
    Ln, Nmat = normalize_forms(L_raw)
    matrices = signed_stabilizer(Ln)
    assert len(matrices) == 24
    factors = factor_action(matrices, Ln)
    maps = output_maps(factors)
    reps = orbit_reps(matrices)
    assert len(reps) == 223
    assert collections.Counter(len(orbit) for _, orbit in reps) == {
        1: 1, 24: 222
    }

    # Verify the output action on every generator and every nonzero rep.
    for M, (src, scale) in zip(matrices, maps):
        for rep, orbit in reps:
            if len(orbit) == 1:
                continue
            lhs = T_at(act_plane(M, rep), F, D, Ln)
            rhs = T_at(rep, F, D, Ln)
            assert all(
                lhs[d] == scale[d] * rhs[src[d]] % P
                for d in range(405)
            )

    uniform = row_matrix((1, 0), matrices, maps, lambda s, t: 1)
    uniform_sources = {
        source for row in uniform for source in row
    }
    assert len(uniform_sources) == 70
    a_keys, b_keys = pair_counts(uniform_sources)
    assert (len(a_keys), len(b_keys)) == (25, 25)
    uniform_unique = {}
    uniform_dest = []
    for row in uniform:
        if not row:
            uniform_dest.append(-1)
            continue
        key = tuple(sorted(row.items()))
        uniform_unique.setdefault(key, len(uniform_unique))
        uniform_dest.append(uniform_unique[key])
    assert len(uniform_unique) == 31
    uniform_terms = sum(len(dict(key)) for key in uniform_unique)
    assert uniform_terms == 118
    assert sparse_rank(uniform) == 19

    def n_weight(s: int, t: int) -> int:
        return (1 + int(s < 55)) * (1 + int(t < 55)) % P

    def boundary_norm(s: int, t: int) -> int:
        return n_weight(s, t) - 4

    def raw_point(s: int, t: int):
        return (
            (Nmat[0][0] * s + Nmat[0][1] * t) % R,
            (Nmat[1][0] * s + Nmat[1][1] * t) % R,
        )

    def boundary_raw(s: int, t: int) -> int:
        rs, rt = raw_point(s, t)
        return n_weight(rs, rt) - 4

    uniform_checks = []
    normalized_checks = []
    raw_checks = []
    norm_groups = boundary_groups(
        matrices, maps, reps, boundary_norm
    )
    raw_groups = boundary_groups(
        matrices, maps, reps, boundary_raw
    )
    assert norm_groups["matrices"] == raw_groups["matrices"] == 219
    assert norm_groups["rank_average"] == 367.735
    assert raw_groups["rank_average"] == 375.900

    for unit in UNITS:
        Fu = [F[(unit * z) % R] for z in range(R)]
        Du = [D[(unit * z) % R] for z in range(R)]
        direct_u = direct_sum(Fu, Du, Ln, lambda s, t: 1)
        accum = [0] * 405
        for rep, orbit in reps:
            if len(orbit) == 1:
                continue
            tv = T_at(rep, Fu, Du, Ln)
            accum = [(a + b) % P for a, b in zip(accum, tv)]
        unique_vals = {
            key: sum(coef * accum[src] for src, coef in key) % P
            for key in uniform_unique
        }
        orbit_u = [
            0 if half < 0 else unique_vals[list(uniform_unique)[half]]
            for half in uniform_dest
        ]
        origin = T_at((0, 0), Fu, Du, Ln)
        orbit_u = [(a + b) % P for a, b in zip(orbit_u, origin)]
        assert orbit_u == direct_u
        uniform_checks.append(
            {"unit": unit, "mismatches": 0, "nonzero": sum(v != 0 for v in direct_u)}
        )

        direct_norm = direct_sum(Fu, Du, Ln, n_weight)
        boundary_n = apply_groups(
            norm_groups["groups"], T_at, Fu, Du, Ln
        )
        rec_norm = [
            (4 * a + b) % P for a, b in zip(orbit_u, boundary_n)
        ]
        assert rec_norm == direct_norm
        normalized_checks.append(
            {"unit": unit, "mismatches": 0,
             "nonzero": sum(v != 0 for v in direct_norm)}
        )

        # Raw target: direct in raw coordinates vs normalized group with
        # the transported raw weight.
        direct_raw_value = direct_sum(
            [F[(unit * z) % R] for z in range(R)],
            [D[(unit * z) % R] for z in range(R)],
            L_raw,
            lambda s, t: n_weight(s, t),
        )
        boundary_r = apply_groups(
            raw_groups["groups"], T_at, Fu, Du, Ln
        )
        rec_raw = [
            (4 * a + b) % P for a, b in zip(orbit_u, boundary_r)
        ]
        assert rec_raw == direct_raw_value
        raw_checks.append(
            {"unit": unit, "mismatches": 0,
             "nonzero": sum(v != 0 for v in direct_raw_value)}
        )

    # The supplied p67 one-leg target is raw-coordinate N=128.  The
    # normalized p67 instance at unit 1 is a different target.
    oneleg = oneleg_reference()
    production = direct_sum(
        [F[(61 * z) % R] for z in range(R)],
        [D[(61 * z) % R] for z in range(R)],
        L_raw,
        lambda s, t: n_weight(s, t),
    )
    normalized_production_table = direct_sum(
        [F[(61 * z) % R] for z in range(R)],
        [D[(61 * z) % R] for z in range(R)],
        Ln,
        lambda s, t: n_weight(s, t),
    )
    normalized_unit1 = direct_sum(
        F, D, Ln, lambda s, t: n_weight(s, t)
    )
    if oneleg:
        oneleg_values, oneleg_sha = oneleg
        assert production == oneleg_values
        assert normalized_unit1 != oneleg_values
        cross_mismatch = sum(
            a != b for a, b in zip(normalized_unit1, oneleg_values)
        )
        production_table_mismatch = sum(
            a != b for a, b in zip(normalized_production_table, oneleg_values)
        )
    else:
        oneleg_sha = None
        cross_mismatch = sum(
            a != b for a, b in zip(normalized_unit1, production)
        )
        production_table_mismatch = sum(
            a != b for a, b in zip(normalized_production_table, production)
        )

    # Charges.
    uniform_m = 222 * (len(a_keys) + len(b_keys) + len(uniform_sources)) + uniform_terms
    uniform_a = (222 - 1) * len(uniform_sources) + (uniform_terms - len(uniform_unique)) + 5
    uniform_core = uniform_m + uniform_a
    assert (uniform_m, uniform_a, uniform_core) == (26758, 15562, 42320)

    # /tmp/one-leg-extraction/ledger.json: through_check is
    # [add, subtract, multiply] = [1013, 159, 2158], total 3330.
    stage_reported = 2158
    stage_total = 1013 + 159 + 2158
    feeder = 892
    uniform_reported = uniform_core + stage_reported + feeder
    uniform_corrected = uniform_core + stage_total + feeder
    assert uniform_reported == 45370
    assert uniform_corrected == 46542

    def boundary_charge(stats):
        t_m = 459 * 222
        pair_a = 3 * 405
        apply_m = stats["terms"]
        apply_a = stats["terms"] - stats["unique_rows"] + stats["dest_nonzero"]
        total_m = t_m + apply_m
        total_a = pair_a + apply_a
        return {
            **{k: v for k, v in stats.items() if k != "groups"},
            "T_M": t_m,
            "pair_sum_A": pair_a,
            "apply_M": apply_m,
            "apply_A": apply_a,
            "total_M": total_m,
            "total_A": total_a,
            "total_gates": total_m + total_a,
        }

    norm_charge = boundary_charge(norm_groups)
    raw_charge = boundary_charge(raw_groups)
    assert norm_charge["total_gates"] == 682990
    # With the uniform circuit's staged cost, the normalized boundary
    # combined figure excludes stage/feeder in the submitted report.
    norm_combined = (
        norm_charge["total_M"] + uniform_terms
        + norm_charge["total_A"]
        + (222 - 1) * len(uniform_sources)
        + (uniform_terms - len(uniform_unique))
        + 5
    )
    assert norm_combined == 698670
    raw_combined = (
        raw_charge["total_M"] + uniform_terms
        + raw_charge["total_A"]
        + (222 - 1) * len(uniform_sources)
        + (uniform_terms - len(uniform_unique))
        + 5
    )
    assert raw_combined == 706036

    result = {
        "task": "s14-uniform-p67-referee",
        "source_commit": "7284c73",
        "instance_sha256": hashlib.sha256(raw).hexdigest(),
        "K_context_sha256": k_ctx_sha,
        "algebra": {
            **laws,
            "group_size": len(matrices),
            "orbit_count": len(reps),
            "orbit_sizes": {
                "1": 1, "24": 222
            },
            "linear_form_determinants": [
                (L_raw[i][0] * L_raw[j][1] - L_raw[i][1] * L_raw[j][0]) % R
                for i in range(4)
                for j in range(i + 1, 4)
            ],
            "normalization": "GL2 point change to axes; diagonal scale 37/29 verified",
        },
        "uniform": {
            "source_coordinates": len(uniform_sources),
            "pair_A_products": len(a_keys),
            "pair_B_products": len(b_keys),
            "unique_rows": len(uniform_unique),
            "row_terms": uniform_terms,
            "projection_rank": sparse_rank(uniform),
            "M": uniform_m,
            "A": uniform_a,
            "core_gates": uniform_core,
            "reported_shared_stage": stage_reported,
            "actual_through_check_gates": stage_total,
            "feeder_gates": feeder,
            "reported_total": uniform_reported,
            "corrected_total": uniform_corrected,
            "below_46571_after_correction": uniform_corrected < 46571,
            "seven_unit_checks": uniform_checks,
        },
        "boundary": {
            "normalized_coordinate_variant": norm_charge,
            "normalized_combined_gates_without_stage": norm_combined,
            "raw_coordinate_variant": raw_charge,
            "raw_combined_gates_without_stage": raw_combined,
            "normalized_combined_with_stage": norm_combined + stage_total + feeder,
            "raw_combined_with_stage": raw_combined + stage_total + feeder,
            "normalized_seven_unit_checks": normalized_checks,
            "raw_seven_unit_checks": raw_checks,
            "normalized_same_table_vs_p67_oneleg_mismatches": production_table_mismatch,
            "reported_unit1_vs_p67_oneleg_mismatches": cross_mismatch,
            "p67_oneleg_outputs_sha256": oneleg_sha,
        },
        "distinction": {
            "uniform_complete_period": (
                "normalization-invariant; verified for all seven units on the "
                "declared p67 instance"
            ),
            "submitted_N128_698670": (
                "verified for the normalized-coordinate weight variant, not "
                "for the raw p67 one-leg N=128 target"
            ),
            "production_raw_N128": (
                "raw boundary has 219 matrices, avg rank 375.900, 292,310 "
                "unique-row terms, 690,356 gates; combined 706,036 before "
                "shared stage/feeder"
            ),
        },
        "memory": {
            "provided_field_registers": None,
            "provided_public_words": None,
            "missing_charge": True,
            "uniform_materialized_lower_bound_words": 438 + 70 + 31 + 405,
            "uniform_public_words_lower_bound": 2 * uniform_terms + 405,
            "normalized_boundary_public_words_lower_bound": (
                2 * norm_charge["terms"] + norm_charge["dest_nonzero"]
            ),
            "raw_boundary_public_words_lower_bound": (
                2 * raw_charge["terms"] + raw_charge["dest_nonzero"]
            ),
        },
        "verdict": (
            "Uniform algebra and 45,370-style core replay: Verified after "
            "correcting the shared stage from 2,158 to 3,330, giving 46,542 "
            "(29 below 46,571). N=128 698,670: Refuted for the production raw "
            "target; it is a normalized-coordinate variant and has 395/405 "
            "output differences from the supplied p67 one-leg target. "
            "Memory charge is absent/Blocked."
        ),
        "all_checks_passed": True,
    }
    text = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.json_out:
        args.json_out.write_text(text)
    print(text)


if __name__ == "__main__":
    main()
