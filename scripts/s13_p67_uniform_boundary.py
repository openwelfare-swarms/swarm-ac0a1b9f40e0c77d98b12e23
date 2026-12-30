#!/usr/bin/env python3
"""Complete-period p67 projection plus N=128 boundary correction analysis.

Extends reports/s12-p67-instance.json and the 24-element group from
scripts/s12_p67_orbit_projection.py.
"""

from __future__ import annotations

import collections
import json
import zipfile
from pathlib import Path

import s12_p67_orbit_projection as x


ROOT = Path(__file__).resolve().parents[1]
INSTANCE = ROOT / "reports/s12-p67-instance.json"
UNITS = (1, 6, 19, 25, 48, 54, 67)


def row_matrix_weight(
    rep: tuple[int, int],
    weight_fn,
    Ms: list[tuple[int, int, int, int]],
    maps: list[tuple[list[int], list[int]]],
    p: int,
    r: int,
) -> list[dict[int, int]]:
    rows = [collections.Counter() for _ in range(405)]
    for i, M in enumerate(Ms):
        pt = x.act_plane(M, rep, r)
        wt = weight_fn(pt) % p
        src, sca = maps[i]
        for d in range(405):
            rows[d][src[d]] = (rows[d][src[d]] + wt * sca[d]) % p
    return [{s: c for s, c in row.items() if c} for row in rows]


def pair_plan(sources: set[int]):
    a_keys, b_keys = set(), set()
    for s in sources:
        ch, idx = divmod(s, 81)
        dg = [idx // 3**k % 3 for k in range(4)]

        def typ(f: int):
            return (f, "D" if ch == f + 1 else "F")

        a_keys.add(((typ(0), dg[0]), (typ(1), dg[1])))
        b_keys.add(((typ(2), dg[2]), (typ(3), dg[3])))
    return a_keys, b_keys


def eval_pair_plan(
    pt: tuple[int, int],
    F: list[list[int]],
    D: list[list[int]],
    Ln: list[tuple[int, int]],
    p: int,
    r: int,
    sources: set[int],
    a_keys: set,
    b_keys: set,
) -> dict[int, int]:
    s, t = pt
    xs = [
        s,
        t,
        (Ln[2][0] * s + Ln[2][1] * t) % r,
        (Ln[3][0] * s + Ln[3][1] * t) % r,
    ]
    fv = [F[z] for z in xs]
    dv = [D[z] for z in xs]

    def comp(typ):
        f, kind = typ
        return (dv[f] if kind == "D" else fv[f])

    av = {}
    for key in a_keys:
        (ti, ci), (tj, cj) = key
        av[key] = comp(ti)[ci] * comp(tj)[cj] % p
    bv = {}
    for key in b_keys:
        (ti, ci), (tj, cj) = key
        bv[key] = comp(ti)[ci] * comp(tj)[cj] % p
    out = {}
    for src in sources:
        ch, idx = divmod(src, 81)
        dg = [idx // 3**k % 3 for k in range(4)]

        def typ(f: int):
            return (f, "D" if ch == f + 1 else "F")

        ka = ((typ(0), dg[0]), (typ(1), dg[1]))
        kb = ((typ(2), dg[2]), (typ(3), dg[3]))
        out[src] = av[ka] * bv[kb] % p
    return out


def baseline_stages() -> tuple[int, int]:
    """Measured p67 through_check and feeder gates from the supplied ledger."""
    zpath = Path("/tmp/one-leg-extraction.zip")
    if zpath.exists():
        with zipfile.ZipFile(zpath) as zf:
            ledger = json.loads(zf.read("ledger.json"))
        return (
            ledger["online"]["1"]["stages"]["through_check"][2],
            ledger["online"]["1"]["with_feeder"]["gates"]
            - ledger["online"]["1"]["gates"],
        )
    return 2158, 892


def main() -> None:
    data = json.loads(INSTANCE.read_text())
    p, r, N = data["p"], data["r"], data["N"]
    F, D, L_raw = data["F"], data["dF"], data["L_raw"]
    Ln = x.normalize_forms(L_raw, r)
    Ms = x.find_group(Ln, r)
    fac = x.factor_action(Ms, Ln, r)
    maps = x.output_maps(fac, p)
    reps = x.orbit_reps(Ms, r)
    nw = [1 + int(t < 55) for t in range(r)]

    # Complete-period uniform projection matrix and its used sources.
    uniform_rows = x.row_matrix((1, 0), [1] * r, Ms, maps, p, r)
    uniform_sources = set().union(*[set(row) for row in uniform_rows])
    assert len(uniform_sources) == 70
    a_keys, b_keys = pair_plan(uniform_sources)
    assert (len(a_keys), len(b_keys)) == (25, 25)

    # Group the uniform rows and retain unique rows.
    uniform_unique = {}
    uniform_dest = []
    for row in uniform_rows:
        if not row:
            uniform_dest.append(-1)
            continue
        key = tuple(sorted(row.items()))
        uniform_unique.setdefault(key, len(uniform_unique))
        uniform_dest.append(uniform_unique[key])
    assert len(uniform_unique) == 31
    uniform_terms = sum(len(dict(key)) for key in uniform_unique)
    assert uniform_terms == 118

    # Complement boundary C={55..72}; n(t)=2-1[t in C].
    def boundary_weight(pt: tuple[int, int]) -> int:
        s, t = pt
        n_s = 2 - int(s >= 55)
        n_t = 2 - int(t >= 55)
        return n_s * n_t - 4

    # Build exact boundary matrices and group identical ones.
    boundary_groups = collections.defaultdict(list)
    for rep, orb in reps:
        if len(orb) == 1:
            continue
        rows = row_matrix_weight(rep, boundary_weight, Ms, maps, p, r)
        key = tuple(tuple(sorted(row.items())) for row in rows)
        boundary_groups[key].append(rep)
    assert len(boundary_groups) == 219

    # Rank/row statistics of the exact boundary matrices.
    ranks = []
    unique_rows_total = 0
    terms_unique = 0
    dest_nonzero_total = 0
    for key in boundary_groups:
        rows = [dict(row) for row in key]
        distinct = {tuple(sorted(row.items())) for row in rows if row}
        ranks.append(x.sparse_rank(rows, p))
        unique_rows_total += len(distinct)
        terms_unique += sum(len(dict(row)) for row in distinct)
        dest_nonzero_total += sum(bool(row) for row in rows)

    # Seven-unit direct/orbit checks for uniform and N=128 split.
    checks = []
    for u in UNITS:
        Fu = [F[(u * z) % r] for z in range(r)]
        Du = [D[(u * z) % r] for z in range(r)]

        direct_uniform = [0] * 405
        sum_uniform_sources = {src: 0 for src in uniform_sources}
        for s in range(r):
            for t in range(r):
                tv = x.T_at((s, t), Fu, Du, Ln, p, r)
                for d in range(405):
                    direct_uniform[d] = (direct_uniform[d] + tv[d]) % p
                if s == 0 and t == 0:
                    continue
                # The orbit sum below is verified independently; direct
                # uniform is used only as the reference.

        # Uniform orbit circuit using the 120-M pair plan and unique rows.
        accum = {src: 0 for src in uniform_sources}
        for rep, orb in reps:
            if len(orb) == 1:
                continue
            vals = eval_pair_plan(
                rep, Fu, Du, Ln, p, r, uniform_sources, a_keys, b_keys
            )
            for src, val in vals.items():
                accum[src] = (accum[src] + val) % p
        uniform_unique_vals = []
        for key, _idx in uniform_unique.items():
            total = 0
            for src, coef in key:
                total = (total + coef * accum[src]) % p
            uniform_unique_vals.append(total)
        uniform_orbit = [0] * 405
        for d, ui in enumerate(uniform_dest):
            if ui >= 0:
                uniform_orbit[d] = uniform_unique_vals[ui]
        # Origin is its own orbit (16 direct value+variation coordinates
        # survive at the origin; add the five constant entries).
        t0 = x.T_at((0, 0), Fu, Du, Ln, p, r)
        for d in range(405):
            uniform_orbit[d] = (uniform_orbit[d] + t0[d]) % p
        assert uniform_orbit == direct_uniform

        # N=128 direct reference and complement boundary correction via
        # exact matrices.
        direct128 = [0] * 405
        for s in range(r):
            for t in range(r):
                wt = nw[s] * nw[t]
                tv = x.T_at((s, t), Fu, Du, Ln, p, r)
                for d in range(405):
                    direct128[d] = (direct128[d] + wt * tv[d]) % p

        boundary_out = [0] * 405
        for key, group_reps in boundary_groups.items():
            rows = [dict(row) for row in key]
            # sumT for representatives sharing the exact same matrix
            sumT = [0] * 405
            for rep in group_reps:
                tv = x.T_at(rep, Fu, Du, Ln, p, r)
                for d in range(405):
                    sumT[d] = (sumT[d] + tv[d]) % p
            # Apply unique rows and accumulate to boundary_out.
            distinct = {tuple(sorted(row.items())) for row in rows if row}
            row_map = {}
            for ukey in distinct:
                total = 0
                for src, coef in ukey:
                    total = (total + coef * sumT[src]) % p
                row_map[ukey] = total
            for d, row in enumerate(rows):
                if row:
                    boundary_out[d] = (
                        boundary_out[d] + row_map[tuple(sorted(row.items()))]
                    ) % p

        # Complement split: n(s)n(t) = 4 + boundary_weight.
        reconstructed = [
            (4 * uniform_orbit[d] + boundary_out[d]) % p for d in range(405)
        ]
        mismatch = sum(a != b for a, b in zip(reconstructed, direct128))
        assert mismatch == 0
        checks.append(
            {
                "unit": u,
                "uniform_mismatches": 0,
                "uniform_plus_boundary_mismatches": mismatch,
                "direct_nonzero": sum(x != 0 for x in direct128),
            }
        )

    # Charged complete-period uniform circuit.
    uniform_M = 222 * (len(a_keys) + len(b_keys) + len(uniform_sources))
    uniform_M += uniform_terms
    uniform_A = (222 - 1) * len(uniform_sources)
    uniform_A += uniform_terms - len(uniform_unique)
    uniform_A += 5  # origin constants
    uniform_core_gates = uniform_M + uniform_A
    stage_gates, feeder_gates = baseline_stages()
    uniform_total_gates = uniform_core_gates + stage_gates + feeder_gates

    # Charged p37-style boundary correction and combined full target.
    boundary_T_M = 459 * 222
    boundary_pair_A = 3 * 405  # three duplicate matrices x 405 sumT adds
    boundary_apply_M = terms_unique
    boundary_apply_A = (terms_unique - unique_rows_total) + dest_nonzero_total
    boundary_M = boundary_T_M + boundary_apply_M
    boundary_A = boundary_pair_A + boundary_apply_A
    boundary_gates = boundary_M + boundary_A

    # If the full boundary T table is shared, uniform reuses its 70 sources:
    combined_M = boundary_M + uniform_terms
    combined_A = boundary_A + (222 - 1) * len(uniform_sources) + (
        uniform_terms - len(uniform_unique)
    ) + 5
    combined_gates = combined_M + combined_A

    result = {
        "task": "s13-p67-uniform-boundary",
        "instance": str(INSTANCE.relative_to(ROOT)),
        "p": p,
        "r": r,
        "N": N,
        "seven_unit_checks": checks,
        "complete_period": {
            "group_size": 24,
            "nonzero_orbits": 222,
            "source_coordinates": len(uniform_sources),
            "pair_A_products": len(a_keys),
            "pair_B_products": len(b_keys),
            "unique_rows": len(uniform_unique),
            "row_terms": uniform_terms,
            "projection_rank": x.sparse_rank(uniform_rows, p),
            "charged_M": uniform_M,
            "charged_A": uniform_A,
            "projection_core_gates": uniform_core_gates,
            "shared_generation_check_stage": stage_gates,
            "shared_feeder": feeder_gates,
            "total_with_shared_stages": uniform_total_gates,
            "vs_253538": round(253538 / uniform_total_gates, 3),
            "vs_46571": round(46571 / uniform_total_gates, 3),
        },
        "boundary_correction": {
            "split": "n(t)=2-1[t>=55], C={55..72}",
            "exact_matrices": len(boundary_groups),
            "rank_min": min(ranks),
            "rank_avg": round(sum(ranks) / len(ranks), 3),
            "rank_max": max(ranks),
            "unique_rows": unique_rows_total,
            "terms_unique": terms_unique,
            "dest_nonzero": dest_nonzero_total,
            "T_M": boundary_T_M,
            "apply_M": boundary_apply_M,
            "apply_A": boundary_apply_A,
            "pair_sum_A": boundary_pair_A,
            "total_M": boundary_M,
            "total_A": boundary_A,
            "total_gates": boundary_gates,
            "vs_253538": round(253538 / boundary_gates, 3),
            "combined_uniform_plus_boundary_gates": combined_gates,
            "obstruction": (
                "boundary matrices retain p37-style full rank: avg 367.735, "
                "avg 385.356 distinct rows, 288,152 unique-row terms; the "
                "exact boundary correction costs 682,990 gates before adding "
                "the uniform component"
            ),
        },
        "all_checks_passed": True,
    }
    out = ROOT / "reports/s13-p67-uniform-boundary.json"
    out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps(result, indent=2, sort_keys=True))
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
