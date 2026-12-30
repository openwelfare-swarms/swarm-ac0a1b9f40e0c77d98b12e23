#!/usr/bin/env python3
"""Four-term p67 N=128 boundary circuit under reflection."""

from __future__ import annotations

import collections
import json
from pathlib import Path

import s12_p67_orbit_projection as x
import s13_p67_uniform_boundary as y


ROOT = Path(__file__).resolve().parents[1]
INSTANCE = ROOT / "reports/s12-p67-instance.json"
UNITS = (1, 6, 19, 25, 48, 54, 67)
C_START = 55


def group_stats(
    reps,
    Ms,
    maps,
    p,
    r,
    weight_fn,
    include_zero_group: bool = True,
):
    groups = collections.defaultdict(list)
    for rep, orb in reps:
        if len(orb) == 1:
            continue
        rows = y.row_matrix_weight(rep, weight_fn, Ms, maps, p, r)
        key = tuple(tuple(sorted(row.items())) for row in rows)
        groups[key].append(rep)
    ranks, unique_rows, terms, dest, pair = [], 0, 0, 0, 0
    active_groups = 0
    for key, grp in groups.items():
        rows = [dict(row) for row in key]
        distinct = {tuple(sorted(row.items())) for row in rows if row}
        if not distinct:
            if include_zero_group:
                continue
            continue
        active_groups += 1
        ranks.append(x.sparse_rank(rows, p))
        unique_rows += len(distinct)
        terms += sum(len(dict(row)) for row in distinct)
        dest += sum(bool(row) for row in rows)
        pair += (len(grp) - 1) * 405
    return {
        "groups": active_groups,
        "rank_min": min(ranks) if ranks else 0,
        "rank_avg": round(sum(ranks) / len(ranks), 3) if ranks else 0,
        "rank_max": max(ranks) if ranks else 0,
        "unique_rows": unique_rows,
        "terms_unique": terms,
        "dest_nonzero": dest,
        "pair_sum_A": pair,
    }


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

    stripe_s = group_stats(
        reps, Ms, maps, p, r, lambda pt: -2 * int(pt[0] >= C_START)
    )
    stripe_t = group_stats(
        reps, Ms, maps, p, r, lambda pt: -2 * int(pt[1] >= C_START)
    )
    rect = group_stats(
        reps,
        Ms,
        maps,
        p,
        r,
        lambda pt: int(pt[0] >= C_START) * int(pt[1] >= C_START),
    )
    assert stripe_s["groups"] == stripe_t["groups"] == 219
    assert rect["groups"] == 96  # the 41-rep all-zero matrix is excluded

    # Reflection R(s,t)=(t,-s) and its inverse on output tensors.
    Ridx = next(i for i, M in enumerate(Ms) if M[0] == 0 and M[1] == 1)
    Rinv_idx = next(
        i for i, M in enumerate(Ms) if M[0] == 0 and M[1] == (r - 1)
    )
    rsrc, rsca = maps[Rinv_idx]
    reflect_A = sum(s == p - 1 for s in rsca)
    reflect_M = sum(s not in (1, p - 1) for s in rsca)

    uniform_rows = x.row_matrix((1, 0), [1] * r, Ms, maps, p, r)
    uniform_sources = set().union(*[set(row) for row in uniform_rows])
    uniform_unique = {}
    for row in uniform_rows:
        if row:
            uniform_unique.setdefault(tuple(sorted(row.items())), len(uniform_unique))
    uniform_terms = sum(len(dict(k)) for k in uniform_unique)
    assert len(uniform_sources) == 70
    assert len(uniform_unique) == 31 and uniform_terms == 118
    a_keys, b_keys = y.pair_plan(uniform_sources)
    assert (len(a_keys), len(b_keys)) == (25, 25)

    checks = []
    for u in UNITS:
        Fu = [F[(u * z) % r] for z in range(r)]
        Du = [D[(u * z) % r] for z in range(r)]
        direct = {
            "uniform": [0] * 405,
            "stripe_s": [0] * 405,
            "stripe_t": [0] * 405,
            "rect": [0] * 405,
            "full": [0] * 405,
        }
        for s in range(r):
            for t in range(r):
                tv = x.T_at((s, t), Fu, Du, Ln, p, r)
                sc = int(s >= C_START)
                tc = int(t >= C_START)
                for d in range(405):
                    direct["uniform"][d] = (direct["uniform"][d] + tv[d]) % p
                    if sc:
                        direct["stripe_s"][d] = (
                            direct["stripe_s"][d] - 2 * tv[d]
                        ) % p
                    if tc:
                        direct["stripe_t"][d] = (
                            direct["stripe_t"][d] - 2 * tv[d]
                        ) % p
                    if sc and tc:
                        direct["rect"][d] = (direct["rect"][d] + tv[d]) % p
                    direct["full"][d] = (direct["full"][d] + nw[s] * nw[t] * tv[d]) % p

        # Uniform orbit circuit via the 70-source pair plan.
        accum = {src: 0 for src in uniform_sources}
        for rep, orb in reps:
            if len(orb) == 1:
                continue
            vals = y.eval_pair_plan(
                rep, Fu, Du, Ln, p, r, uniform_sources, a_keys, b_keys
            )
            for src, val in vals.items():
                accum[src] = (accum[src] + val) % p
        uvals_by_key = {}
        for key in uniform_unique:
            total = 0
            for src, coef in key:
                total = (total + coef * accum[src]) % p
            uvals_by_key[key] = total
        uniform_out = [0] * 405
        for d, row in enumerate(uniform_rows):
            if row:
                uniform_out[d] = uvals_by_key[tuple(sorted(row.items()))]
        t0 = x.T_at((0, 0), Fu, Du, Ln, p, r)
        for d in range(405):
            uniform_out[d] = (uniform_out[d] + t0[d]) % p
        assert uniform_out == direct["uniform"]

        # Direct fixed-s stripe_s+rectangle circuit with shared inner work.
        stripe_out = [0] * 405
        rect_out = [0] * 405
        for s in range(C_START, r):
            inner_full = [[0] * 27 for _ in range(4)]
            inner_rect = [[0] * 27 for _ in range(4)]
            first_full = True
            first_rect = True
            for t in range(r):
                xs = [
                    t,
                    (Ln[2][0] * s + Ln[2][1] * t) % r,
                    (Ln[3][0] * s + Ln[3][1] * t) % r,
                ]
                f1, f2, f3 = Fu[xs[0]], Fu[xs[1]], Fu[xs[2]]
                d1, d2, d3 = Du[xs[0]], Du[xs[1]], Du[xs[2]]
                # P23 and its two variations (9 entries each).
                # index = comp2 + 3*comp3
                p0 = [f2[i] * f3[j] % p for j in range(3) for i in range(3)]
                p2 = [d2[i] * f3[j] % p for j in range(3) for i in range(3)]
                p3 = [f2[i] * d3[j] % p for j in range(3) for i in range(3)]
                # inner index = comp1 + 3*(comp2 + 3*comp3)
                inner = [
                    [f1[i] * p0[j] % p for j in range(9) for i in range(3)],
                    [d1[i] * p0[j] % p for j in range(9) for i in range(3)],
                    [f1[i] * p2[j] % p for j in range(9) for i in range(3)],
                    [f1[i] * p3[j] % p for j in range(9) for i in range(3)],
                ]
                if first_full:
                    inner_full = [row[:] for row in inner]
                    first_full = False
                else:
                    for c in range(4):
                        for j in range(27):
                            inner_full[c][j] = (inner_full[c][j] + inner[c][j]) % p
                if s >= C_START and t >= C_START:
                    if first_rect:
                        inner_rect = [row[:] for row in inner]
                        first_rect = False
                    else:
                        for c in range(4):
                            for j in range(27):
                                inner_rect[c][j] = (inner_rect[c][j] + inner[c][j]) % p
            fs = Fu[s]
            ds = Du[s]
            fs2 = [(-2 * v) % p for v in fs]
            ds2 = [(-2 * v) % p for v in ds]
            # five outer channels: value, variation of fixed factor s,
            # variation of t, variation of L2, variation of L3.
            outer_spec = [
                (0, fs2, 0),
                (1, ds2, 0),
                (2, fs2, 1),
                (3, fs2, 2),
                (4, fs2, 3),
            ]
            outer_rect_spec = [
                (0, fs, 0),
                (1, ds, 0),
                (2, fs, 1),
                (3, fs, 2),
                (4, fs, 3),
            ]
            for out_ch, outer_vec, inner_ch in outer_spec:
                for j in range(27):
                    for comp0 in range(3):
                        idx = comp0 + 3 * j
                        stripe_out[out_ch * 81 + idx] = (
                            stripe_out[out_ch * 81 + idx]
                            + outer_vec[comp0] * inner_full[inner_ch][j]
                        ) % p
            for out_ch, outer_vec, inner_ch in outer_rect_spec:
                for j in range(27):
                    for comp0 in range(3):
                        idx = comp0 + 3 * j
                        rect_out[out_ch * 81 + idx] = (
                            rect_out[out_ch * 81 + idx]
                            + outer_vec[comp0] * inner_rect[inner_ch][j]
                        ) % p
        assert stripe_out == direct["stripe_s"]
        assert rect_out == direct["rect"]
        reflected = [rsca[d] * stripe_out[rsrc[d]] % p for d in range(405)]
        assert reflected == direct["stripe_t"]
        four = [
            (4 * uniform_out[d] + stripe_out[d] + reflected[d] + rect_out[d]) % p
            for d in range(405)
        ]
        assert four == direct["full"]
        checks.append({"unit": u, "mismatches": 0, "nonzero": sum(v != 0 for v in direct["full"])})

    # Direct fixed-s circuit charges.
    # 18 s values x 73 t values x 135 M inner; accumulation adds; outer
    # 5*81 M per s and 405 adds per s; coefficient -2 prep 6 adds per s.
    inner_M = 18 * 73 * 135
    inner_full_A = 18 * 72 * 108
    inner_rect_A = 18 * 17 * 108
    outer_M = 18 * 2 * 405
    outer_A = 18 * 2 * 405
    coeff_A = 18 * 6
    stripe_rect_M = inner_M + outer_M
    stripe_rect_A = inner_full_A + inner_rect_A + outer_A + coeff_A
    uniform_M = 222 * 120 + uniform_terms
    uniform_A = 221 * 70 + (uniform_terms - len(uniform_unique)) + 5
    uniform_core = uniform_M + uniform_A
    direct_core = stripe_rect_M + stripe_rect_A + reflect_M + reflect_A + uniform_core
    stage_gates, feeder_gates = y.baseline_stages()
    direct_total = direct_core + stage_gates + feeder_gates

    # Exact p37-style matrix projection comparison.
    def matrix_apply_cost(st):
        return st["terms_unique"], st["terms_unique"] - st["unique_rows"] + st["dest_nonzero"] + st["pair_sum_A"]

    sm_M, sm_A = matrix_apply_cost(stripe_s)
    rm_M, rm_A = matrix_apply_cost(rect)
    Tfull_M = 459 * 222
    # Uniform from shared full T: 70-source sum is already included in
    # stripe_s's T table.
    uniform_shared_A = 221 * 70 + (uniform_terms - len(uniform_unique)) + 5
    matrix_M = Tfull_M + sm_M + rm_M + uniform_terms
    matrix_A = sm_A + rm_A + reflect_M + reflect_A + uniform_shared_A
    matrix_gates = matrix_M + matrix_A

    result = {
        "task": "s15-p67-boundary-four-term",
        "instance": str(INSTANCE.relative_to(ROOT)),
        "p": p,
        "r": r,
        "N": N,
        "split": "n(s)n(t)=4-2*I_C(s)-2*I_C(t)+I_C(s)I_C(t), C={55..72}",
        "seven_unit_checks": checks,
        "rank_obstruction": {
            "stripe_s": stripe_s,
            "stripe_t": stripe_t,
            "rectangle": rect,
            "reflection": {
                "R": "R(s,t)=(t,-s)",
                "R_inv": "R^{-1}(s,t)=(-t,s)",
                "stripe_t_equals_U_Rinv_stripe_s": True,
                "reflection_M": reflect_M,
                "reflection_A": reflect_A,
            },
        },
        "charged_direct_four_term": {
            "inner_M": inner_M,
            "inner_full_A": inner_full_A,
            "inner_rect_A": inner_rect_A,
            "outer_M": outer_M,
            "outer_A": outer_A,
            "coefficient_A": coeff_A,
            "uniform_M": uniform_M,
            "uniform_A": uniform_A,
            "uniform_core": uniform_core,
            "shared_generation_check_stage": stage_gates,
            "shared_feeder": feeder_gates,
            "total_M": stripe_rect_M + uniform_M + (stage_gates + feeder_gates if False else 0),
            "total_A": stripe_rect_A + reflect_A + uniform_A,
            "projection_core_gates": direct_core,
            "total_with_shared_stages": direct_total,
            "vs_253538": round(253538 / direct_total, 3),
            "vs_46571": round(46571 / direct_total, 3),
        },
        "charged_matrix_extension": {
            "T_M": Tfull_M,
            "stripe_s_apply_M": sm_M,
            "stripe_s_apply_A": sm_A,
            "rectangle_apply_M": rm_M,
            "rectangle_apply_A": rm_A,
            "uniform_shared_A": uniform_shared_A,
            "reflection_M": reflect_M,
            "reflection_A": reflect_A,
            "total_M": matrix_M,
            "total_A": matrix_A,
            "total_gates": matrix_gates,
            "vs_253538": round(253538 / matrix_gates, 3),
        },
        "all_checks_passed": True,
    }
    out = ROOT / "reports/s15-p67-boundary-four-term.json"
    out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps(result, indent=2, sort_keys=True))
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
