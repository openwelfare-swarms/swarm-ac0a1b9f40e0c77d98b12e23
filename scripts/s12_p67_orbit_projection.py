#!/usr/bin/env python3
"""Analyze the p67/r73 N=128 orbit projection extension.

The script verifies the 24-element signed/scalar stabilizer on the p67
finite-ring instance, checks direct vs orbit evaluation on all seven unit
orderings of the public F,dF table, and measures whether the p37 output-row
collapse survives the nonuniform N=128 weight patterns.
"""

from __future__ import annotations

import collections
import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
INSTANCE = ROOT / "reports/s12-p67-instance.json"
UNITS = (1, 6, 19, 25, 48, 54, 67)


def normalize_forms(L: list[list[int]], r: int) -> list[tuple[int, int]]:
    A = [[L[0][0], L[0][1]], [L[1][0], L[1][1]]]
    det = (A[0][0] * A[1][1] - A[0][1] * A[1][0]) % r
    inv = pow(det, -1, r)
    N = [
        [A[1][1] * inv % r, -A[0][1] * inv % r],
        [-A[1][0] * inv % r, A[0][0] * inv % r],
    ]
    return [
        (
            (u * N[0][0] + v * N[1][0]) % r,
            (u * N[0][1] + v * N[1][1]) % r,
        )
        for u, v in L
    ]


def find_group(Ln: list[tuple[int, int]], r: int) -> list[tuple[int, int, int, int]]:
    opts = [(j, sg, v) for j in range(4) for sg in (1, -1) for v in range(3)]
    Ms = set()
    for o0 in opts:
        for o1 in opts:
            j0, sg0, v0 = o0
            j1, sg1, v1 = o1
            a, b = Ln[0]
            c, e = Ln[1]
            det = (a * e - b * c) % r
            inv = pow(det, -1, r)
            t0 = (
                sg0 * pow(8, v0, r) * Ln[j0][0] % r,
                sg0 * pow(8, v0, r) * Ln[j0][1] % r,
            )
            t1 = (
                sg1 * pow(8, v1, r) * Ln[j1][0] % r,
                sg1 * pow(8, v1, r) * Ln[j1][1] % r,
            )
            M = (
                (e * t0[0] - b * t1[0]) * inv % r,
                (e * t0[1] - b * t1[1]) * inv % r,
                (-c * t0[0] + a * t1[0]) * inv % r,
                (-c * t0[1] + a * t1[1]) * inv % r,
            )
            ok = True
            for u, v in Ln:
                w = ((u * M[0] + v * M[2]) % r, (u * M[1] + v * M[3]) % r)
                if not any(
                    w
                    == (
                        sg * pow(8, vv, r) * Ln[j][0] % r,
                        sg * pow(8, vv, r) * Ln[j][1] % r,
                    )
                    for j in range(4)
                    for sg in (1, -1)
                    for vv in range(3)
                ):
                    ok = False
                    break
            if ok:
                Ms.add(M)
    assert len(Ms) == 24
    return list(Ms)


def factor_action(
    Ms: list[tuple[int, int, int, int]], Ln: list[tuple[int, int]], r: int
) -> list:
    fac = []
    for M in Ms:
        arr = []
        for u, v in Ln:
            w = ((u * M[0] + v * M[2]) % r, (u * M[1] + v * M[3]) % r)
            found = next(
                (
                    (j, sg, vv)
                    for j, Lj in enumerate(Ln)
                    for sg in (1, -1)
                    for vv in range(3)
                    if w
                    == (
                        sg * pow(8, vv, r) * Lj[0] % r,
                        sg * pow(8, vv, r) * Lj[1] % r,
                    )
                ),
                None,
            )
            assert found is not None
            arr.append(found)
        fac.append(arr)
    return fac


def f_scale(c: int, sg: int, v: int, p: int) -> int:
    sc = pow(37, v, p) if c == 1 else 1
    if sg == -1 and c in (0, 1):
        sc = -sc % p
    return sc


def d_scale(c: int, sg: int, v: int, p: int) -> int:
    sc = pow(29, v, p) if c in (0, 2) else 1
    if sg == -1 and c == 2:
        sc = -sc % p
    return sc


def output_maps(fac: list, p: int) -> list[tuple[list[int], list[int]]]:
    maps = []
    for fm in fac:
        src = [0] * 405
        sca = [0] * 405
        for ch in range(5):
            for idx in range(81):
                dg = [idx // 3**k % 3 for k in range(4)]
                nd = [0] * 4
                sc = 1
                for i, (j, sg, v) in enumerate(fm):
                    c = dg[j]
                    nd[i] = c
                    sc = (
                        sc
                        * (d_scale(c, sg, v, p) if ch == j + 1 else f_scale(c, sg, v, p))
                        % p
                    )
                ni = sum(nd[k] * 3**k for k in range(4))
                nch = (
                    0
                    if ch == 0
                    else next(i for i, (j, _, _) in enumerate(fm) if j == ch - 1) + 1
                )
                src[nch * 81 + ni] = ch * 81 + idx
                sca[nch * 81 + ni] = sc
        maps.append((src, sca))
    return maps


def T_at(
    pt: tuple[int, int],
    F: list[list[int]],
    D: list[list[int]],
    Ln: list[tuple[int, int]],
    p: int,
    r: int,
) -> list[int]:
    s, t = pt
    xs = [
        s,
        t,
        (Ln[2][0] * s + Ln[2][1] * t) % r,
        (Ln[3][0] * s + Ln[3][1] * t) % r,
    ]
    fv = [F[x] for x in xs]
    dv = [D[x] for x in xs]
    out = [0] * 405
    for ch in range(5):
        for idx in range(81):
            dg = [idx // 3**k % 3 for k in range(4)]
            v = 1
            for k in range(4):
                v = v * (dv[k] if ch == k + 1 else fv[k])[dg[k]] % p
            out[ch * 81 + idx] = v
    return out


def act_plane(M: tuple[int, int, int, int], pt: tuple[int, int], r: int) -> tuple[int, int]:
    a, b, c, d = M
    s, t = pt
    return ((a * s + b * t) % r, (c * s + d * t) % r)


def orbit_reps(
    Ms: list[tuple[int, int, int, int]], r: int
) -> list[tuple[tuple[int, int], set[tuple[int, int]]]]:
    pts = [(s, t) for s in range(r) for t in range(r)]
    seen = set()
    reps = []
    for pt in pts:
        if pt in seen:
            continue
        orb = {act_plane(M, pt, r) for M in Ms}
        seen |= orb
        reps.append((pt, orb))
    return reps


def row_matrix(
    rep: tuple[int, int],
    w: list[int],
    Ms: list[tuple[int, int, int, int]],
    maps: list[tuple[list[int], list[int]]],
    p: int,
    r: int,
) -> list[dict[int, int]]:
    rows = [collections.Counter() for _ in range(405)]
    for i, M in enumerate(Ms):
        pnt = act_plane(M, rep, r)
        wt = w[pnt[0]] * w[pnt[1]] % p
        src, sca = maps[i]
        for d in range(405):
            rows[d][src[d]] = (rows[d][src[d]] + wt * sca[d]) % p
    return [{s: c for s, c in row.items() if c % p} for row in rows]


def sparse_rank(rows: list[dict[int, int]], p: int) -> int:
    basis: dict[int, dict[int, int]] = {}
    for row in rows:
        vec = dict(row)
        for pc, b in sorted(basis.items()):
            c = vec.get(pc, 0)
            if c:
                fac = c * pow(b[pc], -1, p) % p
                for k, v in b.items():
                    nv = (vec.get(k, 0) - fac * v) % p
                    if nv:
                        vec[k] = nv
                    elif k in vec:
                        del vec[k]
        if vec:
            pc = next(iter(vec))
            inv = pow(vec[pc], -1, p)
            vec = {k: v * inv % p for k, v in vec.items()}
            basis[pc] = vec
    return len(basis)


def main() -> None:
    data = json.loads(INSTANCE.read_text())
    p, r, N = data["p"], data["r"], data["N"]
    F, D, L_raw = data["F"], data["dF"], data["L_raw"]
    Ln = normalize_forms(L_raw, r)
    Ms = find_group(Ln, r)
    fac = factor_action(Ms, Ln, r)
    maps = output_maps(fac, p)
    reps = orbit_reps(Ms, r)
    assert len(reps) == 223 and sum(len(o) > 1 for _, o in reps) == 222
    w = [N // r + int(t < N % r) for t in range(r)]

    # Verify U_M T(x) = T(Mx) for every generator and every nonzero rep.
    for i, M in enumerate(Ms):
        src, sca = maps[i]
        for rep, _orb in reps:
            if len(_orb) == 1:
                continue
            a = T_at(act_plane(M, rep, r), F, D, Ln, p, r)
            b = T_at(rep, F, D, Ln, p, r)
            assert all(a[d] == sca[d] * b[src[d]] % p for d in range(405))

    # Direct vs orbit evaluation on all seven unit orderings.
    checks = []
    for u in UNITS:
        Fu = [F[(u * x) % r] for x in range(r)]
        Du = [D[(u * x) % r] for x in range(r)]
        ref = [0] * 405
        for s in range(r):
            for t in range(r):
                wt = w[s] * w[t]
                tv = T_at((s, t), Fu, Du, Ln, p, r)
                for d in range(405):
                    ref[d] = (ref[d] + wt * tv[d]) % p
        out = [0] * 405
        for rep, orb in reps:
            if len(orb) == 1:
                continue
            tv = T_at(rep, Fu, Du, Ln, p, r)
            for i, M in enumerate(Ms):
                pnt = act_plane(M, rep, r)
                wt = w[pnt[0]] * w[pnt[1]] % p
                src, sca = maps[i]
                for d in range(405):
                    out[d] = (out[d] + wt * sca[d] * tv[src[d]]) % p
        t0 = T_at((0, 0), Fu, Du, Ln, p, r)
        wt0 = w[0] * w[0]
        for d in range(405):
            out[d] = (out[d] + wt0 * t0[d]) % p
        mismatches = sum(a != b for a, b in zip(out, ref))
        assert mismatches == 0
        checks.append({"unit": u, "mismatches": mismatches, "nonzero": sum(x != 0 for x in ref)})

    # Exact oriented matrix statistics for the N=128 weight pattern.
    groups = collections.defaultdict(list)
    for rep, orb in reps:
        if len(orb) == 1:
            continue
        rows = row_matrix(rep, w, Ms, maps, p, r)
        key = tuple(tuple(sorted(row.items())) for row in rows)
        groups[key].append(rep)
    assert len(groups) == 219
    ranks, unique_rows, terms, tot_terms, dest_non, tot_rows = [], [], [], 0, 0, 0
    terms_unique = 0
    unique_row_count = 0
    for key in groups:
        rows = [dict(x) for x in key]
        distinct = {tuple(sorted(row.items())) for row in rows if row}
        unique_rows.append(len(distinct))
        ranks.append(sparse_rank(rows, p))
        tot_terms += sum(len(row) for row in rows)
        terms_unique += sum(len(row) for row in distinct)
        unique_row_count += len(distinct)
        dest_non += sum(bool(row) for row in rows)
        tot_rows += sum(bool(row) for row in rows)

    # Charged direct p37-style extension: full 405 T per representative,
    # group duplicate matrices, then apply the exact orbit matrices.
    T_M = 459 * 222
    pair_sum_A = 3 * 405
    apply_M = terms_unique
    apply_A = (terms_unique - unique_row_count) + dest_non
    origin_gates = 5
    total_M = T_M + apply_M
    total_A = pair_sum_A + apply_A + origin_gates
    total_gates = total_M + total_A

    result = {
        "task": "s12-p67-orbit-projection",
        "instance": str(INSTANCE.relative_to(ROOT)),
        "instance_sha256": hashlib.sha256(INSTANCE.read_bytes()).hexdigest(),
        "p": p,
        "r": r,
        "N": N,
        "group_size": 24,
        "orbits": {"total": 223, "nonzero": 222, "origin": 1},
        "seven_seed_replay": checks,
        "exact_oriented_matrices": {
            "count": len(groups),
            "multiplicities": dict(sorted(collections.Counter(len(v) for v in groups.values()).items())),
            "rank_min": min(ranks),
            "rank_avg": round(sum(ranks) / len(ranks), 3),
            "rank_max": max(ranks),
            "rank_sum": sum(ranks),
            "unique_rows_min": min(unique_rows),
            "unique_rows_avg": round(sum(unique_rows) / len(unique_rows), 3),
            "unique_rows_max": max(unique_rows),
            "unique_rows_sum": sum(unique_rows),
            "terms_unique": terms_unique,
            "dest_nonzero": dest_non,
        },
        "charged_p37_style_extension": {
            "T_M": T_M,
            "matrix_apply_M": apply_M,
            "matrix_apply_A": apply_A,
            "pair_sum_A": pair_sum_A,
            "origin_gates": origin_gates,
            "total_M": total_M,
            "total_A": total_A,
            "total_gates": total_gates,
            "vs_253538": round(253538 / total_gates, 3),
            "obstruction": (
                "nonuniform weights destroy the p37 79-row/rank-55 collapse: "
                "219 exact oriented matrices have average rank 367.3 and "
                "average 385.3 unique rows; the direct p37-style extension "
                "costs 683,919 gates before row generation"
            ),
        },
        "all_checks_passed": True,
    }
    out = ROOT / "reports/s12-p67-orbit-projection.json"
    out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps(result, indent=2, sort_keys=True))
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
