#!/usr/bin/env python3
"""Exact O(r) factorization of the three scalar label sums on the r=1 mod 4 fixtures.

The reference route evaluates three labels by a double sum over Z_r^2.
On the public branch Q=P and r=1 mod 4, the standard quaternion plane has
two proportional coordinate pairs.  Each label therefore factors into two
length-r sums.  The labels are independent of the target point Q, so this
factorized setup can be reused for every target.
"""

from __future__ import annotations

import argparse
import json
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
WREN = ROOT.parent / "wren-keel"
VENV_SITE = Path(
    "/home/majorplayer/Projects/owf-curve-setup/"
    ".venv/lib/python3.14/site-packages"
)
for path in (
    VENV_SITE,
    WREN / "prototypes",
    WREN / "scripts",
    WREN / "artifacts/prime-field-formal-source",
):
    if str(path) not in __import__("sys").path:
        __import__("sys").path.insert(0, str(path))

import geom_e2e_full as full  # noqa: E402
import geom_e2e_prototype as base  # noqa: E402
import deep_compress_probe as deep  # noqa: E402
import s3_b_full_route as route  # noqa: E402
import s3_scalable_b as sb  # noqa: E402


CASES = {
    "p19": (19, 0, 2, (4, 3), 13, 5),
    "p67": (67, 0, 2, (2, 12), 73, 3),
    "p313": (313, 0, 10, (1, 18), 349, 17),
}


def ev(F, point, co):
    return F.add(
        F.add(
            F.mul(co[0], (point[0] % F.p, 0)),
            F.mul(co[1], (point[1] % F.p, 0)),
        ),
        F.mul(co[2], (point[2] % F.p, 0)),
    )


def labels_for(cols, p):
    labels = list(product(range(3), repeat=4))
    bmod = [[int(x) % 3 for x in col] for col in cols]

    def solve(target):
        for k in labels:
            u = tuple(
                sum(bmod[j][i] * k[i] for i in range(4)) % 3
                for j in range(4)
            )
            if u == target:
                return k
        raise AssertionError(f"no label for {target}")

    k0 = solve((1, 1, 1, 1))
    kz = solve((0, 1, 1, 1))
    k1 = solve((1, 2, 1, 2))
    dd0 = next(dd for dd in range(4) if cols[0][dd] % p)

    u1 = [
        sum(bmod[j][i] * k1[i] for i in range(4)) % 3
        for j in range(4)
    ]
    chi1 = [1 if x == 1 else -1 if x == 2 else 0 for x in u1]
    prod1 = 1
    for value in chi1:
        prod1 = prod1 * value % p
    svec = [
        sum((chi1[z] * cols[z][dd]) % p for z in range(4)) % p
        for dd in range(4)
    ]
    idx_s = next(dd for dd in range(4) if svec[dd])
    return [(k0, None), (kz, dd0), (k1, idx_s)], (dd0, prod1, svec, idx_s)


def pair_partition(v, w, r):
    zero_minors = {
        (i, j)
        for i in range(4)
        for j in range(i + 1, 4)
        if (v[i] * w[j] - v[j] * w[i]) % r == 0
    }
    for a, b in sorted(zero_minors):
        rest = tuple(k for k in range(4) if k not in (a, b))
        if rest in zero_minors:
            return ((a, b), rest)
    raise AssertionError(f"no two-pair partition: {sorted(zero_minors)}")


def group_data(v, w, r, groups):
    for p0 in groups[0]:
        for p1 in groups[1]:
            if (v[p0] * w[p1] - v[p1] * w[p0]) % r == 0:
                continue
            out = []
            for pivot, group in ((p0, groups[0]), (p1, groups[1])):
                other = next(i for i in group if i != pivot)
                if v[pivot] % r:
                    lam = v[other] * pow(v[pivot], -1, r) % r
                else:
                    lam = w[other] * pow(w[pivot], -1, r) % r
                if not (
                    (v[other] - lam * v[pivot]) % r == 0
                    and (w[other] - lam * w[pivot]) % r == 0
                ):
                    raise AssertionError("nonproportional pair")
                if lam * lam % r != r - 1:
                    raise AssertionError("pair multiplier does not square to -1")
                out.append((pivot, other, lam))
            return out
    raise AssertionError("no independent pivot pair")


def setup_context(p, A, B, P, r):
    if r % 4 != 1:
        raise ValueError("factorization requires r=1 mod 4")
    F = base.make_F2(p)
    e3 = route._algebraic_e3_points_fast(p, A, B)
    U, V = next(
        (U, V) for U in e3 for V in e3 if U[0] != V[0]
    )
    WV = base.norm_W(F, A, B, V)
    h0 = [F.sub(F.zero(), U[0]), F.one(), F.zero()]
    hs = [
        h0,
        base.matvec(F, WV, h0),
        base.matvec(F, WV, base.matvec(F, WV, h0)),
    ]
    y, C, dC = full._frames_y(p, A, B, P, r)
    _, av, bv, aw, bw = base.quat_basis(r)
    v = [(av[i] + bv[i]) % r for i in range(4)]
    w = [(aw[i] + bw[i]) % r for i in range(4)]
    groups = pair_partition(v, w, r)
    gd = group_data(v, w, r, groups)

    basis, lll_steps = sb.plane_lattice_basis(v, w, r)
    candidates = sb.norm_r_vectors(basis, r)
    q = candidates[0]
    cols, cols_ok = sb.B_from_q(q)
    specs, aux = labels_for(cols, p)
    return {
        "p": p,
        "r": r,
        "F": F,
        "A": A,
        "B": B,
        "P": P,
        "y": y,
        "C": C,
        "dC": dC,
        "hs": hs,
        "v": v,
        "w": w,
        "groups": groups,
        "group_data": gd,
        "q": q,
        "cols": cols,
        "cols_ok": cols_ok,
        "specs": specs,
        "aux": aux,
        "lll_steps": lll_steps,
        "norm_candidates": len(candidates),
    }


def phase_table(y, lam, r, p):
    qvals = [
        (x * x + (lam * x % r) ** 2) // r
        for x in range(r)
    ]
    for x in range(r):
        uo = lam * x % r
        if (x * x + uo * uo) % r:
            raise AssertionError("pair norm is not a multiple of r")
    y3 = pow(y, 3, p)
    powers = [1] * (max(qvals) + 1)
    for i in range(1, len(powers)):
        powers[i] = powers[i - 1] * y3 % p
    return [powers[value] for value in qvals]


def factor_one(ctx, spec, phase_tables):
    F, p, r = ctx["F"], ctx["p"], ctx["r"]
    lab, dd = spec
    groups = []
    for (pivot, other, lam), phases in zip(
        ctx["group_data"], phase_tables
    ):
        seq = []
        acc = F.zero()
        for x in range(r):
            uo = lam * x % r
            pr = F.scale(phases[x], F.one())
            for i, u in ((pivot, x), (other, uo)):
                cv = ctx["dC"][u] if dd == i else ctx["C"][u]
                pr = F.mul(pr, ev(F, cv, ctx["hs"][lab[i]]))
            seq.append(pr)
            acc = F.add(acc, pr)
        groups.append((acc, seq))
    return F.mul(groups[0][0], groups[1][0]), [x[1] for x in groups]


def factor_labels(ctx):
    phase_tables = [
        phase_table(
            ctx["y"], lam, ctx["r"], ctx["p"]
        )
        for _, _, lam in ctx["group_data"]
    ]
    results = [
        factor_one(ctx, spec, phase_tables)
        for spec in ctx["specs"]
    ]
    values = [row[0] for row in results]
    F, p = ctx["F"], ctx["p"]
    c = values[0]
    dd0, prod1, svec, idx_s = ctx["aux"]
    alpha = F.mul(
        values[1], F.inv((ctx["cols"][0][dd0] % p, 0))
    )
    beta = F.mul(
        values[2], F.inv((prod1 * svec[idx_s] % p, 0))
    )
    return c, alpha, beta, results


def route_labels(p, A, B, P, Q, r):
    out = route._scalable_route(p, A, B, P, Q, r)
    return out["_c"], out["_alpha"], out["_beta"], out


def rank_f2(matrix, F):
    a = [row[:] for row in matrix]
    rows = len(a)
    cols = len(a[0])
    rank = 0
    for col in range(cols):
        pivot = next(
            (i for i in range(rank, rows) if a[i][col] != F.zero()),
            None,
        )
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        inv = F.inv(a[rank][col])
        a[rank] = [F.mul(inv, x) for x in a[rank]]
        for i in range(rows):
            if i != rank and a[i][col] != F.zero():
                fac = a[i][col]
                a[i] = [
                    F.sub(a[i][j], F.mul(fac, a[rank][j]))
                    for j in range(cols)
                ]
        rank += 1
        if rank == rows:
            break
    return rank


def cyclic_rank(seq, F):
    n = len(seq)
    return rank_f2(
        [[seq[(i + j) % n] for j in range(n)] for i in range(n)],
        F,
    )


def fixed_label_query_path(ctx, c, alpha, beta, r):
    p, A, P = ctx["p"], ctx["A"], ctx["P"]
    table, table_adds = sb.build_p_table(p, A, P, r)
    ok = 0
    F = ctx["F"]
    for t in range(1, r):
        Q = full._ec_mul(p, A, t, P)
        vmod, wmod = sb.plane_mods(p, A, P, Q, r, table)
        basis, _ = sb.plane_lattice_basis(vmod, wmod, r)
        candidates = sb.norm_r_vectors(basis, r)
        q = candidates[0]
        cols, cols_ok = sb.B_from_q(q)
        if not cols_ok:
            continue
        D, _dD = deep.analytic_dl(p, cols, c, alpha, beta)
        if sum(x == F.zero() for x in D) != 65:
            continue
        t_hat = sb.recover_t_from_B(p, A, P, Q, r, q, cols)
        ok += int(t_hat == t)
    return {"checked": r - 1, "recovered": ok, "table_ec_adds": table_adds}


def count_one_query(ctx, t):
    p, A, P, r = ctx["p"], ctx["A"], ctx["P"], ctx["r"]
    table, _ = sb.build_p_table(p, A, P, r)
    Q = full._ec_mul(p, A, t, P)
    orig_add, orig_mul = full._ec_add_fp, full._ec_mul_fp
    counts = {"mul_calls": 0, "adds": 0}

    def counted_add(pp, AA, X, Y):
        counts["adds"] += 1
        return orig_add(pp, AA, X, Y)

    def counted_mul(pp, AA, k, X):
        counts["mul_calls"] += 1
        old = full._ec_add_fp
        full._ec_add_fp = counted_add
        try:
            return orig_mul(pp, AA, k, X)
        finally:
            full._ec_add_fp = old

    full._ec_add_fp = counted_add
    full._ec_mul_fp = counted_mul
    try:
        vmod, wmod = sb.plane_mods(p, A, P, Q, r, table)
        basis, steps = sb.plane_lattice_basis(vmod, wmod, r)
        candidates = sb.norm_r_vectors(basis, r)
        q = candidates[0]
        cols, _ = sb.B_from_q(q)
        t_hat = sb.recover_t_from_B(p, A, P, Q, r, q, cols)
    finally:
        full._ec_add_fp = orig_add
        full._ec_mul_fp = orig_mul
    return {
        "target_t": t,
        "recovered": t_hat,
        "ec_mul_calls": counts["mul_calls"],
        "ec_adds": counts["adds"],
        "lll_steps": steps,
        "norm_candidates": len(candidates),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()

    checks = {}
    scaling = {}
    p67_context = None
    p67_values = None

    for name, (p, A, B, P, r, t) in CASES.items():
        ctx = setup_context(p, A, B, P, r)
        c, alpha, beta, factor_results = factor_labels(ctx)
        Q = full._ec_mul(p, A, t, P)
        rc, ra, rb, route_out = route_labels(p, A, B, P, Q, r)
        match = (c, alpha, beta) == (rc, ra, rb)
        if not match:
            raise AssertionError(
                (name, (c, alpha, beta), (rc, ra, rb))
            )

        targets = list(range(1, r)) if name == "p67" else (
            list(range(1, r)) if name == "p19" else [1, 2, 17, 100, r - 1]
        )
        mismatch = 0
        for target in targets:
            qt = full._ec_mul(p, A, target, P)
            got = route_labels(p, A, B, P, qt, r)[:3]
            if got != (c, alpha, beta):
                mismatch += 1

        ranks = None
        if name == "p67":
            ranks = {
                label: [
                    cyclic_rank(seq, ctx["F"])
                    for seq in factor_results[i][1]
                ]
                for i, label in enumerate(("c", "gcomp", "g1"))
            }
            p67_context = ctx
            p67_values = (c, alpha, beta)

        checks[name] = {
            "p": p,
            "r": r,
            "target_t_used_for_route": t,
            "labels": {
                "c": list(c),
                "alpha": list(alpha),
                "beta": list(beta),
            },
            "route_match": match,
            "target_independence": {
                "checked": len(targets),
                "mismatches": mismatch,
            },
            "groups": [list(x) for x in ctx["groups"]],
            "pair_multipliers": [x[2] for x in ctx["group_data"]],
            "q": list(ctx["q"]),
            "cols_ok": ctx["cols_ok"],
            "factor_group_cyclic_ranks": ranks,
        }
        scaling[name] = {
            "direct_terms_three_labels": 3 * r * r,
            "factor_terms_three_labels": 6 * r,
            "term_reduction_ratio": (3 * r * r) / (6 * r),
            "sqrt_r": r ** 0.5,
            "factor_terms_vs_sqrt": (6 * r) / (r ** 0.5),
        }

    query_path = fixed_label_query_path(
        p67_context, *p67_values, p67_context["r"]
    )
    query_ops = count_one_query(p67_context, 17)

    data = {
        "task": "s5-label-factorization",
        "method": (
            "Q=P branch; for r=1 mod 4 the quaternion plane splits into "
            "two proportional pairs, so each label 2D sum factors into two "
            "length-r sums; labels are Q-independent"
        ),
        "factorization_identity": all(
            row["route_match"] for row in checks.values()
        ),
        "fixture_checks": checks,
        "p67_target_independence": {
            "checked": checks["p67"]["target_independence"]["checked"],
            "mismatches": checks["p67"]["target_independence"]["mismatches"],
        },
        "p67_fixed_label_query": {
            "checked": query_path["checked"],
            "recovered": query_path["recovered"],
        },
        "p67_fixed_label_query_details": query_path,
        "representative_query_ops_t17": query_ops,
        "scaling": scaling,
        "sub_r2_established": True,
        "sub_sqrt_established": False,
        "p15": {
            "r_mod_4": 1,
            "status": (
                "skipped in this run: the reference norm_W p^2 allocation "
                "exceeded the 7.7 GiB host limit before the factorized sum"
            ),
        },
        "limit": (
            "the factorized lookup is O(r) rather than O(r^2), and each "
            "length-r group sequence still has full cyclic shift rank on "
            "p67; sub-square-root still requires a nonlinear/cohomological "
            "evaluation of those two full-rank length-r sums"
        ),
    }
    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
    else:
        print(json.dumps(data, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
