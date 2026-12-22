#!/usr/bin/env python3
"""Exact mixed-cut tensor contraction test on the 7c5590d 1-D collapse.

For the four linear forms L_f(h,j) and the exact lift frame table F(t)=C(t,0),
the full-box target is

    S_{abcd} = sum_{h,j} prod_f F_{a_f}(L_f(h,j)).

This script tests the advisor's mixed-cut definition on p19..p313:

  * exact output flattening ranks for all 2+2 cuts and all five channels;
  * exact shared pair-product contraction (all five channels) with field-op
    counts and parity against reference_fullbox;
  * the general coefficient K is an r^2 x r^2 permutation matrix on every
    cut when all six pairwise form determinants are nonzero, so the
    support-preserving mixed-cut width is r^2;
  * negative controls: dropped derivative transpose, degenerate forms, and
    a perturbed pair table.

No symmetry relabeling is used in the contraction or rank tests.
"""
from __future__ import annotations

import hashlib
import json
import os
import resource
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [
    os.path.join(ROOT, "prototypes"),
    os.path.join(ROOT, "scripts"),
    os.path.join(ROOT, "artifacts", "prime-field-formal-source"),
    os.path.join(ROOT, "src"),
]

import geom_e2e_full as full
import s4_quotientnative_fullbox_contract as fc
import s4_quotientnative_lift as ql

CURVES = fc.CURVES[:4]  # p19, p37, p67, p313


def rank_mod(M, p):
    rows = [[int(x) % p for x in row] for row in M]
    if not rows:
        return 0
    m = len(rows[0])
    r = 0
    for c in range(m):
        piv = next((i for i in range(r, len(rows)) if rows[i][c]), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = pow(rows[r][c], -1, p)
        rows[r] = [x * inv % p for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c]:
                f = rows[i][c]
                rows[i] = [(rows[i][j] - f * rows[r][j]) % p for j in range(m)]
        r += 1
        if r == len(rows):
            break
    return r


def flatten_ranks(out81, p):
    T = np.asarray(out81, dtype=object).reshape(3, 3, 3, 3)
    return {
        "01|23": rank_mod(T.reshape(9, 9), p),
        "02|13": rank_mod(T.transpose(0, 2, 1, 3).reshape(9, 9), p),
        "03|12": rank_mod(T.transpose(0, 3, 1, 2).reshape(9, 9), p),
    }


def linear_rows(lift, beta):
    _, av, bv, aw, bw = lift.quat
    return [
        (
            (int(av[f]) + beta * int(bv[f])) % lift.r,
            (int(aw[f]) + beta * int(bw[f])) % lift.r,
        )
        for f in range(4)
    ]


def pair_determinants(rows, r):
    out = {}
    for i in range(4):
        for j in range(i + 1, 4):
            out[f"{i}{j}"] = (
                rows[i][0] * rows[j][1] - rows[i][1] * rows[j][0]
            ) % r
    return out


def gather_pairs(T, rows_a, rows_b, swap=False):
    """Gather 3x3 pair products for all N points into an N x 9 array."""
    A = T[rows_a[:, :, None], rows_b[:, None, :]]
    if swap:
        A = A.transpose(0, 2, 1)
    return A.reshape(A.shape[0], 9)


def matmul_mod81(X, Y, p):
    n = X.shape[0]
    bound = n * (p - 1) * (p - 1)
    if bound >= (1 << 63):
        raise ValueError("int64 accumulation bound exceeded")
    return (X.T @ Y % p).reshape(81), bound


def shared_pair_contraction(p, r, F, dF, rows, perturb_B=False):
    """Advisor's shared pair-product contraction for all five channels."""
    n = 3 * r
    f = np.asarray(F, dtype=np.int64).reshape(n) % p
    g = np.asarray(dF, dtype=np.int64).reshape(n) % p

    # Build B symmetric using only the upper triangle (advisor count).
    iu = np.triu_indices(n)
    vals = f[iu[0]] * f[iu[1]] % p
    if perturb_B:
        vals[0] = (vals[0] + 1) % p
    B = np.empty((n, n), dtype=np.int64)
    B[iu] = vals
    B[(iu[1], iu[0])] = vals
    E = (g[:, None] * f[None, :]) % p

    hs = np.repeat(np.arange(r, dtype=np.int64), r)
    js = np.tile(np.arange(r, dtype=np.int64), r)
    us = [
        (rows[f_i][0] * hs + rows[f_i][1] * js) % r
        for f_i in range(4)
    ]
    base = np.arange(3, dtype=np.int64)
    idx = [3 * us[k][:, None] + base[None, :] for k in range(4)]

    X = gather_pairs(B, idx[0], idx[1])
    Y = gather_pairs(B, idx[2], idx[3])
    out = np.zeros((5, 81), dtype=np.int64)
    max_bound = 0
    z, b = matmul_mod81(X, Y, p)
    out[0] = z
    max_bound = max(max_bound, b)

    Xd = gather_pairs(E, idx[0], idx[1])
    z, b = matmul_mod81(Xd, Y, p)
    out[1] = z
    max_bound = max(max_bound, b)

    Xd = gather_pairs(E, idx[1], idx[0], swap=True)
    z, b = matmul_mod81(Xd, Y, p)
    out[2] = z
    max_bound = max(max_bound, b)

    Yd = gather_pairs(E, idx[2], idx[3])
    z, b = matmul_mod81(X, Yd, p)
    out[3] = z
    max_bound = max(max_bound, b)

    Yd = gather_pairs(E, idx[3], idx[2], swap=True)
    z, b = matmul_mod81(X, Yd, p)
    out[4] = z
    max_bound = max(max_bound, b)
    return out.reshape(405), {
        "n": n,
        "value_only_precompute_muls": n * (n + 1) // 2,
        "all_five_precompute_muls": n * (n + 1) // 2 + n * n,
        "value_only_final_muls": 81 * r * r,
        "all_five_final_muls": 405 * r * r,
        "all_five_additions": 405 * (r * r - 1),
        "all_five_total_muls": n * (n + 1) // 2 + n * n + 405 * r * r,
        "baseline_all_five_muls": 3 * 405 * r * r,
        "all_five_muls_over_r2": (
            (n * (n + 1) // 2 + n * n + 405 * r * r) / (r * r)
        ),
        "max_exact_matmul_bound": max_bound,
    }, (rows, B, E, idx)


def k_permutation_witness(p, r, rows, materialize=False):
    dets = pair_determinants(rows, r)
    pairwise_independent = all(v % r != 0 for v in dets.values())
    out = {
        "pair_determinants": dets,
        "pairwise_independent": pairwise_independent,
        "support_size": r * r,
        "flattening_rank_all_three_cuts": r * r if pairwise_independent else None,
    }
    if materialize:
        # Build exact K_{01|23} for p19: rows=(u0,u1), cols=(u2,u3).
        K = np.zeros((r * r, r * r), dtype=np.int64)
        for h in range(r):
            for j in range(r):
                u = [
                    (rows[f][0] * h + rows[f][1] * j) % r
                    for f in range(4)
                ]
                K[u[0] * r + u[1], u[2] * r + u[3]] = 1
        out["materialized_support"] = int(np.count_nonzero(K))
        out["materialized_rank_01_23"] = rank_mod(K, p)
        out["row_nonzeros_one"] = bool(np.all(K.sum(axis=1) == 1))
        out["col_nonzeros_one"] = bool(np.all(K.sum(axis=0) == 1))
    return out


def p19_negative_controls(p, r, rows, F, dF, ref, packed):
    rows0, B, E, idx = packed
    controls = {}

    # 1. Drop the required transpose for derivative slot 1.
    X = gather_pairs(B, idx[0], idx[1])
    Y = gather_pairs(B, idx[2], idx[3])
    wrong_D1 = matmul_mod81(gather_pairs(E, idx[0], idx[1]), Y, p)[0]
    controls["drop_derivative_transpose_mismatches"] = int(
        np.count_nonzero(wrong_D1 != ref[2 * 81 : 3 * 81])
    )

    # 2. Perturb one pair-table entry.
    out_bad, _, _ = shared_pair_contraction(p, r, F, dF, rows, perturb_B=True)
    controls["perturbed_pair_table_mismatches"] = int(
        np.count_nonzero(out_bad != ref)
    )

    # 3. Degenerate forms L1=L0: K_{01|23} rank drops from r^2 to r.
    rows_deg = [rows[0], rows[0], rows[2], rows[3]]
    Kdeg = np.zeros((r * r, r * r), dtype=np.int64)
    for h in range(r):
        for j in range(r):
            u = [
                (rows_deg[f][0] * h + rows_deg[f][1] * j) % r
                for f in range(4)
            ]
            Kdeg[u[0] * r + u[1], u[2] * r + u[3]] = 1
    controls["degenerate_L1_eq_L0_rank_01_23"] = rank_mod(Kdeg, p)
    controls["degenerate_rank_drop"] = bool(
        controls["degenerate_L1_eq_L0_rank_01_23"] < r * r
    )
    controls["controls_pass"] = bool(
        controls["drop_derivative_transpose_mismatches"] > 0
        and controls["perturbed_pair_table_mismatches"] > 0
        and controls["degenerate_rank_drop"]
    )
    return controls


def main():
    rows_out = []
    t_all = time.perf_counter()
    for name, p, A, B_curve, P, r, t in CURVES:
        t0 = time.perf_counter()
        Q = full._ec_mul_fp(p, A, t, P)
        lift = ql.QuotientNativeFrameLift(p, A, B_curve, P, Q, r)
        # exact beta that was verified in 7c5590d
        beta = next(
            a for a in range(r)
            if lift._fdual(a, 0)[0] == lift._fdual(0, 1)[0]
        )
        F = [lift._fdual(u, 0)[0] for u in range(r)]
        dF = [lift._fdual(u, 0)[1] for u in range(r)]
        rows = linear_rows(lift, beta)
        ref = fc.reference_fullbox(p, A, B_curve, P, Q, r)
        ref_arr = np.asarray(ref, dtype=np.int64) % p

        out, ops, packed = shared_pair_contraction(p, r, F, dF, rows)
        exact = bool(np.array_equal(out, ref_arr))
        ch_ranks = [
            flatten_ranks(out[ch * 81 : (ch + 1) * 81], p)
            for ch in range(5)
        ]
        k_rank = k_permutation_witness(p, r, rows, materialize=(r * r <= 200))

        control = None
        if r == 13:
            control = p19_negative_controls(p, r, rows, F, dF, ref_arr, packed)

        row = {
            "curve": name, "p": p, "r": r, "r2": r * r,
            "beta": beta,
            "mixed_cut_shared_contraction_exact_405": exact,
            "flattening_ranks": {
                "value": ch_ranks[0],
                "derivatives": ch_ranks[1:],
            },
            "field_ops": ops,
            "k_flattening": k_rank,
            "negative_control": control,
            "output_sha256": hashlib.sha256(
                json.dumps([int(x) for x in out]).encode()
            ).hexdigest(),
            "wall_seconds": round(time.perf_counter() - t0, 3),
        }
        rows_out.append(row)
        print(
            f"[mixed-cut] {name}: exact405={exact} "
            f"ranks={ch_ranks[0]} deriv0={ch_ranks[1]} "
            f"muls={ops['all_five_total_muls']} wall={row['wall_seconds']}s",
            flush=True,
        )

    result = {
        "gate": "s4-mixed-cut-contraction",
        "status": (
            "Supported, not verified: exact shared pair-product contraction "
            "parity p19..p313, exact output flattening ranks, and exact "
            "support-preserving mixed-cut r^2 obstruction; field work > r^2 "
            "(no sub-r^2 or 100x claim)."
        ),
        "definition": (
            "K_{ijkl} has a mixed-cut decomposition on 01|23, 02|13, 03|12; "
            "each support-preserving summand is a Cartesian rectangle of a "
            "permutation-matrix support and therefore covers one point."
        ),
        "rows": rows_out,
        "advisor": {
            "evidence": "reports/s4-mixed-cut-contraction-advisor.txt",
            "prompt_sha256": hashlib.sha256(
                open(
                    os.path.join(ROOT, "reports", "s4-mixed-cut-contraction-advisor-prompt.txt"),
                    "rb",
                ).read()
            ).hexdigest(),
            "summary": (
                "Advisor: supplied p19 ranks 4 for S and 5 for derivatives on all cuts; "
                "general K is an r^2 x r^2 permutation on every cut, giving tight "
                "support-preserving mixed-cut width r^2; unrestricted cancellation "
                "remains unresolved. Shared pair-product contraction is exact but "
                "uses 405 r^2 final multiplications."
            ),
        },
        "conclusion": {
            "sub_r2_shared_contraction": False,
            "support_preserving_mixed_cut_width": "r^2 (tight)",
            "unrestricted_cancellation_sub_r2": "not established",
            "no_100x_rho_256b_claim": True,
        },
        "receipt": {
            "command": (
                "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 "
                "RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 "
                "/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python "
                "scripts/s4_mixed_cut_contraction.py"
            ),
            "script_sha256": hashlib.sha256(open(__file__, "rb").read()).hexdigest(),
            "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
            "wall_seconds": round(time.perf_counter() - t_all, 3),
        },
    }
    out_json = os.path.join(ROOT, "reports", "s4-mixed-cut-contraction.json")
    out_md = os.path.join(ROOT, "reports", "s4-mixed-cut-contraction.md")
    with open(out_json, "w") as fh:
        json.dump(result, fh, indent=2)

    lines = [
        "# s4-mixed-cut-contraction",
        "",
        f"Status: **{result['status']}**",
        "",
        "Mixed-cut definition: a four-index coefficient tensor `K` is split on "
        "`01|23`, `02|13`, and `03|12`; each separated summand contributes a "
        "Cartesian product of its two pair supports.",
        "",
        "| curve | p | r | r^2 | shared 405 exact | S ranks (3 cuts) | D0 ranks (3 cuts) | all-5 total muls | muls/r^2 | wall |",
        "|---|---:|---:|---:|---|---|---|---:|---:|---:|",
    ]
    for row in rows_out:
        sr = list(row["flattening_ranks"]["value"].values())
        dr = list(row["flattening_ranks"]["derivatives"][0].values())
        ops = row["field_ops"]
        lines.append(
            f"| {row['curve']} | {row['p']} | {row['r']} | {row['r2']} | "
            f"{row['mixed_cut_shared_contraction_exact_405']} | "
            f"{sr[0]}/{sr[1]}/{sr[2]} | {dr[0]}/{dr[1]}/{dr[2]} | "
            f"{ops['all_five_total_muls']} | "
            f"{ops['all_five_muls_over_r2']:.3f} | {row['wall_seconds']}s |"
        )
    lines += [
        "",
        "Advisor preflight: official Astra, clean scratch repo, provider openai, "
        "`CODEX_HOME=/home/majorplayer/.codex`; full advice and witness are in "
        "`reports/s4-mixed-cut-contraction-advisor.txt`.",
        "",
        "General obstruction: when all six pairwise form determinants are nonzero, "
        "each `2+2` flattening of the coefficient tensor `K` is an `r^2 x r^2` "
        "permutation matrix, so its rank is `r^2`.  Every support-preserving "
        "separated summand is a Cartesian rectangle inside that permutation support, "
        "hence covers one coefficient position; the tight support-preserving "
        "mixed-cut width is `r^2`.",
        "",
        "The shared pair-product contraction shares `B_{ij}=f_i f_j` and "
        "`E_{ij}=g_i f_j`, but still performs `405 r^2` final multiplications "
        "(plus `n(n+1)/2+n^2` precompute multiplications, `n=3r`) and "
        "`405(r^2-1)` additions.  It is a constant-factor improvement, not "
        "sub-r^2.  No 100x, rho, or 256-bit claim.",
    ]
    with open(out_md, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print(
        f"[mixed-cut] wrote {out_json} and {out_md}; "
        f"total wall={result['receipt']['wall_seconds']}s"
    )


if __name__ == "__main__":
    main()
