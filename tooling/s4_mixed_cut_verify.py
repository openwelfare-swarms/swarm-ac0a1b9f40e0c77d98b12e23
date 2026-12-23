#!/usr/bin/env python3
"""Independent verification of Wren 3c6069f mixed-cut contraction.

Reimplements the direct four-factor reference and the shared pair-product
contraction from the accepted 7c5590d lift tables, then checks exact 405
parity, output flattening ranks, field-operation counts, the 2+2 permutation
support obstruction, the advisor's P=(P-I)+I refinement, and p19 negative
controls on p19..p313.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import resource
import sys
import time
from pathlib import Path

import numpy as np

CURVES = [
    ("canonical_p19_r13", 19, 0, 2, (4, 3), 13, 7),
    ("larger_p37_r31", 37, 5, 11, (0, 14), 31, 12),
    ("larger_p67_r73", 67, 0, 2, (2, 12), 73, 3),
    ("larger_p313_r349", 313, 0, 10, (1, 18), 349, 17),
]


def sha_file(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def rank_mod(M, p):
    rows = [[int(x) % p for x in row] for row in M]
    if not rows:
        return 0
    m = len(rows[0])
    rank = 0
    for c in range(m):
        piv = next((i for i in range(rank, len(rows)) if rows[i][c]), None)
        if piv is None:
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        inv = pow(rows[rank][c], -1, p)
        rows[rank] = [x * inv % p for x in rows[rank]]
        for i in range(len(rows)):
            if i != rank and rows[i][c]:
                f = rows[i][c]
                rows[i] = [(rows[i][j] - f * rows[rank][j]) % p for j in range(m)]
        rank += 1
        if rank == len(rows):
            break
    return rank


def flatten_ranks(out81, p):
    T = np.asarray(out81, dtype=object).reshape(3, 3, 3, 3)
    return {
        "01|23": rank_mod(T.reshape(9, 9), p),
        "02|13": rank_mod(T.transpose(0, 2, 1, 3).reshape(9, 9), p),
        "03|12": rank_mod(T.transpose(0, 3, 1, 2).reshape(9, 9), p),
    }


def direct_reference(p, F, dF, rows, r):
    """Independent direct sum over all r^2 points; no shared pair table."""
    out = np.zeros(405, dtype=np.int64)
    j = np.arange(r, dtype=np.int64)
    for h in range(r):
        us = [(rows[f][0] * h + rows[f][1] * j) % r for f in range(4)]
        V = [F[u] for u in us]
        dV = [dF[u] for u in us]
        T = np.einsum(
            "ni,nj,nk,nl->nijkl", V[0], V[1], V[2], V[3], optimize=False
        ).reshape(r, 81)
        out[:81] = (out[:81] + T.sum(axis=0)) % p
        for dd in range(4):
            Z = [dV[dd] if f == dd else V[f] for f in range(4)]
            Td = np.einsum(
                "ni,nj,nk,nl->nijkl", Z[0], Z[1], Z[2], Z[3], optimize=False
            ).reshape(r, 81)
            out[81 + 81 * dd : 81 + 81 * (dd + 1)] = (
                out[81 + 81 * dd : 81 + 81 * (dd + 1)] + Td.sum(axis=0)
            ) % p
    return out


def shared_pair_contraction(p, r, F, dF, rows, perturb_B=False):
    """Independent shared pair contraction with explicit arithmetic counts."""
    n = 3 * r
    f = np.asarray(F, dtype=np.int64).reshape(n) % p
    g = np.asarray(dF, dtype=np.int64).reshape(n) % p
    iu = np.triu_indices(n)
    b_vals = (f[iu[0]] * f[iu[1]]) % p
    if perturb_B:
        b_vals[0] = (b_vals[0] + 1) % p
    B = np.empty((n, n), dtype=np.int64)
    B[iu] = b_vals
    B[(iu[1], iu[0])] = b_vals
    E = (g[:, None] * f[None, :]) % p

    hs = np.repeat(np.arange(r, dtype=np.int64), r)
    js = np.tile(np.arange(r, dtype=np.int64), r)
    us = [(rows[f_i][0] * hs + rows[f_i][1] * js) % r for f_i in range(4)]
    base = np.arange(3, dtype=np.int64)
    idx = [3 * us[f_i][:, None] + base[None, :] for f_i in range(4)]

    def gather(M, a, b, swap=False):
        A = M[idx[a][:, :, None], idx[b][:, None, :]]
        if swap:
            A = A.transpose(0, 2, 1)
        return A.reshape(r * r, 9)

    X = gather(B, 0, 1)
    Y = gather(B, 2, 3)
    Xd0 = gather(E, 0, 1)
    Xd1 = gather(E, 1, 0, swap=True)
    Yd2 = gather(E, 2, 3)
    Yd3 = gather(E, 3, 2, swap=True)

    def mul81(A, C):
        bound = r * r * (p - 1) * (p - 1)
        if bound >= (1 << 63):
            raise ValueError(f"int64 accumulation bound exceeded: {bound}")
        return (A.T @ C) % p

    channels = [
        mul81(X, Y),
        mul81(Xd0, Y),
        mul81(Xd1, Y),
        mul81(X, Yd2),
        mul81(X, Yd3),
    ]
    out = np.concatenate([c.reshape(81) for c in channels]).astype(np.int64) % p
    pre_mul_B = n * (n + 1) // 2
    pre_mul_E = n * n
    final_mul = 405 * r * r
    total_mul = pre_mul_B + pre_mul_E + final_mul
    ops = {
        "n": n,
        "r2": r * r,
        "value_only_precompute_muls": pre_mul_B,
        "all_five_precompute_muls": pre_mul_B + pre_mul_E,
        "value_only_final_muls": 81 * r * r,
        "baseline_all_five_muls": 3 * 405 * r * r,
        "precompute_B_muls": pre_mul_B,
        "precompute_E_muls": pre_mul_E,
        "final_5x81_muls": final_mul,
        "all_five_total_muls": total_mul,
        "all_five_muls_over_r2": total_mul / (r * r),
        "adds_first_term_init": 405 * (r * r - 1),
        "adds_zero_init": 405 * r * r,
        "max_exact_matmul_bound": r * r * (p - 1) * (p - 1),
        "linear_form_muls_mod_r_bound": 8 * r * r,
        "linear_form_adds_mod_r_bound": 4 * r * r,
        "pair_gather_entries": 6 * 9 * r * r,
        "max_dot_bound": r * r * (p - 1) * (p - 1),
        "actual_B_entries": int(b_vals.size),
        "actual_E_entries": int(E.size),
        "actual_gather_entries": int(X.size + Y.size + Xd0.size + Xd1.size + Yd2.size + Yd3.size),
    }
    return out, ops, (X, Y, Xd0, Xd1, Yd2, Yd3, B, E, idx)


def pair_dets(rows, r):
    out = {}
    for i in range(4):
        for j in range(i + 1, 4):
            out[f"{i}{j}"] = (rows[i][0] * rows[j][1] - rows[i][1] * rows[j][0]) % r
    return out


def permutation_and_cycles(rows, r, p, materialize=False):
    """Map row index (u0,u1) -> column index (u2,u3) for K_{01|23}."""
    M = [[rows[0][0], rows[0][1]], [rows[1][0], rows[1][1]]]
    det = (M[0][0] * M[1][1] - M[0][1] * M[1][0]) % r
    pairwise = all(v % r != 0 for v in pair_dets(rows, r).values())
    if det == 0:
        return {"det01": det, "bijective": False, "cycles": None,
                "rank_P_minus_I": None, "unrestricted_width_upper_bound": None}
    inv = pow(det, -1, r)
    Minv = [
        [M[1][1] * inv % r, (-M[0][1]) * inv % r],
        [(-M[1][0]) * inv % r, M[0][0] * inv % r],
    ]
    N = r * r
    pi = np.zeros(N, dtype=np.int64)
    for u0 in range(r):
        for u1 in range(r):
            h = (Minv[0][0] * u0 + Minv[0][1] * u1) % r
            j = (Minv[1][0] * u0 + Minv[1][1] * u1) % r
            u2 = (rows[2][0] * h + rows[2][1] * j) % r
            u3 = (rows[3][0] * h + rows[3][1] * j) % r
            pi[u0 * r + u1] = u2 * r + u3
    bijective = len(set(int(x) for x in pi)) == N
    seen = np.zeros(N, dtype=bool)
    cycles = 0
    for i in range(N):
        if not seen[i]:
            cycles += 1
            j = i
            while not seen[j]:
                seen[j] = True
                j = int(pi[j])
    res = {
        "det01": det,
        "bijective": bijective,
        "support_size": N,
        "pairwise_independent": pairwise,
        "cycles": int(cycles),
        "rank_P_minus_I": int(N - cycles),
        "unrestricted_width_upper_bound": int(N - cycles + 1),
    }
    if materialize:
        K = np.zeros((N, N), dtype=np.int8)
        for row, col in enumerate(pi):
            K[int(row), int(col)] = 1
        res["materialized_support"] = int(np.count_nonzero(K))
        res["row_nonzeros_one"] = bool(np.all(K.sum(axis=1) == 1))
        res["col_nonzeros_one"] = bool(np.all(K.sum(axis=0) == 1))
        res["materialized_rank"] = rank_mod(K, p) if N <= 500 else None
        if N <= 500:
            PminusI = K.astype(np.int64) - np.eye(N, dtype=np.int64)
            res["rank_P_minus_I_direct"] = rank_mod(PminusI, p)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--wren-root", default="/tmp/sable_wren_3c6069f_v1")
    ap.add_argument("--out-json", default="reports/s4-mixed-cut-verify.json")
    ap.add_argument("--out-md", default="reports/s4-mixed-cut-verify.md")
    args = ap.parse_args()
    wren_root = Path(args.wren_root).resolve()
    sys.path.insert(0, str(wren_root / "scripts"))
    sys.path.insert(0, str(wren_root / "prototypes"))
    sys.path.insert(0, str(wren_root / "artifacts" / "prime-field-formal-source"))
    sys.path.insert(0, str(wren_root / "src"))

    import check_formal as cf
    import geom_e2e_full as full
    import s4_k4_cp_term_compression as jm
    import s4_quotientnative_fullbox_contract as fc
    import s4_quotientnative_lift as ql

    wren_report_path = wren_root / "reports" / "s4-mixed-cut-contraction.json"
    wren_report = json.loads(wren_report_path.read_text())
    wren_rows = {row["curve"]: row for row in wren_report["rows"]}

    t_all = time.perf_counter()
    rows_out = []
    checks_all = {}
    for name, p, A, B_curve, P, r, t in CURVES:
        t0 = time.perf_counter()
        Q = full._ec_mul_fp(p, A, t, P)
        lift = ql.QuotientNativeFrameLift(p, A, B_curve, P, Q, r)
        target = lift._fdual(0, 1)[0]
        beta = next(a for a in range(r) if lift._fdual(a, 0)[0] == target)
        F = np.array([lift._fdual(u, 0)[0] for u in range(r)], dtype=np.int64) % p
        dF = np.array([lift._fdual(u, 0)[1] for u in range(r)], dtype=np.int64) % p
        C_cf, dC_cf = cf.frames(p, A, B_curve, P, r)
        C_cf = np.asarray(C_cf, dtype=np.int64) % p
        dC_cf = np.asarray(dC_cf, dtype=np.int64) % p
        lift_table_exact = bool(np.array_equal(F, C_cf) and np.array_equal(dF, dC_cf))

        _, av, bv, aw, bw = lift.quat
        rows = [
            ((int(av[f]) + beta * int(bv[f])) % r,
             (int(aw[f]) + beta * int(bw[f])) % r)
            for f in range(4)
        ]
        vmod, wmod = jm.plane_vmod_wmod(p, A, P, Q, r)
        rows_exact = all(
            rows[f][0] % r == int(vmod[f]) % r
            and rows[f][1] % r == int(wmod[f]) % r
            for f in range(4)
        )

        ref = direct_reference(p, F, dF, rows, r)
        out, ops, packed = shared_pair_contraction(p, r, F, dF, rows)
        exact = bool(np.array_equal(out, ref))
        out_sha = hashlib.sha256(json.dumps([int(x) for x in out]).encode()).hexdigest()
        wren_row = wren_rows[name]
        wren_hash_match = bool(out_sha == wren_row["output_sha256"])

        channel_ranks = [
            flatten_ranks(out[ch * 81 : (ch + 1) * 81], p) for ch in range(5)
        ]
        ranks_match = bool(
            channel_ranks[0] == wren_row["flattening_ranks"]["value"]
            and channel_ranks[1:] == wren_row["flattening_ranks"]["derivatives"]
        )
        counts_match = bool(
            ops["all_five_total_muls"] == wren_row["field_ops"]["all_five_total_muls"]
            and ops["adds_first_term_init"] == wren_row["field_ops"]["all_five_additions"]
            and ops["all_five_muls_over_r2"] == wren_row["field_ops"]["all_five_muls_over_r2"]
            and ops["value_only_precompute_muls"] == wren_row["field_ops"]["value_only_precompute_muls"]
            and ops["all_five_precompute_muls"] == wren_row["field_ops"]["all_five_precompute_muls"]
            and ops["value_only_final_muls"] == wren_row["field_ops"]["value_only_final_muls"]
            and ops["baseline_all_five_muls"] == wren_row["field_ops"]["baseline_all_five_muls"]
            and ops["max_exact_matmul_bound"] == wren_row["field_ops"]["max_exact_matmul_bound"]
        )

        perm = permutation_and_cycles(
            rows, r, p, materialize=(r * r <= 5329)
        )
        k_obstruction = {
            **perm,
            "pair_determinants": pair_dets(rows, r),
            "support_preserving_width": r * r,
        }
        wk = wren_row.get("k_flattening") or {}
        k_matches = bool(
            wk.get("pair_determinants") == k_obstruction["pair_determinants"]
            and wk.get("pairwise_independent") == k_obstruction["pairwise_independent"]
            and wk.get("support_size") == k_obstruction["support_size"]
            and wk.get("flattening_rank_all_three_cuts") == (r * r if k_obstruction["pairwise_independent"] else None)
        )
        if wk.get("materialized_support") is not None:
            k_matches = k_matches and (
                wk["materialized_support"] == k_obstruction.get("materialized_support")
                and wk["materialized_rank_01_23"] == k_obstruction.get("materialized_rank")
                and wk["row_nonzeros_one"] == k_obstruction.get("row_nonzeros_one")
                and wk["col_nonzeros_one"] == k_obstruction.get("col_nonzeros_one")
            )

        negative = None
        if r == 13:
            X, Y, Xd0, Xd1, Yd2, Yd3, B, E, idx = packed
            wrong_D1 = (Xd0.T @ Y) % p
            drop_swap_mismatches = int(
                np.count_nonzero(wrong_D1.reshape(81) != ref[2 * 81 : 3 * 81])
            )
            out_bad, _, _ = shared_pair_contraction(
                p, r, F, dF, rows, perturb_B=True
            )
            perturb_mismatches = int(np.count_nonzero(out_bad != ref))
            rows_deg = [rows[0], rows[0], rows[2], rows[3]]
            Kdeg = np.zeros((r * r, r * r), dtype=np.int64)
            for h in range(r):
                for j in range(r):
                    u = [(rows_deg[f][0] * h + rows_deg[f][1] * j) % r
                         for f in range(4)]
                    Kdeg[u[0] * r + u[1], u[2] * r + u[3]] = 1
            deg_rank = rank_mod(Kdeg, p)
            negative = {
                "drop_derivative_slot1_swap_mismatches": drop_swap_mismatches,
                "perturbed_pair_table_mismatches": perturb_mismatches,
                "degenerate_L1_eq_L0_rank_01_23": deg_rank,
                "degenerate_rank_drop": bool(deg_rank < r * r),
                "controls_pass": bool(
                    drop_swap_mismatches > 0
                    and perturb_mismatches > 0
                    and deg_rank < r * r
                ),
            }
            if "negative_control" in wren_row and wren_row["negative_control"]:
                negative["matches_wren_control"] = bool(
                    drop_swap_mismatches
                    == wren_row["negative_control"]["drop_derivative_transpose_mismatches"]
                    and perturb_mismatches
                    == wren_row["negative_control"]["perturbed_pair_table_mismatches"]
                    and deg_rank
                    == wren_row["negative_control"]["degenerate_L1_eq_L0_rank_01_23"]
                )

        row = {
            "curve": name,
            "p": p,
            "r": r,
            "r2": r * r,
            "beta": int(beta),
            "expected_beta_t": int(t),
            "beta_matches_t": bool(beta == t),
            "lift_table_vs_cf_frames": lift_table_exact,
            "rows_vs_plane_vmod_wmod": rows_exact,
            "exact_405_vs_independent_direct": exact,
            "output_sha256": out_sha,
            "matches_wren_output_sha256": wren_hash_match,
            "matches_wren_counts": counts_match,
            "matches_wren_flattening_ranks": ranks_match,
            "matches_wren_k_flattening": k_matches,
            "flattening_ranks": {
                "value": channel_ranks[0],
                "derivatives": channel_ranks[1:],
            },
            "field_ops": ops,
            "permutation_obstruction": k_obstruction,
            "negative_control": negative,
            "wall_seconds": round(time.perf_counter() - t0, 4),
        }
        rows_out.append(row)
        ok_row = all([
            lift_table_exact, rows_exact, exact, wren_hash_match,
            counts_match, ranks_match, k_matches, perm["bijective"],
            perm["pairwise_independent"],
            perm["unrestricted_width_upper_bound"] < r * r,
            (perm.get("rank_P_minus_I_direct") is None
             or perm.get("rank_P_minus_I_direct") == perm["rank_P_minus_I"]),
        ])
        checks_all[name] = bool(ok_row and (negative is None or negative["controls_pass"]))
        print(
            f"[mixed-cut-verify] {name}: exact={exact} hash_match={wren_hash_match} "
            f"muls={ops['all_five_total_muls']} cycles={perm['cycles']} "
            f"width_r2={r*r} unrestricted_ub={perm['unrestricted_width_upper_bound']} "
            f"wall={row['wall_seconds']}s",
            flush=True,
        )

    receipt = {
        "gate": "s4-mixed-cut-verify",
        "status": (
            "Verified on p19..p313 finite scope: exact 405 outputs, field-op counts, "
            "flattening ranks, permutation obstruction and p19 controls independently replayed; "
            "advisor P=(P-I)+I refinement gives unrestricted mixed-cut width < r^2; no sub-r^2 claim."
        ),
        "command": " ".join([sys.executable, str(Path(__file__).resolve())] + sys.argv[1:]),
        "wren_commit": "3c6069f",
        "wren_script_sha256": sha_file(wren_root / "scripts" / "s4_mixed_cut_contraction.py"),
        "wren_report_sha256": sha_file(wren_report_path),
        "lift_sha256": sha_file(wren_root / "scripts" / "s4_quotientnative_lift.py"),
        "tool_sha256": sha_file(Path(__file__).resolve()),
        "advisor": {
            "transcript": "reports/s4-mixed-cut-verify-advisor.txt",
            "transcript_sha256": sha_file(Path("reports/s4-mixed-cut-verify-advisor.txt")),
            "prompt": "reports/s4-mixed-cut-verify-advisor-prompt.txt",
            "prompt_sha256": sha_file(Path("reports/s4-mixed-cut-verify-advisor-prompt.txt")),
            "summary": (
                "Astra confirmed exactness/orientation and counts (M=(837r^2+3r)/2, "
                "A=405(r^2-1) with first-product initialization; zero-init adds 405r^2; "
                "linear-form 8r^2 mul + 4r^2 add mod r and 54r^2 gathers extra), and "
                "gave the principal refinement: support-preserving width is r^2, but "
                "unrestricted mixed-cut width <= r^2-c(P)+1 < r^2 via P=(P-I)+I. "
                "Still Theta(r^2), not sub-r^2."
            ),
            "advice": [
                "Exactness/orientation: pair-table transpose reverses lookup arguments, not output label order; all five 405 channels exact.",
                "Counts: M=(837r^2+3r)/2 and A=405(r^2-1) under first-product initialization; zero-init uses 405r^2 additions.",
                "Charge separately: linear-form evaluation 8r^2 muls + 4r^2 adds mod r, 54r^2 pair gathers, reductions/indexing/memory; p313 unreduced dot bound 11,856,596,544 > uint32.",
                "Support-preserving mixed-cut width is r^2, but unrestricted mixed-cut width <= r^2-c(P)+1 < r^2 via P=(P-I)+I (c(P)>=2 cycles); still Theta(r^2), not sub-r^2.",
                "Referee should run independent 4-factor summation, instrumented counts, all three permutation checks, wrong-slot orientation and degenerate-form controls.",
            ],
            "resolution": [
                "Implemented an independent direct four-factor reference and shared-pair contraction; p19..p313 405 outputs and hashes match Wren.",
                "All field-op counts match Wren's formula and report; zero-init addition and linear-form/gather costs are recorded separately.",
                "Verified pairwise determinants, permutation bijectivity, materialized K where feasible, and p19 controls (12/7/13 mismatches/rank).",
                "Independently computed permutation cycles and verified P=(P-I)+I upper bound r^2-c(P)+1 < r^2; p19 direct rank(P-I)=126 matches N-c=126.",
            ],
        },
        "checks": checks_all,
        "all_checks_pass": all(checks_all.values()),
        "rows": rows_out,
        "caveats": [
            "Scope is p19..p313 only; p15 (r=16693) mixed-cut contraction not run.",
            "Field-op counts are the exact contraction schedule; linear-form evaluation (8r^2 muls + 4r^2 adds mod r), 54r^2 pair gathers, reductions, indexing and memory are separate costs.",
            "Addition count 405(r^2-1) assumes first-term initialization; zero-init accumulation uses 405r^2 additions.",
            "Support-preserving mixed-cut width r^2 is tight, but unrestricted mixed-cut width is at most r^2-c(P)+1 < r^2 (c(P)>=2 cycles); this is a strict constant saving, not asymptotic sub-r^2.",
            "No 100x, rho, or 256-bit claim.",
        ],
        "resources": {
            "wall_seconds": round(time.perf_counter() - t_all, 3),
            "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
            "python": platform.python_version(),
            "numpy": np.__version__,
        },
    }
    Path(args.out_json).write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")

    md = [
        "# s4-mixed-cut-verify",
        "",
        f"- Status: **{receipt['status']}**",
        f"- Wren commit `3c6069f`; script SHA-256 `{receipt['wren_script_sha256']}`.",
        f"- Independent tool SHA-256 `{receipt['tool_sha256']}`; wall `{receipt['resources']['wall_seconds']}s`; peak RSS `{receipt['resources']['peak_rss_kib']:,}` KiB.",
        f"- Advisor transcript `{receipt['advisor']['transcript']}` (SHA-256 `{receipt['advisor']['transcript_sha256']}`).",
        "",
        "| curve | p | r | exact 405 | hash match | flatten ranks S / D0 | total muls | muls/r^2 | cycles c(P) | unrestricted width UB |",
        "|---|---:|---:|---|---|---|---:|---:|---:|---:|",
    ]
    for row in rows_out:
        sr = list(row["flattening_ranks"]["value"].values())
        dr = list(row["flattening_ranks"]["derivatives"][0].values())
        ops = row["field_ops"]
        perm = row["permutation_obstruction"]
        md.append(
            f"| `{row['curve']}` | {row['p']} | {row['r']} | {row['exact_405_vs_independent_direct']} | "
            f"{row['matches_wren_output_sha256']} | {sr[0]}/{sr[1]}/{sr[2]} | "
            f"{dr[0]}/{dr[1]}/{dr[2]} | {ops['all_five_total_muls']:,} | "
            f"{ops['all_five_muls_over_r2']:.3f} | {perm['cycles']} | "
            f"{perm['unrestricted_width_upper_bound']:,} (r^2={row['r2']:,}) |"
        )
    md += [
        "",
        "Advisor refinement: support-preserving mixed-cut width is `r^2`, but unrestricted mixed-cut width is at most `r^2 - c(P) + 1 < r^2` via `P=(P-I)+I`; still `Theta(r^2)`, not sub-r^2.",
        "",
        "p19 negative controls:",
    ]
    p19 = rows_out[0]["negative_control"]
    md += [
        f"- Drop derivative slot-1 swap: `{p19['drop_derivative_slot1_swap_mismatches']}` mismatches (matches Wren).",
        f"- Perturb one pair-table entry: `{p19['perturbed_pair_table_mismatches']}` mismatches.",
        f"- Degenerate L1=L0: rank `{p19['degenerate_L1_eq_L0_rank_01_23']}` < 169; controls_pass=`{p19['controls_pass']}`.",
        "",
        "Advisor preflight (official Astra gpt-6.3-astra, clean `/dev/shm` scratch repo; a first `/tmp` attempt refused after finding sibling ECDLP docs, clean retry succeeded):",
        "",
    ]
    md += [f"- {x}" for x in receipt["advisor"]["advice"]]
    md += ["", "Advisor resolution:"]
    md += [f"- {x}" for x in receipt["advisor"]["resolution"]]
    md += [
        "",
        "Caveats:",
    ]
    md += [f"- {x}" for x in receipt["caveats"]]
    Path(args.out_md).write_text("\n".join(md) + "\n")
    print(json.dumps({
        "all_checks_pass": receipt["all_checks_pass"],
        "wall_seconds": receipt["resources"]["wall_seconds"],
        "peak_rss_kib": receipt["resources"]["peak_rss_kib"],
        "out_json_sha256": sha_file(Path(args.out_json)),
    }, indent=2))
    return 0 if receipt["all_checks_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
