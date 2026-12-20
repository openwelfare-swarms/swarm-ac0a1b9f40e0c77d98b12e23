#!/usr/bin/env python3
"""Eliminate hidden O(r^2) inner_inverse and p^2 norm_W setup in K4 recursion.

Usage:
    python scripts/s4_k4_hidden_setup_elimination.py /path/to/c878f7b/archive [--a3]

The prototype replaces two setup costs found by bc07ecf:
  * check_formal.get_tensor: use only 6 independent (of r) rows of the
    degree-2 frame matrix S and evaluate 6x6 tensor values on those rows.
    This recovers the identical K with O(r*6^2) row selection + constant
    6x6 algebra, eliminating r x (r+6) inner_inverse augmentation and r^2
    a/b/values arrays.
  * old._plane_label_setup: compute norm_W from three already-computed E[3]
    points instead of building an F.sq table over p^2 pairs.

It then runs the candidate's K4 terminal-to-U_{1,0} recursion before and
after the replacement on p=19/r=13, p=37/r=31, p=67/r=73, p=313/r=349 and
requires exact equality of all returned U_{1,0} tables and stats.
"""
from __future__ import annotations

import hashlib
import json
import resource
import sys
import time
from functools import cache
from itertools import combinations, product
from pathlib import Path

import numpy as np


def main() -> int:
    CAND = Path(sys.argv[1]).resolve()
    include_a3 = "--a3" in sys.argv
    ROOT = Path(__file__).resolve().parents[1]
    sys.path[:0] = [
        str(CAND / "prototypes"),
        str(CAND / "scripts"),
        str(CAND / "artifacts" / "prime-field-formal-source"),
        str(CAND / "src"),
    ]
    import check_formal as cf
    import formal_theta_interval_engine as old
    import geom_e2e_prototype as base
    import geom_e2e_full as full
    import s3_scalable_b as sb
    import s3_b_full_route as route
    import s4_k4_square_root_recursion as k4

    def assert_modmul_safe(p: int, dim: int) -> None:
        # All modular matrix products below are exact int64.
        assert p * p * dim < (1 << 63), (p, dim)

    def inv_square_mod(B, p):
        """Exact Gauss-Jordan inverse (mod p) with an overflow guard."""
        B = np.array(B, dtype=np.int64) % p
        n = B.shape[0]
        assert_modmul_safe(p, n)
        M = np.hstack([B, np.eye(n, dtype=np.int64)]) % p
        for col in range(n):
            q = next(r for r in range(col, n) if M[r, col] % p)
            if q != col:
                M[[col, q]] = M[[q, col]]
            inv = pow(int(M[col, col]), -1, p)
            M[col] = M[col] * inv % p
            for r in range(n):
                if r != col and M[r, col] % p:
                    M[r] = (M[r] - M[r, col] * M[col]) % p
        return M[:, n:] % p

    def find_indep_rows(S, p, width):
        """Select width linearly independent rows in O(n*width^2), no r^2."""
        n = S.shape[0]
        basis = []
        piv = []
        rows = []
        scanned = 0
        for idx in range(n):
            scanned = idx + 1
            v = S[idx].astype(np.int64).copy() % p
            for j, b in enumerate(basis):
                f = int(v[piv[j]]) % p
                if f:
                    v = (v - f * b) % p
            nz = np.flatnonzero(v)
            if nz.size:
                pr = int(nz[0])
                v = v * pow(int(v[pr]), -1, p) % p
                basis.append(v)
                piv.append(pr)
                rows.append(idx)
                if len(rows) == width:
                    break
        return rows, scanned

    def fast_get_tensor(C, p, stats=None):
        """Exact O(r) K recovery + fixed-grid lift; no r^2 values arrays."""
        if stats is None:
            stats = {}
        r = len(C)
        S = np.array(
            [cf.monomials(x, [0, 0, 0], 2, p)[0] for x in C],
            dtype=np.int64,
        )
        rows, scanned = find_indep_rows(S, p, 6)
        assert len(rows) == 6, (len(rows), rows)
        B = S[rows] % p
        Binv = inv_square_mod(B, p)
        BTinv = Binv.T % p
        K = np.zeros((3, 3, 6, 6), dtype=np.int64)
        for k in range(3):
            for l in range(3):
                T = np.empty((6, 6), dtype=np.int64)
                for a, ri in enumerate(rows):
                    for bb, rj in enumerate(rows):
                        T[a, bb] = (
                            int(C[(ri + rj) % r][k])
                            * int(C[(ri - rj) % r][l])
                            % p
                        )
                K[k, l] = Binv @ T % p @ BTinv % p
        stats.update(
            {
                "calls": stats.get("calls", 0) + 1,
                "basis_rows": rows,
                "rows_scanned": scanned,
                "row_pairs": 6 * 6,
                "raw_pair_entries": 3 * 3 * 6 * 6,
                "K_shape": list(K.shape),
            }
        )

        @cache
        def lift(d):
            if d == 1:
                return K[::-1, ::-1].reshape(9, 36)
            grid = [np.array((i, j, 1)) for i, j, _ in cf.labels(2 * d)]
            G = np.array(
                [cf.monomials(x, [0, 0, 0], 2, p)[0] for x in grid],
                dtype=np.int64,
            )
            H = np.array(
                [cf.monomials(x, [0, 0, 0], 2 * d, p)[0] for x in grid],
                dtype=np.int64,
            )
            # H is fixed size 15x15 (d=2), 45x45 (d=4), 153x153 (d=8),
            # independent of r.
            F = inv_square_mod(H, p)
            data = G @ K @ G.T % p
            pairs = [
                [i for i, kk in enumerate(e) for _ in range(kk)]
                for e in cf.labels(d)
            ]
            result = []
            for a, bb in product(pairs, repeat=2):
                val = np.ones((len(grid), len(grid)), dtype=np.int64)
                for i, j in zip(a, bb):
                    val = val * data[i, j] % p
                result.append(F @ val @ F.T % p)
            return np.array(result).reshape(len(pairs) ** 2, -1)

        return lift

    def norm_w_from_e3_points(F, A, B, Z, E3):
        """Compute norm_W from three E[3] points, with no p^2 search."""
        negZ = (Z[0], F.sub(F.zero(), Z[1]))
        xZ = Z[0]
        xx, yy = negZ
        m = F.mul(
            F.add(F.scale(3, F.mul(xx, xx)), (A, 0)),
            F.inv(F.scale(2, yy)),
        )
        c = F.sub(yy, F.mul(m, xx))
        cands = [
            P
            for P in E3
            if P is not None and P[0] != xZ and P != negZ and P != Z
        ]
        chosen = None
        G = None
        for comb in combinations(cands, 3):
            rows = [[F.one(), P[0], P[1]] for P in comb]
            M = [row[:] for row in rows]
            ok = True
            pivs = []
            for col in range(3):
                piv = next(
                    (r for r in range(len(pivs), 3) if M[r][col] != F.zero()),
                    None,
                )
                if piv is None:
                    ok = False
                    break
                M[len(pivs)], M[piv] = M[piv], M[len(pivs)]
                iv = F.inv(M[len(pivs)][col])
                M[len(pivs)] = [F.mul(iv, x) for x in M[len(pivs)]]
                for r in range(3):
                    if r != len(pivs) and M[r][col] != F.zero():
                        f = M[r][col]
                        M[r] = [
                            F.sub(M[r][cc], F.mul(f, M[len(pivs)][cc]))
                            for cc in range(3)
                        ]
                pivs.append(col)
            if ok:
                chosen = list(comb)
                G = rows
                break
        if G is None:
            return route.fast_norm_w(F, A, B, Z), 0, "fallback_fast_norm_w"
        M = [
            G[i] + [F.one() if i == j else F.zero() for j in range(3)]
            for i in range(3)
        ]
        for col in range(3):
            piv = next(r for r in range(col, 3) if M[r][col] != F.zero())
            M[col], M[piv] = M[piv], M[col]
            iv = F.inv(M[col][col])
            M[col] = [F.mul(iv, x) for x in M[col]]
            for r in range(3):
                if r != col and M[r][col] != F.zero():
                    f = M[r][col]
                    M[r] = [
                        F.sub(M[r][cc], F.mul(f, M[col][cc]))
                        for cc in range(6)
                    ]
        Ginv = [row[3:] for row in M]

        def val_h(T):
            return F.sub(F.sub(T[1], F.mul(m, T[0])), c)

        cols = []
        for i in range(3):
            vals = []
            for T in chosen:
                TZ = base.ec_add(F, A, T, Z)
                sZ = [F.one(), TZ[0], TZ[1]][i]
                vals.append(F.mul(val_h(T), sZ))
            coeff = []
            for rr in range(3):
                acc = F.zero()
                for j in range(3):
                    acc = F.add(acc, F.mul(Ginv[rr][j], vals[j]))
                coeff.append(acc)
            cols.append(coeff)
        W = [[cols[j][i] for j in range(3)] for i in range(3)]
        J = [
            [F.one(), F.zero(), F.zero()],
            [F.zero(), F.one(), F.zero()],
            [F.zero(), F.zero(), F.sub(F.zero(), F.one())],
        ]
        M3 = base.matmul(F, base.matmul(F, W, W), W)
        d = M3[0][0]
        assert all(
            M3[i][j] == (d if i == j else F.zero())
            for i in range(3)
            for j in range(3)
        )
        JMJ = base.matmul(F, base.matmul(F, J, W), J)
        JM = base.matmul(F, JMJ, W)
        cc = JM[0][0]
        assert all(
            JM[i][j] == (cc if i == j else F.zero())
            for i in range(3)
            for j in range(3)
        )
        return base.matscale(F, W, F.mul(cc, F.inv(d))), len(chosen), "e3_points"

    def fast_plane_label_setup(p, A, B, P, Q, r):
        F = base.make_F2(p)
        E3 = route._algebraic_e3_points_fast(p, A, B)
        U, V = next((U, V) for U in E3 for V in E3 if U[0] != V[0])
        WV, _, _ = norm_w_from_e3_points(F, A, B, V, E3)
        h0 = [F.sub(F.zero(), U[0]), F.one(), F.zero()]
        hs = [
            h0,
            base.matvec(F, WV, h0),
            base.matvec(F, WV, base.matvec(F, WV, h0)),
        ]
        y, C, dC = full._frames_y(p, A, B, P, r)
        ex = sb.extract_B(p, A, P, Q, r)
        return (
            F,
            y,
            C,
            dC,
            hs,
            ex["vmod"],
            ex["wmod"],
            ex["q"],
            ex["cols"],
            ex,
        )

    # Instrumented candidate returns its internal U_{1,0} tables.
    cand_path = CAND / "prototypes" / "s4_k4_square_root_recursion.py"
    src = cand_path.read_text()
    needle = '    return {\n        "name": curve["name"],'
    assert needle in src
    ns = {"__file__": str(cand_path), "__name__": "k4_setup_instrumented"}
    exec(
        compile(
            src.replace(needle, '    return res, {\n        "name": curve["name"],'),
            str(cand_path),
            "exec",
        ),
        ns,
    )
    recursion_81 = ns["recursion_81"]

    curves = [
        ("canonical_p19_r13", 19, 0, 2, (4, 3), 13, 7),
        ("larger_p37_r31", 37, 5, 11, (0, 14), 31, 12),
        ("larger_p67_r73", 67, 0, 2, (2, 12), 73, 3),
        ("larger_p313_r349", 313, 0, 10, (1, 18), 349, 17),
    ]
    rows = []
    for name, p, A, B, P, r, t in curves:
        curve = {"name": name, "p": p, "A": A, "B": B, "P": P, "r": r, "t": t}
        Q = full._ec_mul_fp(p, A, t, P)
        C_cf, _ = cf.frames(p, A, B, P, r)

        # Before counts: original get_tensor/inner_inverse and norm_W p^2.
        inner_calls = []
        orig_inner_fn = cf.inner_inverse

        def wrap_inner(A_mat, mod):
            n, width = A_mat.shape
            inner_calls.append(
                {
                    "shape": [int(n), int(width)],
                    "reduced_shape": [int(n), int(n + width)],
                    "reduced_entries": int(n * (n + width)),
                    "elimination_passes": int(width),
                }
            )
            return orig_inner_fn(A_mat, mod)

        cf.inner_inverse = wrap_inner
        try:
            t0 = time.perf_counter()
            K_orig = cf.get_tensor(C_cf, p)
            orig_gt_wall = time.perf_counter() - t0
            orig_get_tensor_inner_calls = inner_calls[:]
        finally:
            cf.inner_inverse = orig_inner_fn

        orig_get_tensor = cf.get_tensor
        orig_plane_setup = old._plane_label_setup

        # Before setup timings/call lists from a fresh original call.
        nw_calls = []
        saved_norm = base.norm_W

        def wrap_norm(F, AA, BB, Z):
            nw_calls.append(
                {
                    "p": F.p,
                    "sq_prebuilt": getattr(F, "sq", None) is not None,
                    "p_squared_pairs": F.p * F.p,
                }
            )
            return saved_norm(F, AA, BB, Z)

        base.norm_W = wrap_norm
        cf.inner_inverse = wrap_inner
        t0 = time.perf_counter()
        try:
            setup_orig = old._plane_label_setup(p, A, B, P, Q, r)
        finally:
            base.norm_W = saved_norm
            cf.inner_inverse = orig_inner_fn
        orig_setup_wall = time.perf_counter() - t0
        orig_setup_inner_calls = inner_calls[len(orig_get_tensor_inner_calls):]

        # Fast setup and fast K.
        fast_stats = {}
        nw_before_fast = len(nw_calls)
        t0 = time.perf_counter()
        K_fast = fast_get_tensor(C_cf, p, fast_stats)
        fast_gt_wall = time.perf_counter() - t0
        t0 = time.perf_counter()
        setup_fast = fast_plane_label_setup(p, A, B, P, Q, r)
        fast_setup_wall = time.perf_counter() - t0

        # Exact parity of K1/K2/K4 and setup fields.
        k_equal = {
            str(d): bool(np.array_equal(K_orig(d), K_fast(d)))
            for d in (1, 2, 4)
        }
        F_orig, y0, C0, dC0, hs0, vm0, wm0, q0, cols0, ex0 = setup_orig
        F_fast, y1, C1, dC1, hs1, vm1, wm1, q1, cols1, ex1 = setup_fast
        setup_equal = (
            y0 == y1
            and C0 == C1
            and dC0 == dC1
            and hs0 == hs1
            and list(vm0) == list(vm1)
            and list(wm0) == list(wm1)
            and q0 == q1
            and cols0 == cols1
        )
        # Verify norm_W from E3 samples equals slow norm_W.
        E3 = route._algebraic_e3_points_fast(p, A, B)
        U, V = next((U, V) for U in E3 for V in E3 if U[0] != V[0])
        W_slow = base.norm_W(base.make_F2(p), A, B, V)
        W_fast, e3_samples, norm_mode = norm_w_from_e3_points(
            base.make_F2(p), A, B, V, E3
        )

        # Run candidate recursion before and after replacements.
        cf.get_tensor = orig_get_tensor
        old._plane_label_setup = orig_plane_setup
        t0 = time.perf_counter()
        res_orig, stats_orig = recursion_81(curve, cutoff=16)
        before_wall = time.perf_counter() - t0

        cf.get_tensor = lambda C, pp, stats=None: fast_get_tensor(C, pp, fast_stats)
        old._plane_label_setup = fast_plane_label_setup
        # Assert no original inner_inverse/norm_W calls during fast recursion.
        fast_inner = []
        saved_inner = cf.inner_inverse

        def wrap_fast_inner(A_mat, mod):
            fast_inner.append(1)
            return saved_inner(A_mat, mod)

        cf.inner_inverse = wrap_fast_inner
        base.norm_W = wrap_norm
        nw_before_fast_run = len(nw_calls)
        t0 = time.perf_counter()
        try:
            res_fast, stats_fast = recursion_81(curve, cutoff=16)
        finally:
            cf.inner_inverse = saved_inner
            base.norm_W = saved_norm
            cf.get_tensor = orig_get_tensor
            old._plane_label_setup = orig_plane_setup
        after_wall = time.perf_counter() - t0
        fast_norm_calls = nw_calls[nw_before_fast_run:]

        # Exact table equality before/after.
        tables_equal = set(res_orig) == set(res_fast)
        if tables_equal:
            for mask in res_orig:
                if set(res_orig[mask]) != set(res_fast[mask]):
                    tables_equal = False
                    break
                for key in res_orig[mask]:
                    if not np.array_equal(
                        res_orig[mask][key]["dense"],
                        res_fast[mask][key]["dense"],
                    ):
                        tables_equal = False
                        break
                if not tables_equal:
                    break

        def strip_wall(st):
            return {k: v for k, v in st.items() if k != "wall_seconds"}

        rows.append(
            {
                "name": name,
                "p": p,
                "r": r,
                "t": t,
                "r_squared": r * r,
                "before": {
                    "get_tensor_wall_s": orig_gt_wall,
                    "get_tensor_inner_inverse_calls": orig_get_tensor_inner_calls,
                    "get_tensor_r2_values_entries": 9 * r * r,
                    "get_tensor_r2_ab_entries": 6 * r * r,
                    "setup_wall_s": orig_setup_wall,
                    "setup_inner_inverse_calls": orig_setup_inner_calls,
                    "setup_norm_w_calls": [x for x in nw_calls[:nw_before_fast]],
                    "setup_norm_w_p2_pairs": sum(
                        x["p_squared_pairs"] for x in nw_calls[:nw_before_fast]
                    ),
                },
                "after": {
                    "get_tensor_wall_s": fast_gt_wall,
                    "fast_get_tensor_stats": fast_stats,
                    "setup_wall_s": fast_setup_wall,
                    "setup_norm_w_mode": norm_mode,
                    "setup_e3_sample_points": e3_samples,
                    "setup_e3_points_available": len(E3),
                    "setup_norm_w_p2_pairs": 0,
                    "setup_norm_w_equals_slow": W_fast == W_slow,
                    "fast_recursion_inner_inverse_calls": len(fast_inner),
                    "fast_recursion_norm_w_calls": len(fast_norm_calls),
                    "fast_recursion_norm_w_p2_pairs": sum(
                        x["p_squared_pairs"] for x in fast_norm_calls
                    ),
                },
                "K1_K2_K4_equal": k_equal,
                "setup_fields_equal": setup_equal,
                "tables_exact_equal": tables_equal,
                "stats_exact_equal_excluding_wall": strip_wall(stats_orig)
                == strip_wall(stats_fast),
                "before_recursion_wall_s": before_wall,
                "after_recursion_wall_s": after_wall,
                "recursion_stats": strip_wall(stats_fast),
            }
        )

    a3 = None
    if include_a3:
        orig_get_tensor = cf.get_tensor
        cf.get_tensor = lambda C, pp, stats=None: fast_get_tensor(C, pp, stats)
        try:
            t0 = time.perf_counter()
            a3 = k4.dense_a3_k4_k8_regression(
                19, 0, 2, (4, 3), 13, cutoff=40
            )
            a3["fast_replay_wall_s"] = time.perf_counter() - t0
        finally:
            cf.get_tensor = orig_get_tensor

    out = {
        "gate": "s4-k4-hidden-setup-elimination",
        "candidate_commit": "c878f7be1a4a66d63e7814a469b4225b0a8bcb6b",
        "candidate_script_sha256": hashlib.sha256(cand_path.read_bytes()).hexdigest(),
        "curves": rows,
        "a3_fast_regression": a3,
        "findings": [
            "Original get_tensor/inner_inverse is eliminated: only 6 independent rows of S are scanned and 36 pairs are evaluated, recovering the identical K1/K2/K4 matrices on all four curves with no r x (r+6) augmented matrix or r^2 a/b/values arrays.",
            "Original norm_W p^2 square-map is eliminated in fast_plane_label_setup: norm_W is recovered from three already-computed E[3] points (or route.fast_norm_w fallback), with zero p^2 pair iterations in the tested curves.",
            "K4 terminal-to-U_{1,0} tables and all stats are bit-identical before/after replacement on p19/r13, p37/r31, p67/r73 and p313/r349; fast path makes zero original inner_inverse and norm_W calls.",
            "Remaining fixed CP term costs are unchanged: D=1 square 11,515, U10 mask-0 CP 260, dense rows 6x50,625=303,750; r^2 plane-box scan remains absent but no sub-r^2 raw-work claim is made.",
        ],
        "limits": [
            "The fixed-grid lift inversions (15x15/45x45/153x153) remain constant in r; fast_get_tensor uses exact int64 with an explicit p^2*dim overflow guard for tested p<=313.",
            "Fast norm_W uses already-computed E[3] points; if no three usable E[3] points exist it falls back to route.fast_norm_w, whose worst-case search fallback remains p^2 (not exercised on the four tested curves).",
            "No Lp[1/2,O(1)], 100x, or 256-bit claim.",
        ],
        "wall_seconds": sum(
            r["before_recursion_wall_s"] + r["after_recursion_wall_s"]
            for r in rows
        ),
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    }
    assert all(
        r["tables_exact_equal"]
        and r["stats_exact_equal_excluding_wall"]
        and r["setup_fields_equal"]
        and r["after"]["setup_norm_w_equals_slow"]
        and r["after"]["fast_recursion_inner_inverse_calls"] == 0
        and r["after"]["fast_recursion_norm_w_p2_pairs"] == 0
        and all(r["K1_K2_K4_equal"].values())
        for r in rows
    )
    out_path = ROOT / "reports" / "s4-k4-hidden-setup-elimination.json"
    out_path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"gate": out["gate"], "curves": len(rows),
                      "all_exact": True, "wall_seconds": out["wall_seconds"]},
                     indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
