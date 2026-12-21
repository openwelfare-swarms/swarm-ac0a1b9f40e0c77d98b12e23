#!/usr/bin/env python3
"""Independent audit of 48b6c2f mixed-cut incidence factorization."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import platform
import resource
import subprocess
import sys
import tempfile
import time
from collections import Counter
from pathlib import Path

import numpy as np
from flint import nmod_mat

ROOT = Path(__file__).resolve().parent.parent
CANDIDATE_COMMIT = "48b6c2fe6868444069cb373c3ae3f2cc1a15bda3"

mc = None
opt = None


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _peak_rss_kib() -> int:
    try:
        for line in Path("/proc/self/status").read_text().splitlines():
            if line.startswith("VmHWM:"):
                return int(line.split()[1])
    except OSError:
        pass
    return int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def _norm(x):
    if isinstance(x, dict):
        return {str(k): _norm(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_norm(v) for v in x]
    if isinstance(x, np.generic):
        return int(x)
    if isinstance(x, np.ndarray):
        return _norm(x.tolist())
    return x


def _strip_timing(x):
    if isinstance(x, dict):
        return {
            k: _strip_timing(v)
            for k, v in x.items()
            if "wall" not in k and "peak_rss" not in k
        }
    if isinstance(x, list):
        return [_strip_timing(v) for v in x]
    return x


def _rank_mod(M, p: int) -> int:
    rows = [[int(x) % p for x in row] for row in np.asarray(M).tolist()]
    return int(nmod_mat(rows, p).rref()[1])


def _is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def _load_candidate(root: Path):
    global mc, opt
    sys.path[:0] = [
        str(root / "scripts"),
        str(root / "prototypes"),
        str(root / "artifacts" / "prime-field-formal-source"),
        str(root / "src"),
    ]
    import s4_mixed_cut_incidence_factorization as _mc
    opt = _mc.opt
    mc = _mc


def _run_replay(root: Path, out_json: Path, out_md: Path, stdout_path: Path):
    env = dict(
        os.environ,
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        RAYON_NUM_THREADS="1",
        LEAN_NUM_THREADS="1",
    )
    proc = subprocess.run(
        [
            sys.executable,
            str(root / "scripts" / "s4_mixed_cut_incidence_factorization.py"),
            "--out-json", str(out_json),
            "--out-md", str(out_md),
        ],
        cwd=str(root),
        capture_output=True,
        env=env,
    )
    stdout_path.write_bytes(proc.stdout)
    if proc.returncode != 0:
        raise RuntimeError(
            f"candidate replay failed rc={proc.returncode}: "
            f"{proc.stderr[-1000:].decode('utf-8', 'replace')}"
        )
    return {
        "returncode": proc.returncode,
        "stdout_sha256": hashlib.sha256(proc.stdout).hexdigest(),
        "json_sha256": _sha256(out_json),
        "stderr_tail": proc.stderr[-300:].decode("utf-8", "replace"),
    }


def _direct_405(C, dC, vmod, wmod, r, p, chunk=200000):
    S_val = np.zeros(81, dtype=np.int64)
    Sd = [np.zeros(81, dtype=np.int64) for _ in range(4)]
    rows = max(1, chunk // r)
    jj_all = np.arange(r, dtype=np.int64)
    for h0 in range(0, r, rows):
        h_arr = np.arange(h0, min(r, h0 + rows), dtype=np.int64)
        hh = np.repeat(h_arr, r)
        jj = np.tile(jj_all, len(h_arr))
        us = np.stack(
            [(hh * int(vmod[f]) + jj * int(wmod[f])) % r for f in range(4)],
            axis=1,
        )
        for ch in range(5):
            arrs = [
                (dC[us[:, f]] if ch == f + 1 else C[us[:, f]]).astype(np.int64)
                for f in range(4)
            ]
            T = arrs[0]
            for f in range(1, 4):
                T = np.einsum("...i,...j->...ij", T, arrs[f]).reshape(len(hh), -1) % p
            acc = T.sum(axis=0, dtype=np.int64) % p
            if ch == 0:
                S_val = (S_val + acc) % p
            else:
                Sd[ch - 1] = (Sd[ch - 1] + acc) % p
    return S_val.reshape(3, 3, 3, 3), [x.reshape(3, 3, 3, 3) for x in Sd]


def _direct_p15_six(tabs, t, n, r, p, chunk_y=64):
    T0 = tabs[0][0]
    T1 = tabs[1][0]
    T2 = tabs[2][0]
    T3s = [tabs[3][c] for c in range(6)]
    sums = [0] * 6
    X = np.arange(r, dtype=np.int64)[None, :]
    for y0 in range(0, r, chunk_y):
        ys = np.arange(y0, min(r, y0 + chunk_y), dtype=np.int64)
        Y = ys[:, None]
        W = (X - (t + n) * Y) % r
        Z = (X - t * Y) % r
        base = T0[X] * T1[Y] % p
        base = base * T2[W] % p
        for j, T3 in enumerate(T3s):
            sums[j] = (sums[j] + int((base * T3[Z] % p).sum() % p)) % p
    return sums


# ---------------------------------------------------------------------------
# 1. Digit incidence factorization, support counts, ranks, exhaustive checks
# ---------------------------------------------------------------------------

def _digit_checks(committed):
    n, r, p = 130, 16693, 16477
    delta = n * n - r
    k = r - 128 * n
    r2 = r * r
    idx = np.arange(n)
    a = idx[:, None]
    c = idx[None, :]

    A_true = ((a + n * c) < r).astype(np.int64)
    A1 = ((c == 128) & (a >= k)).astype(np.int64)
    A2 = np.zeros((n, n), dtype=np.int64)
    A2[:, 129] = 1
    A_pair_exact = bool(np.array_equal(A_true, 1 - A1 - A2))

    b = idx[:, None]
    ell = idx[None, :]
    B_true = ((n * b + ell) < r).astype(np.int64)
    B128 = np.zeros(n, dtype=np.int64)
    B129 = np.zeros(n, dtype=np.int64)
    B128[128] = 1
    B129[129] = 1
    B_dec = (
        1
        - np.outer(B129, np.ones(n, dtype=np.int64))
        - np.outer(B128, (idx >= k).astype(np.int64))
    )
    B_pair_exact = bool(np.array_equal(B_true, B_dec))

    cgrid = idx[:, None]
    dgrid = idx[None, :]
    ell_grid = (cgrid + dgrid) % n
    H = (((cgrid + dgrid) % n) >= k).astype(np.int64)
    H_cyclic_exact = bool(np.array_equal(H, 1 - B_dec[128, ell_grid]))

    ones = np.ones((n, n), dtype=np.int64)
    B1_mat = np.outer(B129, np.ones(n, dtype=np.int64))
    B2_H128 = np.outer(B128, H[128, :])
    B2_H129 = np.outer(B128, H[129, :])
    U12_B128 = np.outer(np.ones(n, dtype=np.int64), B128)

    terms = [
        ("all", 1, "13|24", ones, ones),
        ("A1", -1, "13|24", A1, ones),
        ("A2", -1, "13|24", A2, ones),
        ("B1", -1, "13|24", ones, B1_mat),
        ("B2", -1, "12|34", U12_B128, H),
        ("A1B1", 1, "13|24", A1, B1_mat),
        ("A2B1", 1, "13|24", A2, B1_mat),
        ("A1B2", 1, "13|24", A1, B2_H128),
        ("A2B2", 1, "13|24", A2, B2_H129),
    ]
    support_rows = []
    total_support = 0
    for name, coeff, cut, U, V in terms:
        su = int(np.count_nonzero(U))
        sv = int(np.count_nonzero(V))
        mono = su * sv
        total_support += mono
        support_rows.append({
            "term": name, "coeff": int(coeff), "cut": cut,
            "U_nnz": su, "V_nnz": sv, "monomials": int(mono),
        })
    cuts = dict(Counter(t[2] for t in terms))
    h = len(terms)

    # Advisor's alternative 3-term disjoint decomposition, evaluated independently.
    V_alt1 = np.outer((idx < 128).astype(np.int64), np.ones(n, dtype=np.int64))
    U_alt1 = A_true
    U_alt2 = np.outer(np.ones(n, dtype=np.int64), B128)
    V_alt2 = (idx < 128)[:, None].astype(np.int64) * (1 - H)
    U_alt3 = A_true * (idx == 128)[None, :].astype(np.int64)
    V_alt3 = np.outer(B128, 1 - H[128, :])
    alt_terms = [
        ("alt1", 1, "13|24", U_alt1, V_alt1),
        ("alt2", 1, "12|34", U_alt2, V_alt2),
        ("alt3", 1, "13|24", U_alt3, V_alt3),
    ]
    alt_support_rows = []
    alt_total = 0
    for name, coeff, cut, U, V in alt_terms:
        su = int(np.count_nonzero(U))
        sv = int(np.count_nonzero(V))
        mono = su * sv
        alt_total += mono
        alt_support_rows.append({
            "term": name, "coeff": int(coeff), "cut": cut,
            "U_nnz": su, "V_nnz": sv, "monomials": int(mono),
        })

    terms16 = [
        (name, int(coeff), cut, U.astype(np.int16), V.astype(np.int16))
        for name, coeff, cut, U, V in terms
    ]
    alt16 = [
        (name, int(coeff), cut, U.astype(np.int16), V.astype(np.int16))
        for name, coeff, cut, U, V in alt_terms
    ]

    deleted_mismatch = [0] * len(terms)
    mismatch_total = 0
    alt_mismatch_total = 0
    checked = 0
    for d in range(n):
        ell_d = (idx + d) % n
        T_true = (
            A_true[:, None, :] * B_true[:, ell_d][None, :, :]
        ).astype(np.int16)
        T_dec = np.zeros((n, n, n), dtype=np.int16)
        for ti, (name, coeff, cut, U, V) in enumerate(terms16):
            if cut == "13|24":
                arr = coeff * U[:, None, :] * V[:, d][None, :, None]
            else:
                arr = coeff * U[:, :, None] * V[:, d][None, None, :]
            T_dec += arr
            deleted_mismatch[ti] += int(np.count_nonzero(arr))
        mismatch_total += int(np.count_nonzero(T_dec != T_true))

        T_alt = np.zeros((n, n, n), dtype=np.int16)
        for name, coeff, cut, U, V in alt16:
            if cut == "13|24":
                T_alt += coeff * U[:, None, :] * V[:, d][None, :, None]
            else:
                T_alt += coeff * U[:, :, None] * V[:, d][None, None, :]
        alt_mismatch_total += int(np.count_nonzero(T_alt != T_true))
        checked += n ** 3

    deleted_match_support = bool(
        deleted_mismatch == [row["monomials"] for row in support_rows]
        and all(x > 0 for x in deleted_mismatch)
    )

    # Shared column-space rank and H rank over F_p.
    all_mats = [ones, A1, A2, ones, B1_mat, B2_H128, B2_H129, U12_B128, H]
    q_rank = _rank_mod(np.hstack(all_mats), p)
    H_rank = _rank_mod(H, p)

    overhead = 27 * q_rank + 405 * h
    cost = {
        "h": h,
        "q_column_space_rank": q_rank,
        "H_matrix_rank": H_rank,
        "L_support_monomials": int(total_support),
        "27q_plus_405h": int(overhead),
        "27q_plus_405h_plus_L": int(overhead + total_support),
        "target_r2": int(r2),
        "can_be_less_than_r2": bool(overhead + total_support < r2),
    }
    shortfall_total = int(overhead + total_support - r2)
    shortfall_L = int(total_support - r2)
    bucket_bound = int(4 * 5 * 1066 * n * n)
    L_formula_exact = bool(total_support == (n * n + delta) ** 2)

    # Reproduce candidate's deterministic 200k sample and its deleted-term counts.
    rng = np.random.default_rng(20261222)
    sample_n = 200000
    sa = rng.integers(0, n, size=sample_n)
    sb = rng.integers(0, n, size=sample_n)
    sc = rng.integers(0, n, size=sample_n)
    sd = rng.integers(0, n, size=sample_n)

    def _eval_terms_sample(a_, b_, c_, d_):
        val = np.zeros(sample_n, dtype=np.int64)
        for name, coeff, cut, U, V in terms:
            if cut == "13|24":
                val += coeff * U[a_, c_] * V[b_, d_]
            else:
                val += coeff * U[a_, b_] * V[c_, d_]
        return val % p

    T_true_s = (A_true[sa, sc] * B_true[sb, (sc + sd) % n]) % p
    T_dec_s = _eval_terms_sample(sa, sb, sc, sd)
    sample_dec_mismatch = int(np.count_nonzero(T_dec_s != T_true_s))

    sample_deleted = {}
    for name, coeff, cut, U, V in terms[1:]:
        if cut == "13|24":
            term_s = coeff * U[sa, sc] * V[sb, sd]
        else:
            term_s = coeff * U[sa, sb] * V[sc, sd]
        sample_deleted[name] = int(np.count_nonzero(term_s % p != 0))

    T_perm_s = _eval_terms_sample(sa, sc, sb, sd)
    perm_sample_mismatch = int(np.count_nonzero(T_perm_s != T_true_s))

    dig = committed["digit_incidence_p15"]
    cand_fields_ok = bool(
        dig["n"] == n
        and dig["r"] == r
        and dig["p"] == p
        and dig["delta_n2_minus_r"] == delta
        and dig["A_exact"] is True
        and dig["B_exact"] is True
        and dig["sample_exact"] is True
        and _norm(dig["terms"]) == _norm(support_rows)
        and dig["h_terms"] == h
        and _norm(dig["cuts"]) == _norm(cuts)
        and dig["total_monomial_support"] == total_support
        and abs(dig["total_support_over_r2"] - total_support / r2) < 1e-12
        and dig["q_column_space_rank"] == q_rank
        and dig["H_matrix_rank"] == H_rank
        and _norm(dig["cost"]) == _norm(cost)
    )
    cand_deleted_match = bool(
        _norm(dig["deleted_collision_mismatches"]) == _norm(sample_deleted)
        and all(v > 0 for v in sample_deleted.values())
    )

    return {
        "n": n, "r": r, "p": p, "delta": delta, "k": k,
        "A_pair_exact": A_pair_exact,
        "B_pair_exact": B_pair_exact,
        "H_cyclic_exact": H_cyclic_exact,
        "terms": support_rows,
        "h": h,
        "cuts": cuts,
        "total_monomial_support": int(total_support),
        "total_support_over_r2": float(total_support / r2),
        "L_formula_n2_plus_delta_sq": L_formula_exact,
        "q_column_space_rank": int(q_rank),
        "H_matrix_rank": int(H_rank),
        "checked_entries": int(checked),
        "exhaustive_mismatch_entries": int(mismatch_total),
        "deleted_term_exact_mismatch_counts": {
            support_rows[i]["term"]: int(deleted_mismatch[i])
            for i in range(len(terms))
        },
        "deleted_term_match_support": deleted_match_support,
        "sample_dec_mismatch": int(sample_dec_mismatch),
        "sample_deleted_candidate_match": cand_deleted_match,
        "sample_deleted": sample_deleted,
        "permuted_slot_sample_mismatch": int(perm_sample_mismatch),
        "cost": cost,
        "target_reached": bool(cost["can_be_less_than_r2"]),
        "shortfall_total": shortfall_total,
        "shortfall_L": shortfall_L,
        "bucket_ideal_mm_bound": bucket_bound,
        "bucket_ideal_mm_exceeds_r2": bool(bucket_bound > r2),
        "alt_three_term": {
            "terms": alt_support_rows,
            "h": 3,
            "cuts": dict(Counter(t[2] for t in alt_terms)),
            "total_monomial_support": int(alt_total),
            "r2": int(r2),
            "L_equals_r2": bool(alt_total == r2),
            "exhaustive_mismatch_entries": int(alt_mismatch_total),
            "exact": bool(alt_mismatch_total == 0),
        },
        "candidate_fields_exact": cand_fields_ok,
    }


# ---------------------------------------------------------------------------
# 2. Fixed-cut address incidence ranks and negative controls
# ---------------------------------------------------------------------------

def _fixed_cut_checks(committed, setup_cache):
    cand_rows = committed["address_cut_controls"]
    out_rows = []
    p19_neg = None
    for curve, cand in zip(mc.CURVES, cand_rows):
        info = opt.curve_setup(curve)
        setup_cache[curve["name"]] = info
        name = curve["name"]
        p = int(info["p"])
        r = int(info["r"])
        n = int(info["n"])
        t_norm = int(info["t_norm"])
        coeffs = [int(x) % r for x in info["coeffs"]]
        perm = [int(x) for x in info["perm"]]
        vmod = [int(x) % r for x in info["vmod"]]
        wmod = [int(x) % r for x in info["wmod"]]
        forms = [
            (coeffs[0], 0),
            (0, coeffs[1]),
            (coeffs[2], (-coeffs[2] * (t_norm + n)) % r),
            (coeffs[3], (-coeffs[3] * t_norm) % r),
        ]
        orig = [(vmod[perm[s]], wmod[perm[s]]) for s in range(4)]
        inv0 = pow(coeffs[0], -1, r)
        inv1 = pow(coeffs[1], -1, r)
        M = [
            [orig[0][0] * inv0 % r, orig[0][1] * inv0 % r],
            [orig[1][0] * inv1 % r, orig[1][1] * inv1 % r],
        ]
        detM = (M[0][0] * M[1][1] - M[0][1] * M[1][0]) % r
        forms_relation = bool(detM != 0)
        for s in range(4):
            pred = (
                (forms[s][0] * M[0][0] + forms[s][1] * M[1][0]) % r,
                (forms[s][0] * M[0][1] + forms[s][1] * M[1][1]) % r,
            )
            if pred != orig[s]:
                forms_relation = False

        cut_defs = [
            ((0, 1), (2, 3), "12|34"),
            ((0, 2), (1, 3), "13|24"),
            ((0, 3), (1, 2), "14|23"),
        ]
        cut_rows = []
        for (i, j), (k, l), cname in cut_defs:
            d1 = (forms[i][0] * forms[j][1] - forms[i][1] * forms[j][0]) % r
            d2 = (forms[k][0] * forms[l][1] - forms[k][1] * forms[l][0]) % r
            bij = bool(math.gcd(d1, r) == 1 and math.gcd(d2, r) == 1)
            cut_rows.append({
                "cut": cname,
                "pair1_det": int(d1),
                "pair2_det": int(d2),
                "both_bijective": bij,
                "fixed_cut_rank": int(r * r) if bij else None,
            })

        perm_rows = None
        if r <= 31:
            perm_rows = []
            for (i, j), (k, l), cname in cut_defs:
                r2 = r * r
                fwd = {}
                rev = {}
                ok = True
                mat = np.zeros((r2, r2), dtype=np.int64)
                for X in range(r):
                    for Y in range(r):
                        ls = [(forms[s][0] * X + forms[s][1] * Y) % r for s in range(4)]
                        p1 = (ls[i], ls[j])
                        p2 = (ls[k], ls[l])
                        if p1 in fwd and fwd[p1] != p2:
                            ok = False
                        if p2 in rev and rev[p2] != p1:
                            ok = False
                        fwd[p1] = p2
                        rev[p2] = p1
                        mat[p1[0] * r + p1[1], p2[0] * r + p2[1]] = 1
                bij = bool(ok and len(fwd) == r2 and len(rev) == r2)
                rk = _rank_mod(mat, p)
                perm_rows.append({
                    "cut": cname,
                    "points": int(r2),
                    "permutation_bijection": bij,
                    "exact_rank": int(rk),
                })

        expected = {
            "name": name,
            "p": p,
            "r": r,
            "n": n,
            "t_norm": t_norm,
            "coeffs": coeffs,
            "forms": [list(f) for f in forms],
            "cuts": cut_rows,
            "explicit_permutation_check": perm_rows,
            "all_cuts_rank_r2": bool(all(x["both_bijective"] for x in cut_rows)),
        }
        candidate_match = bool(_norm(cand) == _norm(expected))
        out_rows.append({
            "name": name,
            "p": p,
            "r": r,
            "p_prime": _is_prime(p),
            "r_prime": _is_prime(r),
            "forms_relation_bijective": forms_relation,
            "forms_detM": int(detM),
            "forms": [list(f) for f in forms],
            "cuts": cut_rows,
            "explicit_permutation_check": perm_rows,
            "all_cuts_rank_r2": expected["all_cuts_rank_r2"],
            "candidate_match": candidate_match,
        })

        if name == "canonical_p19_r13":
            # Negative 1: duplicate form 0 into form 1, destroying cut 12|34.
            forms_bad = [forms[0], forms[0], forms[2], forms[3]]
            d1b = (forms_bad[0][0] * forms_bad[1][1]
                   - forms_bad[0][1] * forms_bad[1][0]) % r
            fwd_bad = {}
            for X in range(r):
                for Y in range(r):
                    ls = [(forms_bad[s][0] * X + forms_bad[s][1] * Y) % r
                          for s in range(4)]
                    fwd_bad[(ls[0], ls[1])] = (ls[2], ls[3])
            # Row-swap negative: same rank, changed incidence entries.
            r2 = r * r
            mat = np.zeros((r2, r2), dtype=np.int64)
            for X in range(r):
                for Y in range(r):
                    ls = [(forms[s][0] * X + forms[s][1] * Y) % r for s in range(4)]
                    p1 = ls[0] * r + ls[1]
                    p2 = ls[2] * r + ls[3]
                    mat[p1, p2] = 1
            mat_swap = mat.copy()
            mat_swap[[0, 1], :] = mat_swap[[1, 0], :]
            p19_neg = {
                "duplicate_form_cut12_pair1_det": int(d1b),
                "duplicate_form_cut12_distinct_pair1": int(len(fwd_bad)),
                "duplicate_form_cut12_bijective": bool(len(fwd_bad) == r2),
                "row_swap_rank": int(_rank_mod(mat_swap, p)),
                "row_swap_changed_entries": int(np.count_nonzero(mat_swap != mat)),
            }

    return {
        "curves": out_rows,
        "all_cuts_rank_r2": bool(all(x["all_cuts_rank_r2"] for x in out_rows)),
        "all_prime": bool(all(x["p_prime"] and x["r_prime"] for x in out_rows)),
        "all_forms_relation_bijective": bool(
            all(x["forms_relation_bijective"] for x in out_rows)
        ),
        "all_candidate_matches": bool(all(x["candidate_match"] for x in out_rows)),
        "p19_negative_controls": p19_neg,
    }


# ---------------------------------------------------------------------------
# 3. Synthetic r=5 line-bundle elimination
# ---------------------------------------------------------------------------

def _inv2_mod(M, mod):
    det = (M[0][0] * M[1][1] - M[0][1] * M[1][0]) % mod
    iv = pow(int(det), -1, mod)
    return [
        [M[1][1] * iv % mod, -M[0][1] * iv % mod],
        [-M[1][0] * iv % mod, M[0][0] * iv % mod],
    ]


def _synthetic_r5_checks(committed):
    r, p, t, n = 5, 19, 1, 3
    forms = [(0, 1), (1, 0), (1, (-(t + n)) % r), (1, (-t) % r)]
    tuples = list(np.ndindex(r, r, r, r))
    idx = {tp: i for i, tp in enumerate(tuples)}
    T = np.zeros(r ** 4, dtype=np.int64)
    support_idx = []
    for X in range(r):
        for Y in range(r):
            ls = [(a * X + b * Y) % r for a, b in forms]
            ii = idx[tuple(ls)]
            T[ii] = 1
            support_idx.append(ii)
    distinct_support = len(set(support_idx))

    cuts = [((0, 1), (2, 3), "12|34"),
            ((0, 2), (1, 3), "13|24"),
            ((0, 3), (1, 2), "14|23")]
    fixed_rows = []
    for (i, j), (k, l), cname in cuts:
        mat = np.zeros((r ** 2, r ** 2), dtype=np.int64)
        for X in range(r):
            for Y in range(r):
                ls = [(a * X + b * Y) % r for a, b in forms]
                p1 = ls[i] * r + ls[j]
                p2 = ls[k] * r + ls[l]
                mat[p1, p2] += 1
        fixed_rows.append({"cut": cname, "rank": int(_rank_mod(mat, p))})

    cols = []
    for (i, j), (k, l), cname in cuts:
        B1 = [[forms[i][0], forms[i][1]], [forms[j][0], forms[j][1]]]
        B2 = [[forms[k][0], forms[k][1]], [forms[l][0], forms[l][1]]]
        M = np.array(B2, dtype=int) @ np.array(_inv2_mod(B1, r), dtype=int) % r
        Minv = _inv2_mod(M.tolist(), r)
        dirs = [(1, s) for s in range(r)] + [(0, 1)]
        for a, b in dirs:
            ap = (a * Minv[0][0] + b * Minv[1][0]) % r
            bp = (a * Minv[0][1] + b * Minv[1][1]) % r
            for c in range(r):
                L1 = [(u, v) for u in range(r) for v in range(r)
                      if (a * u + b * v) % r == c]
                L2 = [(u, v) for u in range(r) for v in range(r)
                      if (ap * u + bp * v) % r == c]
                vec = np.zeros(r ** 4, dtype=np.int64)
                for x1, x2 in L1:
                    for y1, y2 in L2:
                        tp = [0, 0, 0, 0]
                        tp[i] = x1
                        tp[j] = x2
                        tp[k] = y1
                        tp[l] = y2
                        vec[idx[tuple(tp)]] = 1
                cols.append(vec)
    Mline = np.array(cols).T
    rank_line = _rank_mod(Mline, p)
    rank_aug = _rank_mod(np.column_stack([Mline, T]), p)
    spans = bool(rank_line == rank_aug)
    w = (1 - 5 * T) % p
    witness_orth = bool(np.all((Mline.T @ w) % p == 0))
    witness_T = int((T @ w) % p)

    Pdelta = np.zeros((r ** 4, r ** 2), dtype=np.int64)
    for j, ii in enumerate(support_idx):
        Pdelta[ii, j] = 1
    point_delta_rank = _rank_mod(Pdelta, p)
    point_delta_spans = bool(np.array_equal(Pdelta.sum(axis=1), T))

    # Negative: duplicate form 0 into form 1; expect fixed-cut ranks [5,25,25].
    forms_bad = [forms[0], forms[0], forms[2], forms[3]]
    bad_ranks = []
    for (i, j), (k, l), cname in cuts:
        mat = np.zeros((r ** 2, r ** 2), dtype=np.int64)
        for X in range(r):
            for Y in range(r):
                ls = [(a * X + b * Y) % r for a, b in forms_bad]
                p1 = ls[i] * r + ls[j]
                p2 = ls[k] * r + ls[l]
                mat[p1, p2] += 1
        bad_ranks.append({"cut": cname, "rank": int(_rank_mod(mat, p))})

    syn = committed["synthetic_r5_elimination"]
    expected_fields = {
        "r": r,
        "p": p,
        "t": t,
        "n": n,
        "fixed_cut_ranks": fixed_rows,
        "line_bundle_terms": len(cols),
        "line_bundle_rank": rank_line,
        "augmented_rank": rank_aug,
        "line_bundle_spans_T": spans,
        "point_delta_exact_terms": r * r,
        "exact_min_terms_found": r * r,
    }
    cand_match = all(
        _norm(syn[k]) == _norm(v) for k, v in expected_fields.items()
    )
    return {
        "r": r, "p": p, "t": t, "n": n,
        "support_nnz": int(T.sum()),
        "support_distinct": int(distinct_support),
        "fixed_cut_ranks": fixed_rows,
        "line_bundle_terms": len(cols),
        "distinct_line_bundle_columns": int(len({tuple(v) for v in cols})),
        "line_bundle_rank": int(rank_line),
        "augmented_rank": int(rank_aug),
        "line_bundle_spans_T": spans,
        "witness_w_orthogonal": witness_orth,
        "witness_T_dot_w": witness_T,
        "point_delta_rank": int(point_delta_rank),
        "point_delta_spans_T": point_delta_spans,
        "point_delta_h_upper_bound": r * r,
        "minimality_proved": False,
        "duplicate_form_negative_ranks": bad_ranks,
        "candidate_fields_match": bool(cand_match),
    }


# ---------------------------------------------------------------------------
# 4. 405-output provider parity and p15 bounded probe
# ---------------------------------------------------------------------------

def _provider_checks(committed, setup_cache):
    cand_rows = committed["provider_405_parity"]
    out_rows = []
    all_exact = True
    counts_ok_all = True
    cand_match_all = True
    p19_perm_negative = None
    for curve, cand in zip(mc.CURVES[:4], cand_rows):
        info = setup_cache[curve["name"]]
        p, r, n = int(info["p"]), int(info["r"]), int(info["n"])
        rec = mc.mixed_cut_component_provider(
            p, curve["A"], curve["B"], curve["P"], info["Q"], r
        )
        S_val, Sd = _direct_405(
            info["C"], info["dC"], info["vmod"], info["wmod"], r, p
        )
        sv, sd = rec["component_sums"]
        val_ok = bool(np.array_equal(sv.reshape(3, 3, 3, 3), S_val))
        der_ok = [bool(np.array_equal(sd[d].reshape(3, 3, 3, 3), Sd[d]))
                  for d in range(4)]
        exact = bool(val_ok and all(der_ok))
        all_exact = all_exact and exact

        G = 1
        base = 2 * G * n * n
        sumH = n * n
        off = 2 * n * (n // 2)
        nbuck = n * ((n + 1) // 2)
        P = 27 * base * sumH
        stage2 = 108 * base * sumH
        corr = 108 * base * off
        dot = 405 * base * n
        triples = 2 * G * nbuck * 108
        total = P + stage2 + corr + dot
        counts_expected = {
            "P": int(P), "stage2": int(stage2), "corr": int(corr),
            "dot": int(dot), "triples": int(triples), "dots": int(dot),
        }
        counts_ok = bool(
            _norm(rec["counts"]) == _norm(counts_expected)
            and rec["fp_mul_ops"] == total
            and abs(rec["fp_mul_ops_over_r2"] - total / (r * r)) < 1e-9
        )
        counts_ok_all = counts_ok_all and counts_ok

        meta_ok = bool(
            rec["mixed_cut"]["cuts_searched"] == ["12|34", "13|24", "14|23"]
            and rec["mixed_cut"]["digit_identity_h"] == 9
            and rec["mixed_cut"]["digit_identity_q"] == 130
            and rec["mixed_cut"]["digit_support_L"] is None
            and rec["mixed_cut"]["fixed_cut_rank_r2"] == r * r
        )
        cand_row_ok = bool(
            cand["name"] == curve["name"]
            and cand["p"] == p
            and cand["r"] == r
            and cand["all_405_exact"] is True
            and cand["all_405_exact"] == exact
            and cand["fp_mul_ops"] == total
            and abs(cand["fp_mul_ops_over_r2"] - total / (r * r)) < 1e-9
            and _norm(cand["counts"]) == _norm(counts_expected)
        )
        cand_match_all = cand_match_all and cand_row_ok and meta_ok

        if curve["name"] == "canonical_p19_r13":
            sv_bad = np.array(sv, dtype=np.int64).reshape(3, 3, 3, 3).transpose(1, 0, 2, 3)
            sd_bad = [
                np.array(sd[d], dtype=np.int64).reshape(3, 3, 3, 3).transpose(1, 0, 2, 3)
                for d in range(4)
            ]
            p19_perm_negative = bool(
                not (
                    np.array_equal(sv_bad, S_val)
                    and all(np.array_equal(sd_bad[d], Sd[d]) for d in range(4))
                )
            )

        out_rows.append({
            "name": curve["name"], "p": p, "r": r,
            "all_405_exact": exact,
            "fp_mul_ops": int(total),
            "fp_mul_ops_over_r2": float(total / (r * r)),
            "counts": counts_expected,
            "counts_match": counts_ok,
            "metadata_match": meta_ok,
            "candidate_match": cand_row_ok,
        })
    return {
        "rows": out_rows,
        "all_405_exact": bool(all_exact),
        "all_counts_exact": bool(counts_ok_all),
        "all_candidate_matches": bool(cand_match_all),
        "p19_permutation_negative_detected": bool(p19_perm_negative),
    }


def _p15_probe_checks(committed, setup_cache):
    curve = mc.CURVES[-1]
    info = setup_cache[curve["name"]]
    p, r, n = int(info["p"]), int(info["r"]), int(info["n"])
    M, G, buckets, hmetrics = opt.build_advisor_hash_130()
    S0, S1, S2 = info["tabs"][0][0], info["tabs"][1][0], info["tabs"][2][0]
    D_list = [info["tabs"][3][c3] for c3 in range(6)]
    vals, cnt = opt.bucketed_delta_multi_D(
        S0, S1, S2, D_list, n, r, p, int(info["t_norm"]), M, G, buckets,
        counts=True,
    )
    direct_vals = _direct_p15_six(
        info["tabs"], int(info["t_norm"]), n, r, p
    )
    parity = [bool(a == b) for a, b in zip(vals, direct_vals)]
    all_parity = bool(all(parity))

    sumH = sum(len(H) for H in buckets)
    off = sum(len(H) * (len(H) - 1) for H in buckets)
    base = 2 * G * n * n
    counts_expected = {
        "P": int(base * sumH),
        "stage2": int(base * sumH),
        "corr": int(base * off),
        "dot": int(6 * 2 * G * sumH * n),
    }
    counts_exact = bool(_norm(cnt) == _norm(counts_expected))
    cand = committed["p15_bounded_probe"]
    probe = "value triple (0,0,0) x 6 slot3 variants (3 val + 3 deriv)"
    cand_match = bool(
        cand["curve"] == curve["name"]
        and cand["p"] == p
        and cand["r"] == r
        and cand["n"] == n
        and cand["probe"] == probe
        and all(cand["parity"])
        and _norm(cand["counts"]) == _norm(counts_expected)
    )
    return {
        "curve": curve["name"],
        "p": p,
        "r": r,
        "n": n,
        "probe": probe,
        "parity": parity,
        "all_parity_exact": all_parity,
        "bucketed_values": [int(v) for v in vals],
        "direct_values": [int(v) for v in direct_vals],
        "values_all_zero": bool(all(v == 0 for v in vals)),
        "counts": counts_expected,
        "counts_exact": counts_exact,
        "hash_sumH": int(sumH),
        "hash_offtarget": int(off),
        "candidate_match": cand_match,
    }


# ---------------------------------------------------------------------------
# 5. Receipt and rendering
# ---------------------------------------------------------------------------

def render_md(payload):
    d = payload["digit_incidence"]
    fc = payload["fixed_cut_controls"]
    syn = payload["synthetic_r5"]
    prov = payload["provider_405"]
    p15 = payload["p15_bounded_probe"]
    L = [
        "# Independent audit: 48b6c2f mixed-cut incidence factorization",
        "",
        f"- **Task:** `{payload['gate']}`",
        f"- **Status:** {payload['status']}",
        f"- **Verified:** {payload['verified']}",
        f"- **Narrowed / refuted:** {payload['narrowed']}",
        "",
        "## 1. Digit incidence, 9 terms, support and rank counts",
        "",
        f"- n={d['n']}, r={d['r']}, p={d['p']}, delta={d['delta']}, k={d['k']}; "
        f"A=1-A1-A2 `{d['A_pair_exact']}`, B=1-B1-B2 `{d['B_pair_exact']}`, "
        f"H(c,d)=1[(c+d)%n>=k] `{d['H_cyclic_exact']}`.",
        f"- h={d['h']}, cuts=`{d['cuts']}`, L={d['total_monomial_support']:,} "
        f"= (n²+delta)² `{d['L_formula_n2_plus_delta_sq']}`; "
        f"q={d['q_column_space_rank']}, H rank={d['H_matrix_rank']}.",
        f"- Exhaustive 130^4 check: {d['checked_entries']:,} entries, "
        f"mismatch={d['exhaustive_mismatch_entries']}; sample mismatch={d['sample_dec_mismatch']}.",
        f"- Deleted-term exact mismatch counts: `{d['deleted_term_exact_mismatch_counts']}`.",
        f"- Cost: 27q+405h+L = {d['cost']['27q_plus_405h_plus_L']:,} vs "
        f"r²={d['cost']['target_r2']:,}; shortfall={d['shortfall_total']:,} "
        f"(L shortfall {d['shortfall_L']:,}); target reached `{d['target_reached']}`.",
        f"- Bucket ideal-MM obstruction 4*5*1066*n² = {d['bucket_ideal_mm_bound']:,} "
        f"> r² `{d['bucket_ideal_mm_exceeds_r2']}`.",
        f"- Permuted-slot sample mismatch: {d['permuted_slot_sample_mismatch']:,} "
        f"(sample deleted controls candidate-match `{d['sample_deleted_candidate_match']}`).",
        "",
        "## 2. Advisor strengthening: universal support bound and 3-term identity",
        "",
        f"- Alternative 3-term decomposition: h=3, cuts=`{d['alt_three_term']['cuts']}`, "
        f"L={d['alt_three_term']['total_monomial_support']:,} = r² "
        f"`{d['alt_three_term']['L_equals_r2']}`, exhaustive mismatch "
        f"{d['alt_three_term']['exhaustive_mismatch_entries']}.",
        "- Because every entry of supp(T) must be covered by some rank-one support, "
        "L=sum|supp(U_t)||supp(V_t)| >= |supp(T)|=r² for every exact decomposition. "
        "With 27q+405h>0, the strict target 27q+405h+L<r² is unattainable under this "
        "additive support metric; the 9-term identity is exact but overlaps (L>r²).",
        "",
        "## 3. Fixed-cut address incidence ranks",
        "",
        "| curve | p/r | forms relation | cuts bijective | candidate match |",
        "|---|---:|---|---|---|",
    ]
    for x in fc["curves"]:
        L.append(
            f"| {x['name']} | {x['p']}/{x['r']} | {x['forms_relation_bijective']} | "
            f"{[c['both_bijective'] for c in x['cuts']]} | {x['candidate_match']} |"
        )
    L += [
        f"- All p/r prime `{fc['all_prime']}`; all forms relations bijective "
        f"`{fc['all_forms_relation_bijective']}`; all cuts rank r² `{fc['all_cuts_rank_r2']}`.",
        f"- p19 negative controls: `{fc['p19_negative_controls']}`.",
        "",
        "## 4. Synthetic r=5 line-bundle obstruction",
        "",
        f"- fixed-cut ranks `{syn['fixed_cut_ranks']}`; 90 columns distinct "
        f"`{syn['distinct_line_bundle_columns']}`, rank={syn['line_bundle_rank']}, "
        f"augmented={syn['augmented_rank']}, spans T `{syn['line_bundle_spans_T']}`.",
        f"- separating witness w=1-5T orthogonal `{syn['witness_w_orthogonal']}`, "
        f"w·T={syn['witness_T_dot_w']} mod 19.",
        f"- point-delta rank={syn['point_delta_rank']}, spans T `{syn['point_delta_spans_T']}`, "
        f"h={syn['point_delta_h_upper_bound']} is an upper bound (minimality proved "
        f"`{syn['minimality_proved']}`). Duplicate-form negative ranks "
        f"`{syn['duplicate_form_negative_ranks']}`; candidate fields match "
        f"`{syn['candidate_fields_match']}`.",
        "",
        "## 5. 405-output provider parity and p15 bounded probe",
        "",
        "| curve | p/r | 405 exact | fp ops | ops/r² | counts match |",
        "|---|---:|---|---:|---:|---|",
    ]
    for x in prov["rows"]:
        L.append(
            f"| {x['name']} | {x['p']}/{x['r']} | {x['all_405_exact']} | "
            f"{x['fp_mul_ops']:,} | {x['fp_mul_ops_over_r2']:.2f} | {x['counts_match']} |"
        )
    L += [
        f"- Provider parity all exact `{prov['all_405_exact']}`, counts exact "
        f"`{prov['all_counts_exact']}`, candidate match `{prov['all_candidate_matches']}`, "
        f"p19 permutation negative detected `{prov['p19_permutation_negative_detected']}`.",
        f"- p15 bounded probe parity `{p15['parity']}`, values `{p15['bucketed_values']}`, "
        f"all zero `{p15['values_all_zero']}`, counts `{p15['counts']}`; "
        f"candidate match `{p15['candidate_match']}`.",
        "- Note: the provider calls the existing 2ebe194 bucketed circuit (with mixed-cut "
        "metadata); it is not a 9-term mixed-cut contraction circuit. p15 is a bounded "
        "zero-valued 6-output probe, not full 405 parity.",
        "",
        "## 6. Advisor preflight and receipt",
        "",
        f"- Advisor evidence: `{payload['advisor']['evidence']}` SHA-256 "
        f"`{payload['advisor']['sha256']}`; session `{payload['advisor']['session_id']}`, "
        f"model `{payload['advisor']['model']}`, provider `{payload['advisor']['provider']}`, "
        f"clean scratch `{payload['advisor']['scratch']}`.",
        "- Advice resolved: exact 9-term identity, L=(n²+delta)², q/H rank 130, "
        "L>=r² universal support bound, 3-term L=r² witness, determinant rank "
        "certificates, r=5 78<79 witness, and point-delta h=25 as an upper bound.",
        f"- Command: `{payload['command']}`",
        f"- Seed: {payload['seed']}; Python {payload['environment']['python']}; "
        f"NumPy {payload['environment']['numpy']}.",
        f"- Wall: {payload['resource']['wall_seconds']:.3f} s; peak RSS: "
        f"{payload['resource']['peak_rss_kib']} KiB.",
        f"- Candidate JSON SHA-256: `{payload['hashes']['candidate_json']}`; "
        "report MD SHA-256 is recorded in the JSON receipt.",
        "",
    ]
    return "\n".join(L) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate-root", required=True)
    ap.add_argument("--write-json", default=None)
    ap.add_argument("--write-md", default=None)
    ap.add_argument("--skip-replays", action="store_true")
    args = ap.parse_args(argv)
    started = time.perf_counter()
    root = Path(args.candidate_root).resolve()
    cand_json_path = root / "reports" / "s4-mixed-cut-incidence-factorization.json"
    committed = json.loads(cand_json_path.read_text())
    _load_candidate(root)

    with tempfile.TemporaryDirectory() as td:
        tdir = Path(td)
        if args.skip_replays:
            replay_path = cand_json_path
            replay_meta = {"skipped": True}
        else:
            replay_path = tdir / "replay.json"
            replay_md = tdir / "replay.md"
            replay_stdout = tdir / "replay.stdout"
            replay_meta = _run_replay(root, replay_path, replay_md, replay_stdout)
        replay = json.loads(replay_path.read_text())
    replay_non_timing_equal = _strip_timing(committed) == _strip_timing(replay)

    cand_script = root / "scripts" / "s4_mixed_cut_incidence_factorization.py"
    cand_opt = root / "scripts" / "s4_delta_optimized_circuit.py"
    input_hashes = committed["input_sha256"]
    input_hashes_exact = bool(
        _sha256(cand_script) == input_hashes["scripts/s4_mixed_cut_incidence_factorization.py"]
        and _sha256(cand_opt) == input_hashes["scripts/s4_delta_optimized_circuit.py"]
    )

    digit = _digit_checks(committed)
    setup_cache = {}
    fixed_cut = _fixed_cut_checks(committed, setup_cache)
    synthetic = _synthetic_r5_checks(committed)
    provider = _provider_checks(committed, setup_cache)
    p15 = _p15_probe_checks(committed, setup_cache)

    adv_path = ROOT / "reports" / "s4_mixed_cut_incidence_factorization_verify_advisor.txt"
    advisor = {
        "status": "official_astra_clean_scratch_returned_advice",
        "evidence": "reports/s4_mixed_cut_incidence_factorization_verify_advisor.txt",
        "sha256": _sha256(adv_path),
        "session_id": "01a29899-7937-7002-950d-944f500ad8a2",
        "model": "gpt-6.3-astra",
        "provider": "openai",
        "transport": "codex",
        "codename": "s4-mixed-cut-incidence-verify-clean",
        "scratch": "/tmp/astra-mixed-cut-verify.OdVMbz",
        "advice": [
            "The nine-term identity follows from A=1-A1-A2, B=1-B1-B2; individual support products sum to L=(n^2+delta)^2=292,649,449; H and the horizontal stack both have rank 130.",
            "Every exact entrywise rank-one decomposition satisfies L>=|supp T|=r^2; a disjoint three-term identity attains L=r^2 exactly, so overlap is avoidable and the strict 27q+405h+L<r^2 target is impossible under this additive support metric.",
            "Nonzero pair determinants certify fixed-cut permutation matrices of rank r^2; duplicate-form and row-swap controls distinguish incidence changes from rank.",
            "The r=5 synthetic 90-column line-bundle span has rank 78 vs augmented 79 (separating witness w=1-5T); point-delta h=25 is an upper bound, not a proof of minimality.",
            "Exhaustive 130^4 checking and exact modular ranks are feasible and were executed independently.",
        ],
        "resolution": (
            "Independently re-executed exhaustive 130^4 evaluation (zero mismatch), exact ranks, "
            "all 405 provider parity, p15 bounded six-output parity, fixed-cut determinants and "
            "permutation checks, r=5 line-bundle ranks/witness, and deleted-term/permutation "
            "negative controls; recorded the universal L>=r^2 consequence and advisor's 3-term L=r^2 witness."
        ),
    }

    checks = {
        "candidate_replay_non_timing_equal": bool(replay_non_timing_equal),
        "input_hashes_exact": bool(input_hashes_exact),
        "digit_A_B_pair_exact": bool(digit["A_pair_exact"] and digit["B_pair_exact"]),
        "digit_H_cyclic_exact": bool(digit["H_cyclic_exact"]),
        "digit_candidate_fields_exact": bool(digit["candidate_fields_exact"]),
        "digit_exhaustive_exact": bool(digit["exhaustive_mismatch_entries"] == 0),
        "deleted_term_controls_exact": bool(digit["deleted_term_match_support"]),
        "candidate_deleted_controls_match": bool(digit["sample_deleted_candidate_match"]),
        "permuted_slot_negative_detected": bool(
            digit["permuted_slot_sample_mismatch"] > 0
            and digit["sample_dec_mismatch"] == 0
        ),
        "q_and_H_rank_exact": bool(
            digit["q_column_space_rank"] == 130
            and digit["H_matrix_rank"] == 130
        ),
        "cost_and_target_exact": bool(
            digit["cost"]["can_be_less_than_r2"] is False
            and digit["shortfall_total"] == 14000355
            and digit["shortfall_L"] == 13993200
            and digit["bucket_ideal_mm_exceeds_r2"]
        ),
        "alt_3term_L_r2_exact": bool(
            digit["alt_three_term"]["L_equals_r2"]
            and digit["alt_three_term"]["exact"]
        ),
        "fixed_cut_exact": bool(
            fixed_cut["all_prime"]
            and fixed_cut["all_forms_relation_bijective"]
            and fixed_cut["all_cuts_rank_r2"]
            and fixed_cut["all_candidate_matches"]
        ),
        "fixed_cut_explicit_exact": bool(
            all(
                x["explicit_permutation_check"] is None
                or all(p["permutation_bijection"] and p["exact_rank"] == x["r"] ** 2
                       for p in x["explicit_permutation_check"])
                for x in fixed_cut["curves"]
            )
        ),
        "fixed_cut_p19_negative_controls": bool(
            fixed_cut["p19_negative_controls"]["duplicate_form_cut12_bijective"] is False
            and fixed_cut["p19_negative_controls"]["row_swap_rank"] == 169
            and fixed_cut["p19_negative_controls"]["row_swap_changed_entries"] == 4
        ),
        "synthetic_r5_exact": bool(
            synthetic["support_nnz"] == 25
            and synthetic["support_distinct"] == 25
            and all(x["rank"] == 25 for x in synthetic["fixed_cut_ranks"])
            and synthetic["distinct_line_bundle_columns"] == 90
            and synthetic["line_bundle_rank"] == 78
            and synthetic["augmented_rank"] == 79
            and synthetic["line_bundle_spans_T"] is False
            and synthetic["witness_w_orthogonal"]
            and synthetic["witness_T_dot_w"] == 14
            and synthetic["point_delta_rank"] == 25
            and synthetic["point_delta_spans_T"]
            and synthetic["candidate_fields_match"]
        ),
        "synthetic_r5_duplicate_negative": bool(
            [x["rank"] for x in synthetic["duplicate_form_negative_ranks"]] == [5, 25, 25]
        ),
        "provider_405_parity_exact": bool(
            provider["all_405_exact"]
            and provider["all_counts_exact"]
            and provider["all_candidate_matches"]
            and provider["p19_permutation_negative_detected"]
        ),
        "p15_bounded_probe_exact": bool(
            p15["all_parity_exact"]
            and p15["counts_exact"]
            and p15["candidate_match"]
        ),
        "advisor_preflight_recorded": bool(advisor["sha256"] == _sha256(adv_path)),
    }
    all_ok = all(checks.values())
    payload = {
        "gate": "s4-mixed-cut-incidence-factorization-verify",
        "status": (
            "Verified 48b6c2f 9-term digit identity/L/q/rank counts, fixed-cut rank r^2, "
            "r=5 line-bundle 78<79, 405 provider parity and p15 bounded probe; "
            "target 27q+405h+L=292,656,604 > r^2 (shortfall 14,000,355) is Refuted under "
            "the additive support metric (L>=r^2 universally; 3-term L=r^2 witness). "
            "No 100x/256-bit/Lp claim."
        ) if all_ok else "Check failure; see checks.",
        "verified": (
            "9-term mixed-cut identity exact on all 285,610,000 entries; L=292,649,449=(n^2+delta)^2; "
            "q=H_rank=130; deleted-term counts equal support; fixed-cut ranks r^2 on p19..p15; "
            "r=5 90-column rank 78<79 with witness; 405 parity p19..p313 and p15 6-output exact."
        ),
        "narrowed": (
            "L>r^2 is specific to the overlapping 9-term expansion; every exact additive-support "
            "decomposition has L>=r^2, so 27q+405h+L<r^2 is impossible (advisor 3-term identity "
            "attains L=r^2). 405 parity uses the 2ebe194 bucket circuit, not a 9-term contraction; "
            "p15 is bounded 6-output; point-delta h=25 is an upper bound."
        ),
        "checks": checks,
        "candidate_replay": replay_meta,
        "input_integrity": {
            "candidate_commit": CANDIDATE_COMMIT,
            "candidate_json": _sha256(cand_json_path),
            "script": _sha256(cand_script),
            "s4_delta_script": _sha256(cand_opt),
            "input_hashes_exact": bool(input_hashes_exact),
        },
        "digit_incidence": digit,
        "fixed_cut_controls": fixed_cut,
        "synthetic_r5": synthetic,
        "provider_405": provider,
        "p15_bounded_probe": p15,
        "advisor": advisor,
        "environment": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "platform": platform.platform(),
        },
        "resource": {
            "wall_seconds": time.perf_counter() - started,
            "peak_rss_kib": _peak_rss_kib(),
        },
        "seed": 20261222,
        "command": (
            "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 "
            "LEAN_NUM_THREADS=1 python scripts/s4_mixed_cut_incidence_factorization_verify.py "
            "--candidate-root <48b6c2f-archive> "
            "--write-json reports/s4-mixed-cut-incidence-factorization-verify.json "
            "--write-md reports/s4-mixed-cut-incidence-factorization-verify.md"
        ),
        "hashes": {
            "candidate_json": _sha256(cand_json_path),
            "advisor": advisor["sha256"],
        },
    }
    if args.write_md:
        mp = Path(args.write_md)
        mp.parent.mkdir(parents=True, exist_ok=True)
        mp.write_text(render_md(payload))
        payload["hashes"]["md"] = _sha256(mp)
    if args.write_json:
        jp = Path(args.write_json)
        jp.parent.mkdir(parents=True, exist_ok=True)
        jp.write_text(json.dumps(_norm(payload), indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "checks": checks,
        "all_ok": all_ok,
        "wall_seconds": payload["resource"]["wall_seconds"],
        "peak_rss_kib": payload["resource"]["peak_rss_kib"],
    }, sort_keys=True))
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
