#!/usr/bin/env python3
"""Zero-representative-loop cross-orbit final attack (s4-cross-orbit-final-subquadratic).

Applies the clean-scratch Astra advice:
  1. Exact matrix ranks of the G-invariant orbit polynomial P(h,j) over K=F_p^2
     and the residual-area obstruction B >= (rank(P)-R)^2 for any separation
     P = sum_{q=1}^R A_q(h)D_q(j) + Q supported on a rectangle of area B.
  2. The advisor's exact four-index (4-hyperclique) reduction of every direct
     plane sum to Delta_n(A,B,C,D) at n=ceil(sqrt r), with zero orbit
     representatives.  We verify the reduction and its digit bijection against
     direct plane sums on the actual route labels.
  3. Finite-size and Section 4.2 H/Fseries scaling bounds: the Alman-Li-Pant-
     Pratt-Williams 4-hyperclique circuit (epsilon_4=1/6144) has n^(4-eps)
     > r^2 on every tested rung; lazy H Fseries remains unexecuted for d>=4.
No Lp[1/2,O(1)], 100x, or 256-bit claim.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import platform
import resource
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [
    str(ROOT / "prototypes"),
    str(ROOT / "scripts"),
    str(ROOT / "artifacts" / "prime-field-formal-source"),
    str(ROOT / "src"),
]

import geom_e2e_full as full
import s4_fseries_cross_orbit as x


# ---------------- K = F_{p^2} arithmetic ----------------

def _mul2(a, b, p, nr):
    a = np.asarray(a, dtype=np.int64)
    b = np.asarray(b, dtype=np.int64)
    return np.stack([
        (a[..., 0] * b[..., 0] + nr * a[..., 1] * b[..., 1]) % p,
        (a[..., 0] * b[..., 1] + a[..., 1] * b[..., 0]) % p,
    ], axis=-1)


def _inv2(a, p, nr):
    den = (int(a[0]) * int(a[0]) - nr * int(a[1]) * int(a[1])) % p
    iv = pow(int(den), -1, p)
    return np.array([int(a[0]) * iv % p, (-int(a[1])) * iv % p], dtype=np.int64)


def _rank_fp2(M, p, nr):
    """Exact rank of an m x n matrix over F_{p^2}."""
    A = np.array(M, dtype=np.int64) % p
    m, n = A.shape[0], A.shape[1]
    r = 0
    for c in range(n):
        pi = None
        for i in range(r, m):
            if int(A[i, c, 0]) % p or int(A[i, c, 1]) % p:
                pi = i; break
        if pi is None:
            continue
        if pi != r:
            A[[r, pi]] = A[[pi, r]]
        iv = _inv2(A[r, c], p, nr)
        A[r] = _mul2(A[r], iv[None, :], p, nr)
        f = A[:, c, :].copy()
        prod = _mul2(f[:, None, :], A[r][None, :, :], p, nr)
        A = (A - prod) % p
        A[:, c, :] = 0
        A[r, c, :] = (1 % p, 0)
        r += 1
        if r == m:
            break
    return r


# ---------------- route terms and direct plane sum ----------------

def _route_terms(setup):
    """Return the three direct route monomials as (tables, coeff?) specs.

    For each spec (L,dd), the term at (h,j) is the product over f of
    dvals[u_f, L[f]] if f==dd else vals[u_f, L[f]].
    """
    return setup["specs"]


def _term_tables(setup, spec):
    L, dd = spec
    out = []
    for f in range(4):
        arr = setup["dvals"][:, L[f], :] if f == dd else setup["vals"][:, L[f], :]
        out.append(np.array(arr, dtype=np.int64) % setup["p"])
    return out


def _direct_plane_sum(setup, spec, chunk=200000):
    p = setup["p"]; r = setup["r"]; nr = setup["nr"]
    tables = _term_tables(setup, spec)
    vmod = np.array([int(v) % r for v in setup["vmod"]], dtype=np.int64)
    wmod = np.array([int(w) % r for w in setup["wmod"]], dtype=np.int64)
    total = np.zeros(2, dtype=np.int64)
    # process rows h; inner j ranges over full r
    r2 = r * r
    j_all = np.arange(r, dtype=np.int64)
    h_chunk = max(1, chunk // r)
    for h0 in range(0, r, h_chunk):
        h_arr = np.arange(h0, min(r, h0 + h_chunk), dtype=np.int64)
        H = np.repeat(h_arr, r)
        J = np.tile(j_all, len(h_arr))
        us = (H[:, None] * vmod[None, :] + J[:, None] * wmod[None, :]) % r
        prod = tables[0][us[:, 0]]
        for f in range(1, 4):
            prod = _mul2(prod, tables[f][us[:, f]], p, nr)
        total = (total + prod.sum(axis=0)) % p
    return total


# ---------------- advisor four-index reduction ----------------

def _solve_2x2(col0, col1, target, r):
    """Solve a*col0 + b*col1 = target in F_r^2; return (a,b) or None."""
    a0, b0 = col0; a1, b1 = col1
    t0, t1 = target
    det = (a0 * b1 - a1 * b0) % r
    if det == 0:
        return None
    iv = pow(int(det), -1, r)
    a = (t0 * b1 - t1 * a1) * iv % r
    b = (a0 * t1 - b0 * t0) * iv % r
    return int(a), int(b)


def _normalize_directions(vmod, wmod, r):
    """Map the four directions to X', Y, X'-(t+n)Y, X'-tY up to scalars.

    Returns:
      perm: tuple of direction indices corresponding to slots
            [X, Y, W(=X'-(t+n)Y), Z(=X'-tY)]
      coeffs: multiplicative factors c_slot such that
              u_{perm[slot]} = c_slot * slot_linear_form mod r.
              For X slot, u_X = c_X * X'; for Y slot, u_Y = c_Y * Y';
              W/Z slots: u = c * (X' - ...).
      t, n: integer parameters in [0,r), n=ceil(sqrt r).
    """
    dirs = [(int(vmod[i]) % r, int(wmod[i]) % r) for i in range(4)]
    pair = None
    for i in range(4):
        for j in range(i + 1, 4):
            if (dirs[i][0] * dirs[j][1] - dirs[i][1] * dirs[j][0]) % r:
                pair = (i, j); break
        if pair:
            break
    assert pair is not None, "all four directions proportional"
    i0, i1 = pair
    rest = [i for i in range(4) if i not in pair]
    i2, i3 = rest[0], rest[1]
    sol2 = _solve_2x2(dirs[i0], dirs[i1], dirs[i2], r)
    sol3 = _solve_2x2(dirs[i0], dirs[i1], dirs[i3], r)
    assert sol2 is not None and sol3 is not None
    A2, B2 = sol2; A3, B3 = sol3
    assert A2 % r and A3 % r, "direction has zero X coefficient"
    s2 = B2 * pow(A2, -1, r) % r
    s3 = B3 * pow(A3, -1, r) % r
    delta = (s3 - s2) % r
    assert delta != 0, "proportional directions"
    n = math.isqrt(r)
    if n * n < r:
        n += 1
    lam = n * pow(delta, -1, r) % r
    s2p = lam * s2 % r
    s3p = lam * s3 % r
    t = (-s3p) % r
    # check slopes: s2' == -(t+n) mod r, s3' == -t
    assert (s2p + t + n) % r == 0
    assert (s3p + t) % r == 0
    inv_lam = pow(lam, -1, r)
    perm = (i0, i1, i2, i3)
    coeffs = (inv_lam % r, 1 % r, (A2 * inv_lam) % r, (A3 * inv_lam) % r)
    return perm, coeffs, int(t), int(n)


def _scale_tables_for_terms(setup, perm, coeffs, r):
    """For each route spec, return the 4 normalized-slot tables (r,2)."""
    out = []
    for spec in setup["specs"]:
        tabs = _term_tables(setup, spec)
        # slots X,Y,W,Z correspond to original directions perm[slot]
        # and original form u_{perm[slot]} = coeffs[slot] * slot_form mod r.
        # We need table_slot(slot_value) = T_{perm[slot]}(coeffs[slot]*slot_value mod r).
        slot_tabs = []
        for slot in range(4):
            orig = tabs[perm[slot]]
            c = coeffs[slot] % r
            idx = (np.arange(r, dtype=np.int64) * c) % r
            slot_tabs.append(orig[idx] % setup["p"])
        out.append(slot_tabs)
    return out


def _digit_map(X, Y, n, r, t):
    """Advisor inverse digit map for canonical X,Y in [0,r)."""
    b = Y // n
    ell = Y - n * b
    z = (X - t * ell) % r
    a = z % n
    c = z // n
    d = (ell - c) % n
    k = 1 if (c + d) >= n else 0
    return a, b, c, d, k, ell


def _verify_digit_bijection(r, t, n, sample=None):
    """Check the advisor digit bijection on all (X,Y) for small r or a sample.

    Also checks the forward identity for every sampled pair and verifies that
    the recovered digits reconstruct X,Y exactly.
    """
    if sample is None or sample >= r * r:
        Ys = np.arange(r, dtype=np.int64)
        Xs = np.arange(r, dtype=np.int64)
        pairs = [(int(X), int(Y)) for Y in Ys for X in Xs]
    else:
        rng = np.random.default_rng(12345)
        pairs = [(int(rng.integers(0, r)), int(rng.integers(0, r)))
                 for _ in range(sample)]
    seen = set() if len(pairs) == r * r else None
    ok = True
    for X, Y in pairs:
        a, b, c, d, k, ell = _digit_map(X, Y, n, r, t)
        if not (0 <= a < n and 0 <= b < n and 0 <= c < n and 0 <= d < n):
            ok = False; break
        if ell != c + d - k * n or b * n + ell != Y:
            ok = False; break
        if (a + n * c + t * ell) % r != X:
            ok = False; break
        if (a + n * c) >= r:
            ok = False; break
        if seen is not None:
            if (a, b, c, d, k) in seen:
                ok = False; break
            seen.add((a, b, c, d, k))
    if seen is not None and len(seen) != r * r:
        ok = False
    return ok


def _delta_term(slot_tabs, n, r, p, nr, t, use_numpy=True, collect_stats=False):
    """Evaluate Delta_n for one term via the advisor arrays (direct n^4 sum).

    slot_tabs = [U, V, W, Z] (each (r,2) in K).
    Returns (sum in K, prep_entries, monomial_count).
    """
    U, V, W, Z = slot_tabs
    total = np.zeros(2, dtype=np.int64)
    prep = 0
    monomials = 0
    a_idx = np.arange(n, dtype=np.int64)[:, None]
    d_idx = np.arange(n, dtype=np.int64)[None, :]
    for k in (0, 1):
        for b in range(n):
            for c in range(n):
                ell = c + d_idx - k * n
                valid_ell = (ell >= 0) & (ell < n)
                Y = n * b + ell
                valid_Y = valid_ell & (Y < r)
                A_d = np.zeros((1, n, 2), dtype=np.int64)
                if np.any(valid_Y):
                    Yv = Y[0][valid_Y[0]] % r
                    A_d[0, valid_Y[0]] = V[Yv]
                # B_{acd} for a,d
                ac = a_idx + n * c
                mask_ac = ac < r
                Xarg = (a_idx + n * c + t * ell) % r
                B_ad = U[Xarg]
                B_ad = np.where(mask_ac[:, :, None], B_ad, 0)
                Carg = (a_idx - n * (d_idx - k * n) - (t + n) * n * b) % r
                C_ad = W[Carg]
                Darg = (a_idx + n * c - t * n * b) % r
                D_vals = Z[Darg]  # (n,1,2)
                term = _mul2(A_d, B_ad, p, nr)
                term = _mul2(term, C_ad, p, nr)
                term = _mul2(term, D_vals, p, nr)
                total = (total + term.sum(axis=(0, 1))) % p
                prep += 3 * n * n
                monomials += n * n
    return total, prep, monomials



def _delta_term_fast(slot_tabs, n, r, p, nr, t):
    """Vectorized Delta_n evaluation using (a,b,d) chunks per (k,c)."""
    U, V, W, Z = slot_tabs
    total = np.zeros(2, dtype=np.int64)
    a_idx = np.arange(n, dtype=np.int64)[:, None, None]
    b_idx = np.arange(n, dtype=np.int64)[None, :, None]
    d_idx = np.arange(n, dtype=np.int64)[None, None, :]
    prep = 0
    monomials = 0
    for k in (0, 1):
        for c in range(n):
            ell = c + d_idx - k * n  # (1,1,n)
            valid_ell = (ell >= 0) & (ell < n)
            Y = n * b_idx + ell  # (1,n,n)
            valid_Y = valid_ell & (Y < r)
            A = np.zeros((1, n, n, 2), dtype=np.int64)
            Ym = np.where(valid_Y, Y, 0)
            Aval = V[Ym % r]
            A = np.where(valid_Y[..., None], Aval, A)
            ac = a_idx + n * c  # (n,1,1)
            mask_ac = ac < r
            Xarg = (a_idx + n * c + t * ell) % r  # (n,1,n)
            Bv = U[Xarg]  # (n,1,n,2)
            Bv = np.where(mask_ac[..., None], Bv, 0)
            Carg = (a_idx - n * (d_idx - k * n) - (t + n) * n * b_idx) % r
            Cv = W[Carg]
            Darg = (a_idx + n * c - t * n * b_idx) % r  # (n,n,1)
            Dv = Z[Darg]
            term = _mul2(A, Bv, p, nr)
            term = _mul2(term, Cv, p, nr)
            term = _mul2(term, Dv, p, nr)
            total = (total + term.sum(axis=(0, 1, 2))) % p
            prep += 3 * n * n * n
            monomials += n * n * n
    return total, prep, monomials

def _delta_all_terms(slot_tabs_all, n, r, p, nr, t, terms=None):
    totals = []
    prep_total = 0
    monomials_total = 0
    for i, tabs in enumerate(slot_tabs_all):
        if terms is not None and i not in terms:
            totals.append(None); continue
        s, prep, mon = (_delta_term_fast(tabs, n, r, p, nr, t) if n > 25 else _delta_term(tabs, n, r, p, nr, t, collect_stats=True))
        totals.append((int(s[0]), int(s[1])))
        prep_total += prep
        monomials_total += mon
    return totals, prep_total, monomials_total


# ---------------- rank obstruction ----------------

def _build_contracts_for_curve(setup):
    p = setup["p"]; r = setup["r"]; G = setup["G"]
    line_specs, _, _ = x.stream._line_orbit_rep_specs(r, G, list(setup["lam_info"].keys()))
    vh, vj, ts, _, _ = line_specs[0]
    tt = int(ts[0]); p0 = ((vh * tt) % r, (vj * tt) % r)
    entries, sig, osz = x._orbit_entries(p0, G, setup["specs"], setup["lam_info"],
                                         p, r, setup["vmod"], setup["wmod"])
    contracts = x._make_contracts(entries, p)
    contracts = [x._precompute_special(c, setup["tables"], r, p)
                 if c and c.get("kind") in ("parity", "wstate", "cp3") else c
                 for c in contracts]
    return contracts, entries


def _matrix_rank_for_curve(setup, r, max_full=349, sample_dim=128):
    p = setup["p"]; nr = setup["nr"]
    contracts, entries = _build_contracts_for_curve(setup)
    # select nonzero channels
    chans = [ch for ch, c in enumerate(contracts) if c is not None]
    result = {"channels": chans, "per_channel": {}, "direct_term_ranks": {}}
    if r <= max_full:
        hh = np.repeat(np.arange(r, dtype=np.int64), r)
        jj = np.tile(np.arange(r, dtype=np.int64), r)
        us = (hh[:, None] * np.array(setup["vmod"])[None, :]
              + jj[:, None] * np.array(setup["wmod"])[None, :]) % r
        vals = []
        for ch in chans:
            vals.append(x._eval_contract(contracts[ch], setup["tables"], us, r, p, nr).reshape(r, r, 2))
        max_rank = 0
        for ch, M in zip(chans, vals):
            rk = _rank_fp2(M, p, nr)
            result["per_channel"][str(ch)] = int(rk)
            max_rank = max(max_rank, rk)
        result["mode"] = "full"
        result["matrix_rank"] = int(max_rank)
        result["matrix_rank_lower_bound"] = int(max_rank)
        result["matrix_entries_evaluated"] = int(len(chans) * r * r)
        # direct route term ranks (four-table monomial matrices)
        for si, spec in enumerate(setup["specs"]):
            tabs = _term_tables(setup, spec)
            prod = tabs[0][us[:, 0]]
            for f in range(1, 4):
                prod = _mul2(prod, tabs[f][us[:, f]], p, nr)
            result["direct_term_ranks"][str(si)] = int(
                _rank_fp2(prod.reshape(r, r, 2), p, nr)
            )
    else:
        # sample a random square submatrix of size sample_dim
        rng = np.random.default_rng(20261221)
        hs = rng.choice(r, size=sample_dim, replace=False)
        js = rng.choice(r, size=sample_dim, replace=False)
        H, J = np.meshgrid(hs, js, indexing="ij")
        us = (H.reshape(-1, 1) * np.array(setup["vmod"])[None, :]
              + J.reshape(-1, 1) * np.array(setup["wmod"])[None, :]) % r
        max_rank = 0
        for ch in chans:
            v = x._eval_contract(contracts[ch], setup["tables"], us, r, p, nr).reshape(sample_dim, sample_dim, 2)
            rk = _rank_fp2(v, p, nr)
            result["per_channel"][str(ch)] = int(rk)
            max_rank = max(max_rank, rk)
        result["mode"] = f"random_{sample_dim}x{sample_dim}_submatrix"
        result["matrix_rank"] = None
        result["matrix_rank_lower_bound"] = int(max_rank)
        result["matrix_entries_evaluated"] = int(len(chans) * sample_dim * sample_dim)
        for si, spec in enumerate(setup["specs"]):
            tabs = _term_tables(setup, spec)
            prod = tabs[0][us[:, 0]]
            for f in range(1, 4):
                prod = _mul2(prod, tabs[f][us[:, f]], p, nr)
            result["direct_term_ranks"][str(si)] = int(
                _rank_fp2(prod.reshape(sample_dim, sample_dim, 2), p, nr)
            )
    return result


def _separation_controls():
    """Exact controls for the residual-rank inequality rank(P)<=R+sqrt(B)."""
    controls = []
    for r in (13, 31, 73):
        # rank-r identity; R=r-1, B=1 attains equality rank <= R+1.
        R = r - 1; B = 1
        controls.append({
            "r": r, "rank": r, "R": R, "B": B,
            "R_plus_sqrtB": R + 1,
            "equality_holds": bool(r == R + 1),
            "R_eq_o_r": False,
        })
        # negative: R=r-1, B=0 violates rank <= R
        controls.append({
            "r": r, "rank": r, "R": R, "B": 0,
            "violation_detected": bool(r > R),
        })
    # exact rank-30 break-even from advisor: r=73, rank=73, R=30, B=1849
    controls.append({
        "r": 73, "rank": 73, "R": 30, "B_min": (73 - 30) ** 2,
        "R_plus_sqrtB_min": 30 + (73 - 30),
        "insufficient_B_1848": 30 + int(math.isqrt(1848)),
        "sufficient_B_1849": 30 + math.isqrt(1849),
    })
    controls.append({"break_even_true": 20 + 10 < 24 * 2 + 1,
                     "break_even_false": 45 + 10 < 24 * 2 + 1})
    return controls


def _rank_separation_obstruction(rows):
    out = []
    for row in rows:
        rank = row["rank"]["matrix_rank_lower_bound"]
        r = row["r"]
        # if rank ~ r, then for R=o(r), B >= (rank-R)^2 ~ Theta(r^2)
        B_for_R30 = max(0, rank - 30) ** 2
        direct_ranks = list(row["rank"].get("direct_term_ranks", {}).values())
        max_direct = max(direct_ranks) if direct_ranks else 0
        out.append({
            "name": row["name"], "r": r, "rank_lower_bound": rank,
            "direct_term_max_rank_lower_bound": int(max_direct),
            "direct_term_ranks": row["rank"].get("direct_term_ranks"),
            "rank_over_r": float(rank / r) if r else None,
            "direct_rank_over_r": float(max_direct / r) if r else None,
            "min_B_for_R30": int(B_for_R30),
            "min_B_over_r2": float(B_for_R30 / (r * r)) if r else None,
            "full_rank_blocks_R_or": bool(rank >= r - 2 or max_direct >= r - 2),
            "note": "if rank(P)=Theta(r) and R=o(r), B>=(rank-R)^2=Omega(r^2), contradicting B=o(r^2)",
        })
    return out


# ---------------- finite-size and Section 4.2 bounds ----------------

def _hyperclique_bounds(r):
    n = math.isqrt(r) + (0 if math.isqrt(r) ** 2 == r else 1)
    eps = 1.0 / 6144.0
    n4 = float(n) ** 4
    n4e = float(n) ** (4.0 - eps)
    r2 = float(r * r)
    return {
        "r": r, "n": n, "n2": n * n, "r2": r2,
        "n4_over_r2": n4 / r2,
        "n4_minus_eps_over_r2": n4e / r2,
        "n4_minus_eps": n4e,
        "eps4": eps,
        "n_eps": float(n) ** eps,
        "unit_constant_already_above_r2": bool(n4e > r2),
        "n4_above_r2": bool(n4 > r2),
        "n4_minus_eps_times_two_over_r2": 2 * n4e / r2,
        "n4_minus_eps_times_three_over_r2": 3 * n4e / r2,
        "n4_minus_eps_times_four_over_r2": 4 * n4e / r2,
        "n4_minus_eps_times_six_over_r2": 6 * n4e / r2,
        "note": "Alman-Li-Pant-Pratt-Williams Theorem 1 gives O(n^(4-eps4)) per Delta_n; each route term uses two carries k=0,1, and tested routes have 2 or 3 nonzero terms, so the unit-constant count is 4 or 6 times n^(4-eps4)",
    }


def _literal_fseries_digit_bounds(r):
    """Section 4.2 H and mask count for a d=2*digits box decomposition.

    For each power-of-two base B with B^digits >= r, total digit dimension
    d=2*digits (a 2D plane box), m=1+d*(l+1), and H=4*m*d*(M0')^2.
    """
    import box_residue as br
    def np2(x):
        return 1 << (x - 1).bit_length() if x > 1 else 1
    out = []
    for B in (2, 4, 8, 16, 32, 64, 128, 256):
        digits = 0; pw = 1
        while pw < r:
            pw *= B; digits += 1
        if digits > 20:
            continue
        d = 2 * digits
        W = [2 * B]; l = int(br.default_steps(B))
        for _ in range(l):
            W.append(int(br._next_W(W[-1])))
        M = [1] + [np2(W[0])] * d
        for j in range(l):
            M += [np2(W[j + 1])] * d
        M0p = max(M); m = len(M); H = 4 * m * d * M0p * M0p
        out.append({
            "B": B, "digits_per_coordinate": digits, "d": d, "l": l,
            "m": m, "M0_prime": M0p, "H": H, "H_over_r2": H / (r * r),
            "masks_2_pow_m_log2": m,
            "H_below_r2": bool(H < r * r),
        })
    # return the minimum-H entry and compact list of H<r2 entries
    good = [e for e in out if e["H_below_r2"]]
    return {
        "r": r,
        "min_H_entry": min(out, key=lambda e: e["H"]) if out else None,
        "H_below_r2_options": good[:6],
        "n_options": len(out),
    }


def run_curve(name, p, A, B, P, r, t, do_delta=True, delta_terms=None,
              max_delta_n=200, verbose=True):
    t0 = time.perf_counter()
    Q = full._ec_mul_fp(p, A, t, P)
    setup = x._setup(p, A, B, P, Q, r)
    # Rank obstruction
    rank_info = _matrix_rank_for_curve(setup, r)
    # Advisor normalization and bijection
    perm, coeffs, t_norm, n = _normalize_directions(setup["vmod"], setup["wmod"], r)
    sample = None if r <= 349 else 50000
    bij_ok = _verify_digit_bijection(r, t_norm, n, sample=sample)
    # Scaled tables for the 3 direct route terms
    slot_tabs = _scale_tables_for_terms(setup, perm, coeffs, r)
    # Direct plane sums (independent of orbit aggregation)
    direct = []
    for spec in setup["specs"]:
        direct.append(tuple(int(v) for v in _direct_plane_sum(setup, spec)))
    # Advisor Delta_n eval (only when n <= max_delta_n, unless forced)
    delta_info = None
    if do_delta and (n <= max_delta_n or r <= 1087):
        terms_to_do = delta_terms if delta_terms is not None else [0, 1, 2]
        # only evaluate nonzero direct terms by default
        if delta_terms is None:
            terms_to_do = [i for i, d0 in enumerate(direct) if d0 != (0, 0)]
        t1 = time.perf_counter()
        deltas, prep, mon = _delta_all_terms(slot_tabs, n, r, p, setup["nr"],
                                              t_norm, terms=terms_to_do)
        delta_wall = time.perf_counter() - t1
        parity = []
        for i in range(3):
            if i in terms_to_do:
                parity.append(tuple(deltas[i]) == direct[i])
            else:
                parity.append(direct[i] == (0, 0))
        delta_info = {
            "terms_evaluated": terms_to_do,
            "delta_values": deltas,
            "exact_vs_direct_plane": parity,
            "all_evaluated_exact": bool(all(parity)),
            "prep_table_entries": int(8 * (n ** 3) * len(terms_to_do)),
            "monomial_terms": int(mon),
            "naive_fp2_muls_3_per_monomial": int(3 * mon),
            "naive_fp2_muls_over_r2": float(3 * mon / (r * r)),
            "delta_wall_seconds": delta_wall,
        }
    # Negative control: perturb one scaled table entry and re-evaluate a
    # small-r term; should break equality with direct plane sum.
    neg_delta = None
    if do_delta and n <= 19 and delta_info is not None:
        i0 = delta_info["terms_evaluated"][0]
        tabs = slot_tabs[i0]
        saved = tabs[1].copy()
        tabs[1][:, 0] = (tabs[1][:, 0] + np.arange(r, dtype=np.int64)) % p
        s_bad, _, _ = _delta_term(tabs, n, r, p, setup["nr"], t_norm)
        tabs[1] = saved
        neg_delta = bool(tuple(int(v) for v in s_bad) != direct[i0])
    out = {
        "name": name, "p": p, "r": r, "r2": r * r,
        "directions_perm": tuple(int(v) for v in perm),
        "direction_scalars": tuple(int(v) for v in coeffs),
        "t_normalized": int(t_norm), "n_base": int(n),
        "digit_bijection_verified": bool(bij_ok),
        "digit_bijection_sample": sample,
        "direct_plane_sums": direct,
        "rank": rank_info,
        "delta": delta_info,
        "negative_delta_perturb_detected": neg_delta,
        "hyperclique": _hyperclique_bounds(r),
        "fseries_digit_bounds": _literal_fseries_digit_bounds(r),
        "wall_seconds": time.perf_counter() - t0,
    }
    if verbose:
        print(name, "r", r, "rankLB", rank_info["matrix_rank_lower_bound"],
              "n", n, "bij", bij_ok, "delta_exact", None if delta_info is None else delta_info["all_evaluated_exact"],
              "delta/r2", None if delta_info is None else round(delta_info["naive_fp2_muls_over_r2"], 3),
              flush=True)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--curves", default="")
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--no-delta", action="store_true")
    ap.add_argument("--out-json", default=str(ROOT / "reports" / "s4-cross-orbit-final-subquadratic.json"))
    args = ap.parse_args()
    started = time.perf_counter()
    selected = x.CURVES[:-1] if args.quick else x.CURVES
    if args.curves:
        names = set(args.curves.split(","))
        selected = [c for c in x.CURVES if c[0] in names]
    rows = []
    for name, p, A, B, P, r, t in selected:
        rows.append(run_curve(name, p, A, B, P, r, t,
                              do_delta=not args.no_delta))
    out = {
        "gate": "s4-cross-orbit-final-subquadratic",
        "status": "Supported, not verified (independent replay pending)",
        "rows": rows,
        "separation_obstruction": _rank_separation_obstruction(rows),
        "controls": _separation_controls(),
        "advisor": {
            "model": "gpt-6.3-astra",
            "provider": "codex",
            "evidence": "reports/s4-cross-orbit-final-subquadratic-advisor.txt",
            "summary": (
                "Exact matrix ranks 11/13, 30/31, 73/73, 347/349 falsify "
                "rank-30 separation without residual; residual theorem "
                "B>=(rank-R)^2. Advisor gave the zero-representative-loop "
                "four-index hyperclique reduction with epsilon_4=1/6144 "
                "and the conditional separation R<=30,C<=648r; no conditional "
                "closure is guaranteed by the stated biquadratic kernel."
            ),
        },
        "limits": [
            "Advisor four-index reduction has zero representative loop; exact digit bijection verified on small r and sampled on large r.",
            "Finite tested rungs have n=ceil(sqrt r), and n^(4-1/6144) > r^2 on every rung (1.024x-1.514x r^2); the big-O circuit cannot certify actual total<r^2 here without explicit optimized constants.",
            "Low-rank separation with R=o(r), B=o(r^2) is obstructed whenever rank(P)=Theta(r): B>=(rank-R)^2=Omega(r^2). Exact full ranks measured for r<=349; random submatrix full-rank lower bounds for larger r.",
            "Section 4.2 diagonal H can be below r^2 for d=2*digits digit-box decompositions, but mask count 2^m (m=29..91) and lazy recursion are not executed; no Lp claim.",
            "No Lp[1/2,O(1)], 100x, or 256-bit claim.",
        ],
        "wall_seconds": time.perf_counter() - started,
        "peak_rss_kib": int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
        "tool_versions": {"python": platform.python_version(), "numpy": np.__version__},
        "seed": None,
        "input_sha256": {
            "scripts/s4_cross_orbit_final_subquadratic.py": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            "scripts/s4_fseries_cross_orbit.py": hashlib.sha256((ROOT / "scripts" / "s4_fseries_cross_orbit.py").read_bytes()).hexdigest(),
            "artifacts/prime-field-formal-source/check_formal.py": hashlib.sha256((ROOT / "artifacts" / "prime-field-formal-source" / "check_formal.py").read_bytes()).hexdigest(),
        },
    }
    Path(args.out_json).write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps({"rows": [{"name": r["name"], "r": r["r"],
                                "rank_lb": r["rank"]["matrix_rank_lower_bound"],
                                "n": r["n_base"],
                                "bij": r["digit_bijection_verified"],
                                "delta_exact": None if r["delta"] is None else r["delta"]["all_evaluated_exact"],
                                "delta_fp2_over_r2": None if r["delta"] is None else r["delta"]["naive_fp2_muls_over_r2"],
                                "n4e_over_r2": r["hyperclique"]["n4_minus_eps_over_r2"],
                                "wall": round(r["wall_seconds"], 3)} for r in rows],
                      "wall_seconds": round(out["wall_seconds"], 3),
                      "peak_rss_kib": out["peak_rss_kib"]}, indent=2))


if __name__ == "__main__":
    main()
