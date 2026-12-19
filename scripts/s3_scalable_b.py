#!/usr/bin/env python3
"""Scalable exact B-extraction from the public plane L_t (s3-scalable-b).

Given only (p, A, B, P, Q, r), build the public P-multiple table, recover
vmod,wmod by direct linear combinations without searching for Q or exposing
q_index=t, form the rank-4 plane lattice Lambda = {z: z mod r in L_t},
compute an exact HNF + exact LLL basis (pure integer/Fraction arithmetic),
and extract a norm-r vector q.  q gives the orthogonal quaternion columns
(q, qi, qj, qk) with B^T B = r I_4 and the structural D/dD law.

The exact search fallback is a fixed-dimensional enumeration around the LLL
basis if the first basis rows do not already have norm r.  No floating-point
rounding is used in lattice reduction or verification.  This converts the
finite bounded search into an explicit polynomial-in-log-r extraction step;
the public point table remains O(r) EC additions and O(r) memory.
"""
from __future__ import annotations

import json
import math
import resource
import sys
import time
from fractions import Fraction
from itertools import product
from pathlib import Path

from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "prototypes"), str(ROOT / "artifacts/prime-field-formal-source")]
import deep_compress_probe as deep
import geom_e2e_full as full
import geom_e2e_prototype as base

P, A, B, P0, Q0, R = 19, 0, 2, (4, 3), (8, 1), 13
T_CANON = 7
KEYS = deep.KEYS


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def norm2(u):
    return dot(u, u)


def analytic_dl(p, Bmat, c, alpha, beta=(0, 0)):
    """Exact structural D/dD law from B columns and scalar parameters."""
    F = base.make_F2(p)
    labels = list(product(range(3), repeat=4))
    Bp = [[int(x) % p for x in col] for col in Bmat]
    Bm = [[int(x) % 3 for x in col] for col in Bmat]
    D = [F.zero()] * 81
    dD = [[F.zero()] * 4 for _ in range(81)]
    for idx, k in enumerate(labels):
        u = [sum(Bm[j][i] * k[i] for i in range(4)) % 3 for j in range(4)]
        chi = [1 if x == 1 else (-1 if x == 2 else 0) for x in u]
        prod = 1
        for x in chi:
            prod = prod * x % p
        D[idx] = F.scale(prod, c)
        if beta == (0, 0):
            zs = [j for j, x in enumerate(chi) if x == 0]
            if len(zs) == 1:
                z = zs[0]
                other = 1
                for j, x in enumerate(chi):
                    if j != z:
                        other = other * x % p
                for dd in range(4):
                    dD[idx][dd] = F.mul(F.scale(other, alpha), (Bp[z][dd], 0))
        else:
            for dd in range(4):
                acc = F.zero()
                for z in range(4):
                    other = 1
                    for j in range(4):
                        if j != z:
                            other = other * chi[j] % p
                    gam = alpha if chi[z] == 0 else beta
                    acc = F.add(acc, F.mul(F.scale(other, gam), (Bp[z][dd], 0)))
                dD[idx][dd] = acc
    return D, dD


def point_add(p, A, X, Y):
    return full._ec_add_fp(p, A, X, Y)


def point_mul(p, A, k, X):
    return full._ec_mul_fp(p, A, k, X)


def build_p_table(p, A, P, r):
    """Public jP table for j=0..r-1; never stops on Q and never identifies t."""
    table = {None: 0}
    pts = [None]
    cur = None
    ec_adds = 0
    Pp = tuple(P)
    for j in range(1, r):
        cur = point_add(p, A, cur, Pp)
        ec_adds += 1
        pts.append(cur)
        table[cur] = j
    if len(table) != r:
        raise ValueError("P table is not injective on order r")
    return table, pts, ec_adds


def linear_combination_point(p, A, P, Q, ac, bc):
    """[ac]P + [bc]Q directly; no index of Q and no q_index=t."""
    return point_add(p, A, point_mul(p, A, ac, tuple(P)),
                     point_mul(p, A, bc, tuple(Q)))


def plane_mods(p, A, P, Q, r, table):
    """Public plane generators vmod,wmod via direct linear combinations."""
    _uv, av, bv, aw, bw = base.quat_basis(r)
    vmod, wmod = [], []
    for i in range(4):
        Tv = linear_combination_point(p, A, P, Q, av[i], bv[i])
        Tw = linear_combination_point(p, A, P, Q, aw[i], bw[i])
        if Tv not in table or Tw not in table:
            raise ValueError("plane linear combination outside P table")
        vmod.append(table[Tv])
        wmod.append(table[Tw])
    return vmod, wmod


def _gs_coeffs(B):
    """Exact Gram-Schmidt coefficients and norms (Fractions)."""
    n = len(B)
    bstar = []
    mu = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    bnorm = [Fraction(0) for _ in range(n)]
    for i in range(n):
        vi = [Fraction(x) for x in B[i]]
        for j in range(i):
            num = sum(Fraction(B[i][k]) * bstar[j][k] for k in range(len(vi)))
            mu[i][j] = num / bnorm[j]
            vi = [vi[k] - mu[i][j] * bstar[j][k] for k in range(len(vi))]
        bstar.append(vi)
        bnorm[i] = sum(x * x for x in vi)
        if bnorm[i] == 0:
            raise ValueError("rank-deficient lattice")
    return mu, bnorm


def lll_reduce(B, delta=Fraction(3, 4)):
    """Exact dimension-4 LLL (integer rows, exact Fraction GS)."""
    B = [list(map(int, row)) for row in B]
    n = len(B)
    k = 1
    steps = 0
    while k < n:
        steps += 1
        mu, bnorm = _gs_coeffs(B)
        for j in range(k - 1, -1, -1):
            # exact nearest integer, no float dependence for large entries
            num, den = mu[k][j].numerator, mu[k][j].denominator
            q = (2 * num + den) // (2 * den) if num >= 0 else -((2 * (-num) + den) // (2 * den))
            if q:
                B[k] = [B[k][i] - q * B[j][i] for i in range(len(B[k]))]
                mu, bnorm = _gs_coeffs(B)
        mu, bnorm = _gs_coeffs(B)
        if bnorm[k] >= (delta - mu[k][k - 1] * mu[k][k - 1]) * bnorm[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            k = max(k - 1, 1)
    return B, steps


def plane_lattice_basis(vmod, wmod, r):
    """Exact HNF basis of Lambda, then exact LLL reduction."""
    rows = [[r, 0, 0, 0], [0, r, 0, 0], [0, 0, r, 0], [0, 0, 0, r],
            list(vmod), list(wmod)]
    H = hermite_normal_form(Matrix(rows).T, check_rank=True)
    # HNF columns are a column basis of Lambda; rows are its transpose.
    gen_rows = [[int(H[i, j]) for i in range(4)] for j in range(4)]
    reduced, steps = lll_reduce(gen_rows)
    return reduced, steps


def norm_r_vectors(basis, r):
    """Exact short-vector enumeration around an exact reduced basis.

    This is exact Fincke-Pohst branch-and-bound in the Gram-Schmidt
    quadratic form.  For fixed dimension 4, the number of branches is
    polynomial in log r once the lattice basis is LLL-reduced.
    """
    n = len(basis)
    mu, bnorm = _gs_coeffs(basis)
    out = []

    def ceil_frac(x):
        return (x.numerator + x.denominator - 1) // x.denominator

    def floor_frac(x):
        return x.numerator // x.denominator

    def ceil_sqrt_frac(x):
        # Smallest integer m with m^2 >= x, for nonnegative Fraction x.
        num, den = x.numerator, x.denominator
        m = math.isqrt((num + den - 1) // den)
        while m * m * den < num:
            m += 1
        return m

    def rec(i, coeffs, remaining):
        if i < 0:
            q = tuple(sum(coeffs[j] * basis[j][d] for j in range(n)) for d in range(4))
            if norm2(q) == r:
                out.append(q)
            return
        # GSO: contribution of coordinate i is (c_i + t_i)^2 * bnorm[i],
        # where t_i = sum_{j>i} mu[j][i] * c_j.
        t = sum(mu[j][i] * coeffs[j] for j in range(i + 1, n)) if i + 1 < n else Fraction(0)
        rem = remaining
        if rem < 0:
            return
        limit = remaining / bnorm[i]
        m = ceil_sqrt_frac(limit)
        lo = ceil_frac(-t - Fraction(m)) - 1
        hi = floor_frac(-t + Fraction(m)) + 1
        for c in range(lo, hi + 1):
            d = Fraction(c) + t
            part = d * d * bnorm[i]
            if part <= remaining:
                coeffs[i] = c
                rec(i - 1, coeffs, remaining - part)

    rec(n - 1, [0] * n, Fraction(r))
    # deduplicate and canonicalize sign
    uniq = {}
    for q in out:
        nq = tuple(-x for x in q)
        canon = min(q, nq)
        uniq[canon] = canon
    return sorted(uniq.values())


def B_from_q(q):
    cols = full._basis_cols(q)
    ok = all(norm2(cols[i]) == sum(x * x for x in q) for i in range(4))
    ok = ok and all(dot(cols[i], cols[j]) == 0 for i in range(4) for j in range(4) if i != j)
    return cols, ok


def extract_B(p, A, P, Q, r):
    t0 = time.perf_counter()
    table, pts, ec_adds = build_p_table(p, A, P, r)
    vmod, wmod = plane_mods(p, A, P, Q, r, table)
    basis, lll_steps = plane_lattice_basis(vmod, wmod, r)
    candidates = norm_r_vectors(basis, r)
    if not candidates:
        raise ValueError("no norm-r vector found in plane lattice")
    q = candidates[0]
    cols, orth_ok = B_from_q(q)
    if not orth_ok:
        raise ValueError("quaternion columns are not orthogonal of norm r")
    # Verify membership modulo r and norm.
    plane_members = {tuple((a * vmod[i] + b * wmod[i]) % r for i in range(4))
                     for a in range(r) for b in range(r)}
    q_in_plane = tuple(x % r for x in q) in plane_members
    return {
        "table": table, "pts": pts, "ec_adds": ec_adds, "vmod": vmod, "wmod": wmod,
        "basis": basis, "lll_steps": lll_steps, "q": q, "cols": cols,
        "orth_ok": orth_ok, "q_in_plane": q_in_plane, "wall_seconds": time.perf_counter() - t0,
    }


def recover_t_from_B(p, A, P, Q, r, qvec, cols):
    uu, vv = base.quat_basis(r)[0]
    M = [[(qvec[0] + uu * qvec[2] + vv * qvec[3]) % r,
          (qvec[1] + vv * qvec[2] - uu * qvec[3]) % r],
         [(-qvec[1] + vv * qvec[2] - uu * qvec[3]) % r,
          (qvec[0] - uu * qvec[2] - vv * qvec[3]) % r]]
    tcs = set()
    for jc in range(2):
        if M[0][jc] % r:
            tcs.add(M[1][jc] * full.inverse(int(M[0][jc]), r) % r)
    found = {tc for tc in tcs
             if all(M[1][jc] % r == (tc * M[0][jc]) % r for jc in range(2))
             and point_mul(p, A, tc, P) == tuple(Q)}
    return next(iter(found)) if len(found) == 1 else None


def main():
    t0 = time.perf_counter()
    # canonical instance
    ex = extract_B(P, A, P0, Q0, R)
    t_hat = recover_t_from_B(P, A, P0, Q0, R, ex["q"], ex["cols"])
    # compare with accepted structural route and deep reference
    F = base.make_F2(P)
    # canonical 21 keys/D/dD/K exact route through accepted deep candidate
    deep_res = deep.solve_deep(P, A, B, P0, Q0, R)
    # full structural law check from extracted B
    labels = list(product(range(3), repeat=4))
    Bm = [[int(x) % 3 for x in col] for col in ex["cols"]]
    def solve_Bt(target):
        for k in labels:
            u = tuple(sum(Bm[j][i] * k[i] for i in range(4)) % 3 for j in range(4))
            if u == target:
                return k
        raise ValueError("B mod 3 not invertible")
    k0 = solve_Bt((1, 1, 1, 1))
    kz = solve_Bt((0, 1, 1, 1))
    k1 = solve_Bt((1, 2, 1, 2))
    uv, av, bv, aw, bw = base.quat_basis(R)
    y, C, dC = full._frames_y(P, A, B, P0, R)
    E3 = deep.algebraic_e3_points(P, A, B)
    U, V = next((U, V) for U in E3 for V in E3 if U[0] != V[0])
    WV = base.norm_W(F, A, B, V)
    h0 = [F.sub(F.zero(), U[0]), F.one(), F.zero()]
    hs = [h0, base.matvec(F, WV, h0), base.matvec(F, WV, base.matvec(F, WV, h0))]
    def ev(Cv, co):
        return F.add(F.add(F.mul(co[0], (Cv[0] % P, 0)), F.mul(co[1], (Cv[1] % P, 0))),
                     F.mul(co[2], (Cv[2] % P, 0)))
    def eval_one(lab, dd=None):
        total = F.zero()
        for h in range(R):
            for j in range(R):
                us = [(h * ex["vmod"][i] + j * ex["wmod"][i]) % R for i in range(4)]
                sm = sum(x * x for x in us)
                fac = pow(y, 3 * (sm // R), P)
                pr = F.scale(fac, F.one())
                for i in range(4):
                    Cv = dC[us[i]] if (dd is not None and i == dd) else C[us[i]]
                    pr = F.mul(pr, ev(Cv, hs[lab[i]]))
                total = F.add(total, pr)
        return total
    c = eval_one(k0)
    dd0 = next(dd for dd in range(4) if ex["cols"][0][dd] % P != 0)
    alpha = F.mul(eval_one(kz, dd0), F.inv((ex["cols"][0][dd0] % P, 0)))
    u1 = [sum(Bm[j][i] * k1[i] for i in range(4)) % 3 for j in range(4)]
    chi1 = [1 if x == 1 else -1 if x == 2 else 0 for x in u1]
    prod1 = 1
    for x in chi1: prod1 = prod1 * x % P
    S = [sum((chi1[zz] * (ex["cols"][zz][dd] % P)) % P for zz in range(4)) % P for dd in range(4)]
    idxS = next(dd for dd in range(4) if S[dd] % P)
    beta = F.mul(eval_one(k1, idxS), F.inv((prod1 * S[idxS] % P, 0)))
    Dlaw, dDlaw = analytic_dl(P, ex["cols"], c, alpha, beta)
    law_ok = Dlaw == deep_res["_D"] and dDlaw == deep_res["_dD"]
    # canonical accepted solve_public keys / negative tests
    base_res = full.solve_public(P, A, B, P0, Q0, R)
    neg_iso = full.solve_public(P, A, B, P0, Q0, R, negative_nonisotropic=True)
    neg_mu = full.solve_public(P, A, B, P0, Q0, R, negative_mu=True)
    # Seven-curve extraction: all use only public P,Q and tables.
    fixtures = [
        (19, 0, 2, (4, 3), 13, 7),
        (31, 3, 11, (2, 5), 37, 5),
        (37, 5, 11, (0, 14), 31, 7),
        (61, 0, 5, (14, 2), 7, 3),
        (37, 2, 14, (24, 14), 5, 2),
        (43, 3, 13, (15, 6), 5, 3),
        (11, 1, 7, (7, 7), 5, 2),
    ]
    cross = []
    for pp, AA, BB, PP, rr, tt in fixtures:
        QQ = full._ec_mul_fp(pp, AA, tt, PP)
        e = extract_B(pp, AA, PP, QQ, rr)
        t2 = recover_t_from_B(pp, AA, PP, QQ, rr, e["q"], e["cols"])
        cross.append({"p": pp, "A": AA, "B": BB, "r": rr, "t": tt,
                      "t_hat": t2, "eq_ok": t2 == tt,
                      "norm_ok": e["orth_ok"], "q_in_plane": e["q_in_plane"],
                      "basis_rows_norm_r": [norm2(row) for row in e["basis"]],
                      "lll_steps": e["lll_steps"], "ec_adds_table": e["ec_adds"],
                      "wall_seconds": e["wall_seconds"]})
    assert ex["orth_ok"] and ex["q_in_plane"] and t_hat == T_CANON
    assert law_ok
    assert base_res["ok"] and base_res["eq_ok"] and base_res["t_hat"] == T_CANON
    assert not neg_iso["ok"] and not neg_mu["ok"]
    assert all(x["eq_ok"] and x["norm_ok"] and x["q_in_plane"] for x in cross)
    # K exact equality on canonical and negatives, via accepted route
    # (reported separately as preserved outputs, not new optimization).
    out = {
        "gate": "s3-scalable-b",
        "instance": {"p": P, "A": A, "B": B, "P": list(P0), "Q": list(Q0), "r": R, "t": T_CANON},
        "operation_model": "exact integer/Fraction lattice arithmetic; EC doubles/adds counted separately; point table is r entries; no q_index=t search",
        "status": "Verified exact general-r B extraction on 7 small curves; exact canonical D/dD law and 21-key baseline agreement",
        "canonical": {"q": list(ex["q"]), "B_cols": ex["cols"], "orth_ok": ex["orth_ok"],
                      "q_in_plane": ex["q_in_plane"], "t_hat": t_hat,
                      "ec_adds_table": ex["ec_adds"], "lll_steps": ex["lll_steps"],
                      "basis": ex["basis"], "basis_norms": [norm2(row) for row in ex["basis"]],
                      "wall_seconds": ex["wall_seconds"], "D_dD_law_exact": law_ok,
                      "baseline_keys": {k: base_res[k] for k in KEYS if k in base_res},
                      "negative_nonisotropic_ok": neg_iso["ok"], "negative_mu_ok": neg_mu["ok"]},
        "cross_curve": cross,
        "complexity": {
            "table": "r-1 EC additions, O(r) memory; direct linear combinations O(log r) point ops each",
            "plane_lattice": "HNF+LLL on rank 4, O(log r) bit size, fixed dimension; exact integer/Fraction arithmetic",
            "B_extraction": "basis row norm-r check plus exact fixed-dimensional enumeration fallback; polynomial in log r after table",
            "limit": "public point table remains O(r); no sublinear or 256-bit claim",
        },
        "limits": ["small-prime exhaustive fixtures only; no 256-bit claim",
                   "public O(r) P table retained; no sublinear-table claim",
                   "K/To/etale stages retained from accepted baseline; this is B extraction only",
                   "wall is machine-dependent single-process timing"],
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "wall_seconds": time.perf_counter() - t0,
    }
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
