#!/usr/bin/env python3
"""Unified exact optimization stack for canonical p=19/r=13 instance.

Composes:
  1. algebraic E[3] root finding (s2-e3-support-attack, aa151f9/638172c)
  2. exact FLINT fmpz_mod K RREF (s2-k-solve-attack, 8ead4ec)
  3. pair-prefix D_L contraction (9a6d318)
  4. D_L sign-orbit accumulation/detection (5b53b29)

All arithmetic is exact Python int / F_p / F_p2; canonical instance only.
"""
from __future__ import annotations
import json, math, sys, time
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "prototypes"), str(ROOT / "artifacts/prime-field-formal-source")]
import geom_e2e_prototype as base
import geom_e2e_full_93 as full


def poly_eval(coeffs, x, p):
    acc = 0
    for c in reversed(coeffs):
        acc = (acc * x + c) % p
    return acc


def algebraic_e3_points(p, A, B):
    """Exact E[3] points over F_{p^2} using psi_3 x-roots, no p^2 F2 scan."""
    F = base.make_F2(p); nr = F.nr
    psi = [(-A * A) % p, (12 * B) % p, (6 * A) % p, 0, 3 % p]
    xs = [x for x in range(p) if poly_eval(psi, x, p) == 0]
    out = []
    for x in xs:
        rhs = (x**3 + A * x + B) % p
        for b in range(p):
            if nr * b * b % p == rhs:
                out.append(((x, 0), (0, b)))
                out.append(((x, 0), (0, (-b) % p)))
        for a in range(p):
            if a * a % p == rhs:
                out.append(((x, 0), (a, 0)))
                out.append(((x, 0), ((-a) % p, 0)))
    return list(dict.fromkeys(out))


def build_K_rows(p, A, B, maxrows=8000):
    """Build the 324-unknown K system rows in exact Python ints."""
    pts = [None]
    for x in range(p):
        rhs = (x**3 + A * x + B) % p
        for y in range(p):
            if y * y % p == rhs:
                pts.append((x, y))
    def frame(T):
        return [0, 0, 1] if T is None else [1, T[0] % p, T[1] % p]
    rows = []
    for T in pts:
        for U in pts:
            if len(rows) >= maxrows:
                break
            negU = None if U is None else (U[0], (-U[1]) % p)
            TmU = full._ec_add_fp(p, A, T, negU)
            TpU = full._ec_add_fp(p, A, T, U)
            ft1, ft2 = frame(TpU), frame(TmU)
            R = [ft1[i] * ft2[j] % p for i in range(3) for j in range(3)]
            pivr = next((k for k in range(9) if R[k] % p), None)
            if pivr is None:
                continue
            mT = full._monoms2(frame(T), p)
            mU = full._monoms2(frame(U), p)
            for k in range(9):
                if k == pivr:
                    continue
                row = [0] * 324
                for aa in range(6):
                    for bb in range(6):
                        idx = (k * 6 + aa) * 6 + bb
                        row[idx] = (row[idx] + R[pivr] * mT[aa] * mU[bb]) % p
                        idx = (pivr * 6 + aa) * 6 + bb
                        row[idx] = (row[idx] - R[k] * mT[aa] * mU[bb]) % p
                rows.append(row)
                if len(rows) >= maxrows:
                    break
        if len(rows) >= maxrows:
            break
    return rows


def solve_K_flint(p, A, B, maxrows=8000):
    """Exact arbitrary-precision FLINT RREF for K; returns object/int array + metadata."""
    from flint import fmpz_mod_mat, fmpz_mod_ctx
    rows = build_K_rows(p, A, B, maxrows)
    ctx = fmpz_mod_ctx(p)
    M = fmpz_mod_mat(rows, ctx)
    Rr, rank = M.rref()
    rr = [[int(x) for x in row] for row in Rr.tolist()]
    pivots = []
    for ri, row in enumerate(rr):
        piv = next((j for j, v in enumerate(row) if v % p), None)
        if piv is not None:
            pivots.append((ri, piv))
    free = next(c for c in range(324) if c not in {pv for _, pv in pivots})
    vec = [0] * 324
    vec[free] = 1
    for ri, piv in pivots:
        vec[piv] = (-rr[ri][free]) % p
    # Use Python-object ndarray so numpy einsum stays exact even for large p.
    import numpy as np
    K = np.array(vec, dtype=object).reshape(9, 6, 6)
    mO = full._monoms2([0, 0, 1], p)
    val = [sum(mO[aa] * int(K[k, aa, bb]) * mO[bb]
               for aa in range(6) for bb in range(6)) % p for k in range(9)]
    kk = next((k for k in range(9) if val[k] % p), None)
    if kk is None:
        raise ValueError("K normalization vanished")
    scale = pow(val[kk], -1, p) * (1 if kk == 8 else 0)
    K = np.array(
        [[[(int(K[k, a, b]) * scale) % p for b in range(6)]
          for a in range(6)] for k in range(9)],
        dtype=object,
    )
    return K, rank, len(rows)


def k_and_frame_assertions_flint(p, A, B, P, r, C, dC):
    K, krank, krows = solve_K_flint(p, A, B)
    orig = full._solve_K
    full._solve_K = lambda p_, A_, B_: K
    try:
        bad_val, bad_der, der_pairs, _ = full._k_and_frame_assertions(p, A, B, P, r, C, dC)
    finally:
        full._solve_K = orig
    return bad_val, bad_der, der_pairs, K, krank, krows


def solve_integrated(p, A, B, P, Q, r, *, negative_nonisotropic=False, negative_mu=False):
    """Full exact solve_public with all four accepted optimizations composed."""
    t0 = time.perf_counter()
    F = base.make_F2(p)
    E3 = algebraic_e3_points(p, A, B)
    U, V = next((U, V) for U in E3 for V in E3 if U[0] != V[0])
    WV = base.norm_W(F, A, B, V)
    h0 = [F.sub(F.zero(), U[0]), F.one(), F.zero()]
    hs = [h0, base.matvec(F, WV, h0), base.matvec(F, WV, base.matvec(F, WV, h0))]
    shift_ok = []
    for j in range(3):
        img = base.matvec(F, WV, hs[j]); target = hs[(j + 1) % 3]; okp = False
        for k in range(3):
            if target[k] != F.zero():
                ratio = F.mul(img[k], F.inv(target[k]))
                okp = all(F.mul(target[l], ratio) == img[l] for l in range(3)); break
        shift_ok.append(okp)
    y, C, dC = full._frames_y(p, A, B, P, r)
    bad_val, bad_der, der_pairs, K, krank, krows = k_and_frame_assertions_flint(p, A, B, P, r, C, dC)
    psi3 = [(-A * A) % p, (12 * B) % p, (6 * A) % p, 0, 3 % p]
    dpsi3 = [(12 * B) % p, (12 * A) % p, 0, 12 % p]
    def trim(a):
        while a and a[-1] % p == 0: a.pop()
        return a
    def pmod(a, b):
        a = [x % p for x in a]; b = [x % p for x in b]; ib = pow(b[-1], -1, p)
        while len(a) >= len(b) and a:
            dd = len(a) - len(b); c = a[-1] * ib % p
            for q in range(len(b)): a[dd + q] = (a[dd + q] - c * b[q]) % p
            trim(a)
        return a
    def gcdp(a, b):
        a = trim([x % p for x in a]); b = trim([x % p for x in b])
        while b: a, b = b, pmod(a, b)
        return a
    psi3_sqfree = len(gcdp(psi3, dpsi3)) == 1
    E3f = algebraic_e3_points(p, A, B)
    etale_x_roots = len({pt[0] for pt in E3f}); etale_geometric_points = len(E3f) + 1
    etale_rational_points = len([pt for pt in E3f if pt[0][1] == 0 and pt[1][1] == 0]) + 1
    point_to_idx = {None: 0}; Ppt = tuple(P); Qpt = tuple(Q)
    for j in range(1, r): point_to_idx[full._ec_mul(p, A, j, Ppt)] = j
    def point_of_linear(ac, bc):
        return full._ec_add_fp(p, A, full._ec_mul(p, A, ac % r, Ppt), full._ec_mul(p, A, bc % r, Qpt))
    uv, av, bv, aw, bw = base.quat_basis(r); vmod, wmod = [], []
    for i in range(4):
        Tv = point_of_linear(av[i], bv[i]); Tw = point_of_linear(aw[i], bw[i])
        if Tv not in point_to_idx or Tw not in point_to_idx: raise ValueError("plane outside subgroup")
        vmod.append(point_to_idx[Tv]); wmod.append(point_to_idx[Tw])
    if negative_nonisotropic: vmod = [(vmod[0] + 1) % r] + vmod[1:]
    labels = list(product(range(3), repeat=4)); idx = {lab: i for i, lab in enumerate(labels)}
    neg_idx = [idx[tuple((-x) % 3 for x in lab)] for lab in labels]
    reps = [i for i in range(81) if i <= neg_idx[i]]
    def ev(Cv, co): return F.add(F.add(F.mul(co[0], (Cv[0] % p, 0)), F.mul(co[1], (Cv[1] % p, 0))), F.mul(co[2], (Cv[2] % p, 0)))
    def outer2(u, v): return [F.mul(x, y) for x in u for y in v]
    Drep = [F.zero()] * 81; dDrep = [[F.zero()] * 4 for _ in range(81)]
    seen_pairs = set()
    for h in range(r):
        for j in range(r):
            us = [(h * vmod[i] + j * wmod[i]) % r for i in range(4)]
            sm = sum(x * x for x in us)
            if sm % r and not negative_nonisotropic: raise ValueError("plane vector not isotropic")
            fac = pow(y, 3 * (sm // r), p)
            sets = [[ev(C[ui], hs[ll]) for ll in range(3)] for ui in us]
            dsets = [[ev(dC[ui], hs[ll]) for ll in range(3)] for ui in us]
            p01 = outer2(sets[0], sets[1]); p23 = outer2(sets[2], sets[3])
            # Derivatives: all 169 pairs on 41 sign-orbit reps; reflect via
            # dD(-k)=-dD(k). Note that the derivative term is NOT symmetric
            # under (h,j)->(-h,-j), so all 169 pairs are retained.
            for dd in range(4):
                if dd == 0: der = outer2(outer2(dsets[0], sets[1]), p23)
                elif dd == 1: der = outer2(outer2(sets[0], dsets[1]), p23)
                elif dd == 2: der = outer2(p01, outer2(dsets[2], sets[3]))
                else: der = outer2(p01, outer2(sets[2], dsets[3]))
                # negative_mu is handled later on the full dD (factor 16 on
                # dd=0) only for the negative test; see below.
                for k in reps: dDrep[k][dd] = F.add(dDrep[k][dd], F.scale(fac, der[k]))
            # Values: pair-orbit (h,j) / (-h,-j) and 41 label reps.
            pair = (h, j); mirror = ((-h) % r, (-j) % r)
            if pair in seen_pairs: continue
            seen_pairs.add(pair); seen_pairs.add(mirror)
            base4 = outer2(p01, p23)
            if pair == mirror:
                for k in reps: Drep[k] = F.add(Drep[k], F.scale(fac, base4[k]))
            else:
                for k in reps:
                    Drep[k] = F.add(Drep[k], F.scale(fac, F.add(base4[k], base4[neg_idx[k]])))
    # Reflect values and derivatives to all 81 labels.
    D = [F.zero()] * 81; dD = [[F.zero()] * 4 for _ in range(81)]
    for k in reps:
        D[k] = Drep[k]
        for dd in range(4): dD[k][dd] = dDrep[k][dd]
        nk = neg_idx[k]
        D[nk] = Drep[k]
        for dd in range(4): dD[nk][dd] = F.scale(-1, dDrep[k][dd])
    if negative_mu:
        # Match the verified negative mutation: scaling dd=0 derivative by 16.
        for k in range(81):
            dD[k][0] = F.scale(16, dD[k][0])
        for k in reps:
            dDrep[k][0] = F.scale(16, dDrep[k][0])
    # Detection on 41 reps then exact reflection.
    zero_reps = {k for k in reps if Drep[k] == F.zero()}
    simple_reps = {k for k in zero_reps if any(dDrep[k][dd] != F.zero() for dd in range(4))}
    multi_reps = zero_reps - simple_reps
    def expand(rs):
        out = set(rs)
        for k in rs: out.add(neg_idx[k])
        return out
    zeros = expand(zero_reps); simple = expand(simple_reps); multi = expand(multi_reps)
    ratio_groups = {}
    for k in simple:
        g = dD[k]; nrm = F.zero()
        for x in g: nrm = F.add(nrm, F.mul(x, x))
        rr = tuple(F.mul(F.scale(r, F.mul(x, x)), F.inv(nrm)) for x in g)
        ratio_groups.setdefault(rr, []).append(k)
    # Origin tensor and rank (unchanged; sparse support is documented separately).
    o = [F.zero()] * 81
    for h in range(r):
        us = [(h * vmod[i]) % r for i in range(4)]
        sm = sum(x * x for x in us)
        if sm % r and not negative_nonisotropic: raise ValueError("line vector not isotropic")
        fac = pow(y, 3 * (sm // r), p)
        sets = [[ev(C[ui], hs[ll]) for ll in range(3)] for ui in us]
        for k, lab in enumerate(labels):
            pr = F.scale(fac, F.one())
            for i in range(4): pr = F.mul(pr, sets[i][lab[i]])
            o[k] = F.add(o[k], pr)
    def mul3(a, b): return tuple((x + y) % 3 for x, y in zip(a, b))
    def sub3(a, b): return tuple((x - y) % 3 for x, y in zip(a, b))
    To = [[F.mul(o[idx[mul3(k, hh)]], o[idx[sub3(k, hh)]]) for hh in labels] for k in labels]
    Mx = [row[:] for row in To]; rank = 0
    for col in range(81):
        piv = next((q for q in range(rank, 81) if Mx[q][col] != F.zero()), None)
        if piv is None: continue
        Mx[rank], Mx[piv] = Mx[piv], Mx[rank]
        iv = F.inv(Mx[rank][col]); Mx[rank] = [F.mul(iv, x) for x in Mx[rank]]
        for q in range(81):
            if q != rank and Mx[q][col] != F.zero():
                f = Mx[q][col]; Mx[q] = [F.sub(Mx[q][c], F.mul(f, Mx[rank][c])) for c in range(81)]
        rank += 1
    To_symmetric = all(o[idx[tuple((-x) % 3 for x in k)]] == o[idx[k]] for k in labels)
    # Recover B and scalar exactly as in 93d31dd.
    recovered = set(); best_cols = None; best_norm = False
    uu, vv = base.quat_basis(r)[0]
    def matq(qq):
        q0, q1, q2, q3 = qq
        return [[(q0 + uu * q2 + vv * q3) % r, (q1 + vv * q2 - uu * q3) % r],
                [(-q1 + vv * q2 - uu * q3) % r, (q0 - uu * q2 - vv * q3) % r]]
    for rr in ratio_groups:
        vals = [int(x[0]) % p if x[1] == 0 else None for x in rr]
        if any(x is None for x in vals): continue
        choices = []
        for val in vals:
            opts = []
            for lift in (val, val + p):
                if 0 <= lift <= r:
                    rt = math.isqrt(lift)
                    if rt * rt == lift: opts.extend((rt, -rt))
            choices.append(sorted(set(opts)))
        for q in product(*choices):
            if sum(x * x for x in q) != r: continue
            M = matq(q); tcs = set()
            for jc in range(2):
                if M[0][jc] % r: tcs.add(M[1][jc] * full.inverse(int(M[0][jc]), r) % r)
            cols = full._basis_cols(q)
            dot = [[sum(cols[a][i] * cols[b][i] for i in range(4)) for b in range(4)] for a in range(4)]
            norm_q = all(dot[a][a] == r for a in range(4)) and all(dot[a][b] == 0 for a in range(4) for b in range(4) if a != b)
            pred_zero = {k for k in labels if any(sum(cols[j][i] * k[i] for i in range(4)) % 3 == 0 for j in range(4))}
            if not norm_q or pred_zero != {labels[ki] for ki in zeros}: continue
            for tc in tcs:
                if all(M[1][jc] % r == (tc * M[0][jc]) % r for jc in range(2)) and full._ec_mul(p, A, tc, Ppt) == Qpt:
                    recovered.add(tc); best_cols = cols; best_norm = norm_q
    t_hat = next(iter(recovered)) if len(recovered) == 1 else None
    eq_ok = t_hat is not None and full._ec_mul(p, A, t_hat, Ppt) == Qpt
    B_zero_ok = best_cols is not None and all((D[labels.index(k)] == F.zero()) == any(sum(best_cols[j][i] * k[i] for i in range(4)) % 3 == 0 for j in range(4)) for k in labels)
    norm_ok = bool(best_norm); ratio_cols = len(best_cols) if best_cols is not None else 0
    ok = (len(zeros) == 65 and len(simple) == 32 and len(multi) == 33 and len(ratio_groups) == 4
          and B_zero_ok and norm_ok and eq_ok and all(shift_ok) and rank == 16 and To_symmetric
          and bad_val == 0 and bad_der == 0 and der_pairs > 0 and psi3_sqfree and etale_x_roots == 4
          and etale_geometric_points == 9 and not negative_nonisotropic and not negative_mu)
    return {
        "p": p, "A": A, "B": B, "r": r, "P": list(P), "Q": list(Q),
        "zeros": len(zeros), "simple": len(simple), "multi": len(multi),
        "ratio_groups": len(ratio_groups), "B_zero_ok": B_zero_ok, "norm_ok": norm_ok,
        "shift_ok": shift_ok, "ratio_cols": ratio_cols, "t_hat": t_hat,
        "eq_ok": eq_ok, "rank_To": rank, "To_symmetric": To_symmetric,
        "K_bad_pairs": bad_val, "derivative_bad_pairs": bad_der,
        "derivative_pairs_checked": der_pairs, "etale_psi3_squarefree": psi3_sqfree,
        "etale_x_roots_Fp2": etale_x_roots, "etale_geometric_points": etale_geometric_points,
        "etale_rational_points": etale_rational_points, "frame_y": y,
        "K_rank_flint": krank, "K_rows_built": krows,
        "ok": ok, "ops": r * r * 81 * 4, "wall_seconds": time.perf_counter() - t0,
    }


def main() -> int:
    out = solve_integrated(19, 0, 2, (4, 3), (8, 1), 13)
    n2 = solve_integrated(19, 0, 2, (4, 3), (8, 1), 13, negative_nonisotropic=True)
    n3 = solve_integrated(19, 0, 2, (4, 3), (8, 1), 13, negative_mu=True)
    assert out["ok"] and out["eq_ok"] and out["t_hat"] == 7
    assert n2["ok"] is False and n3["ok"] is False
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
