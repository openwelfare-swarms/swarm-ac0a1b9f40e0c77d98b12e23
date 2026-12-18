#!/usr/bin/env python3
"""Instrumented compressed D_L solve_public for p=19/r=13 with full K/rank/etale checks."""
from __future__ import annotations
import math, sys, time
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "prototypes"), str(ROOT / "artifacts/prime-field-formal-source")]
import geom_e2e_prototype as base
import geom_e2e_full_93 as full


def solve_compressed(p, A, B, P, Q, r, *, negative_nonisotropic=False, negative_mu=False, count_mul=None):
    t0 = time.perf_counter()
    F = base.make_F2(p)
    U, V = full._e3_basis(F, A, B)
    WV = base.norm_W(F, A, B, V)
    h0 = [F.sub(F.zero(), U[0]), F.one(), F.zero()]
    hs = [h0, base.matvec(F, WV, h0), base.matvec(F, WV, base.matvec(F, WV, h0))]
    shift_ok = []
    for j in range(3):
        img = base.matvec(F, WV, hs[j])
        target = hs[(j + 1) % 3]
        okp = False
        for k in range(3):
            if target[k] != F.zero():
                ratio = F.mul(img[k], F.inv(target[k]))
                okp = all(F.mul(target[l], ratio) == img[l] for l in range(3))
                break
        shift_ok.append(okp)
    y, C, dC = full._frames_y(p, A, B, P, r)
    bad_val, bad_der, der_pairs, K = full._k_and_frame_assertions(p, A, B, P, r, C, dC)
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
    E3f = base.find_E3_points(F, A, B)
    etale_x_roots = len({Q[0] for Q in E3f})
    etale_geometric_points = len(E3f) + 1
    etale_rational_points = len([Q for Q in E3f if Q[0][1] == 0 and Q[1][1] == 0]) + 1
    point_to_idx = {None: 0}; Ppt = tuple(P); Qpt = tuple(Q)
    for j in range(1, r):
        point_to_idx[full._ec_mul(p, A, j, Ppt)] = j
    def point_of_linear(ac, bc):
        return full._ec_add_fp(p, A, full._ec_mul(p, A, ac % r, Ppt), full._ec_mul(p, A, bc % r, Qpt))
    uv, av, bv, aw, bw = base.quat_basis(r)
    vmod, wmod = [], []
    for i in range(4):
        Tv = point_of_linear(av[i], bv[i]); Tw = point_of_linear(aw[i], bw[i])
        if Tv not in point_to_idx or Tw not in point_to_idx: raise ValueError("plane outside subgroup")
        vmod.append(point_to_idx[Tv]); wmod.append(point_to_idx[Tw])
    if negative_nonisotropic: vmod = [(vmod[0] + 1) % r] + vmod[1:]
    labels = list(product(range(3), repeat=4))
    def ev(Cv, co):
        return F.add(F.add(F.mul(co[0], (Cv[0] % p, 0)), F.mul(co[1], (Cv[1] % p, 0))), F.mul(co[2], (Cv[2] % p, 0)))
    def outer2(u, v):
        out = []
        for x in u:
            for y in v: out.append(F.mul(x, y))
        return out
    D = [F.zero()] * 81; dD = [[F.zero()] * 4 for _ in range(81)]
    for h in range(r):
        for j in range(r):
            us = [(h * vmod[i] + j * wmod[i]) % r for i in range(4)]
            sm = sum(x * x for x in us)
            if sm % r and not negative_nonisotropic: raise ValueError("plane vector not isotropic")
            fac = pow(y, 3 * (sm // r), p)
            sets = [[ev(C[ui], hs[ll]) for ll in range(3)] for ui in us]
            dsets = [[ev(dC[ui], hs[ll]) for ll in range(3)] for ui in us]
            p01 = outer2(sets[0], sets[1]); p23 = outer2(sets[2], sets[3]); base4 = outer2(p01, p23)
            for k in range(81): D[k] = F.add(D[k], F.scale(fac, base4[k]))
            for dd in range(4):
                ddat = dsets[dd]
                if dd == 0: der = outer2(outer2(ddat, sets[1]), p23)
                elif dd == 1: der = outer2(outer2(sets[0], ddat), p23)
                elif dd == 2: der = outer2(p01, outer2(ddat, sets[3]))
                else: der = outer2(p01, outer2(sets[2], ddat))
                if negative_mu and dd == 0:
                    # full93 scales the dd=0 factor term at every one of the
                    # four factors, i.e. 2^4 on the full derivative product.
                    der = [F.scale(16, x) for x in der]
                for k in range(81): dD[k][dd] = F.add(dD[k][dd], F.scale(fac, der[k]))
    zeros = [i for i, x in enumerate(D) if x == F.zero()]
    simple = [i for i in zeros if any(dD[i][d] != F.zero() for d in range(4))]
    multi = [i for i in zeros if all(dD[i][d] == F.zero() for d in range(4))]
    ratio_groups = {}
    for si in simple:
        g = dD[si]; nrm = F.zero()
        for x in g: nrm = F.add(nrm, F.mul(x, x))
        rr = tuple(F.mul(F.scale(r, F.mul(x, x)), F.inv(nrm)) for x in g)
        ratio_groups.setdefault(rr, []).append(si)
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
    idxmap = {lab: i for i, lab in enumerate(labels)}
    def mul3(a, b): return tuple((x + y) % 3 for x, y in zip(a, b))
    def sub3(a, b): return tuple((x - y) % 3 for x, y in zip(a, b))
    To = [[F.mul(o[idxmap[mul3(k, hh)]], o[idxmap[sub3(k, hh)]]) for hh in labels] for k in labels]
    Mx = [row[:] for row in To]; rank = 0
    for col in range(81):
        piv = next((q for q in range(rank, 81) if Mx[q][col] != F.zero()), None)
        if piv is None: continue
        Mx[rank], Mx[piv] = Mx[piv], Mx[rank]
        iv = F.inv(Mx[rank][col]); Mx[rank] = [F.mul(iv, x) for x in Mx[rank]]
        for q in range(81):
            if q != rank and Mx[q][col] != F.zero():
                f = Mx[q][col]
                Mx[q] = [F.sub(Mx[q][c], F.mul(f, Mx[rank][c])) for c in range(81)]
        rank += 1
    To_symmetric = all(o[idxmap[tuple((-x) % 3 for x in k)]] == o[idxmap[k]] for k in labels)
    recovered = set(); best_cols = None; best_norm = False; zero_label_set = {labels[i] for i in zeros}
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
            if not norm_q or pred_zero != zero_label_set: continue
            for tc in tcs:
                if all(M[1][jc] % r == (tc * M[0][jc]) % r for jc in range(2)) and full._ec_mul(p, A, tc, Ppt) == Qpt:
                    recovered.add(tc); best_cols = cols; best_norm = norm_q
    t_hat = next(iter(recovered)) if len(recovered) == 1 else None
    eq_ok = t_hat is not None and full._ec_mul(p, A, t_hat, Ppt) == Qpt
    B_zero_ok = best_cols is not None and all((D[labels.index(k)] == F.zero()) == any(sum(best_cols[j][i] * k[i] for i in range(4)) % 3 == 0 for j in range(4)) for k in labels)
    norm_ok = bool(best_norm); ratio_cols = len(best_cols) if best_cols is not None else 0
    ok = (len(zeros) == 65 and len(simple) == 32 and len(multi) == 33 and len(ratio_groups) == 4 and B_zero_ok and norm_ok and eq_ok and all(shift_ok) and rank == 16 and To_symmetric and bad_val == 0 and bad_der == 0 and der_pairs > 0 and psi3_sqfree and etale_x_roots == 4 and etale_geometric_points == 9 and not negative_nonisotropic and not negative_mu)
    return {"p": p, "A": A, "B": B, "r": r, "P": list(P), "Q": list(Q), "zeros": len(zeros), "simple": len(simple), "multi": len(multi), "ratio_groups": len(ratio_groups), "B_zero_ok": B_zero_ok, "norm_ok": norm_ok, "shift_ok": shift_ok, "ratio_cols": ratio_cols, "t_hat": t_hat, "eq_ok": eq_ok, "rank_To": rank, "To_symmetric": To_symmetric, "K_bad_pairs": bad_val, "derivative_bad_pairs": bad_der, "derivative_pairs_checked": der_pairs, "etale_psi3_squarefree": psi3_sqfree, "etale_x_roots_Fp2": etale_x_roots, "etale_geometric_points": etale_geometric_points, "etale_rational_points": etale_rational_points, "frame_y": y, "ok": ok, "ops": r * r * 81 * 4, "wall_seconds": time.perf_counter() - t0}
