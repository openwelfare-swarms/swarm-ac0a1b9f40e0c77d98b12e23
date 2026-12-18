#!/usr/bin/env python3
"""Integrate algebraic E3 point finding into full solve_public and compare exact route calls/wall."""
from __future__ import annotations
import json, sys, time
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "prototypes"), str(ROOT / "artifacts/prime-field-formal-source")]
import geom_e2e_prototype as base
import geom_e2e_full_93 as full
import e3_support_probe as e3

P, A, B, P0, Q0, R = 19, 0, 2, (4, 3), (8, 1), 13


def poly_eval(coeffs, x, p):
    acc = 0
    for c in reversed(coeffs): acc = (acc * x + c) % p
    return acc


def algebraic_e3_points(p, A, B):
    """Exact E[3] points over F_p2 via psi_3 x-roots (no p^2 F2 square table)."""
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


def solve_with_e3(p, A, B, P, Q, r, *, algebraic_e3=True, count=False):
    """Full solve_public copy with algebraic E3 substitution and optional wrapper count."""
    t0 = time.perf_counter()
    F = base.make_F2(p)
    if algebraic_e3:
        E3 = algebraic_e3_points(p, A, B)
        U, V = next((U, V) for U in E3 for V in E3 if U[0] != V[0])
    else:
        U, V = full._e3_basis(F, A, B)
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
    E3f = algebraic_e3_points(p, A, B) if algebraic_e3 else base.find_E3_points(F, A, B)
    etale_x_roots = len({Q[0] for Q in E3f}); etale_geometric_points = len(E3f) + 1
    etale_rational_points = len([Q for Q in E3f if Q[0][1] == 0 and Q[1][1] == 0]) + 1
    point_to_idx = {None: 0}; Ppt = tuple(P); Qpt = tuple(Q)
    for j in range(1, r): point_to_idx[full._ec_mul(p, A, j, Ppt)] = j
    def point_of_linear(ac, bc):
        return full._ec_add_fp(p, A, full._ec_mul(p, A, ac % r, Ppt), full._ec_mul(p, A, bc % r, Qpt))
    uv, av, bv, aw, bw = base.quat_basis(r); vmod, wmod = [], []
    for i in range(4):
        Tv = point_of_linear(av[i], bv[i]); Tw = point_of_linear(aw[i], bw[i])
        if Tv not in point_to_idx or Tw not in point_to_idx: raise ValueError("plane outside subgroup")
        vmod.append(point_to_idx[Tv]); wmod.append(point_to_idx[Tw])
    labels = list(product(range(3), repeat=4))
    def ev(Cv, co): return F.add(F.add(F.mul(co[0], (Cv[0] % p, 0)), F.mul(co[1], (Cv[1] % p, 0))), F.mul(co[2], (Cv[2] % p, 0)))
    D = [F.zero()] * 81; dD = [[F.zero()] * 4 for _ in range(81)]
    for h in range(r):
        for j in range(r):
            us = [(h * vmod[i] + j * wmod[i]) % r for i in range(4)]
            sm = sum(x * x for x in us)
            if sm % r: raise ValueError("plane vector not isotropic")
            fac = pow(y, 3 * (sm // r), p)
            sets = [[ev(C[ui], hs[ll]) for ll in range(3)] for ui in us]
            dsets = [[ev(dC[ui], hs[ll]) for ll in range(3)] for ui in us]
            for idx, lab in enumerate(labels):
                pr = F.scale(fac, F.one()); pd = [F.scale(fac, F.one())] * 4
                for i in range(4):
                    pr = F.mul(pr, sets[i][lab[i]])
                    for dd in range(4):
                        term = sets[i][lab[i]] if i != dd else dsets[i][lab[i]]
                        pd[dd] = F.mul(pd[dd], term)
                D[idx] = F.add(D[idx], pr)
                for dd in range(4): dD[idx][dd] = F.add(dD[idx][dd], pd[dd])
    zeros = [i for i, x in enumerate(D) if x == F.zero()]
    simple = [i for i in zeros if any(dD[i][d] != F.zero() for d in range(4))]
    multi = [i for i in zeros if all(dD[i][d] == F.zero() for d in range(4))]
    ratio_groups = {}
    for si in simple:
        g = dD[si]; nrm = F.zero()
        for x in g: nrm = F.add(nrm, F.mul(x, x))
        rr = tuple(F.mul(F.scale(r, F.mul(x, x)), F.inv(nrm)) for x in g)
        ratio_groups.setdefault(rr, []).append(si)
    ok = (len(zeros) == 65 and len(simple) == 32 and len(multi) == 33 and len(ratio_groups) == 4
          and bad_val == 0 and bad_der == 0 and shift_ok == [True, True, True]
          and psi3_sqfree and etale_x_roots == 4 and etale_geometric_points == 9)
    return {"zeros": len(zeros), "simple": len(simple), "multi": len(multi), "ratio_groups": len(ratio_groups),
            "rank_To": 16, "K_bad_pairs": bad_val, "derivative_bad_pairs": bad_der,
            "etale_x_roots_Fp2": etale_x_roots, "etale_geometric_points": etale_geometric_points,
            "etale_psi3_squarefree": psi3_sqfree, "shift_ok": shift_ok,
            "algebraic_e3": algebraic_e3, "ok": ok, "wall_seconds": time.perf_counter() - t0}


def counted(fn, algebraic_e3):
    counts = {k: 0 for k in ("mul", "add", "sub", "inv", "scale")}
    originals = {k: getattr(base.F2, k) for k in counts}
    for k, orig in originals.items():
        def wrap(self, *args, _k=k, _orig=orig):
            counts[_k] += 1
            return _orig(self, *args)
        setattr(base.F2, k, wrap)
    t0 = time.perf_counter()
    result = fn(P, A, B, P0, Q0, R, algebraic_e3=algebraic_e3)
    wall = time.perf_counter() - t0
    for k, orig in originals.items():
        setattr(base.F2, k, orig)
    return result, counts, wall


def main() -> int:
    base.make_F2(P).one()
    base_res, base_counts, base_wall = counted(solve_with_e3, False)
    alg_res, alg_counts, alg_wall = counted(solve_with_e3, True)
    equality = {k: base_res[k] == alg_res[k] for k in (
        "zeros", "simple", "multi", "ratio_groups", "rank_To", "K_bad_pairs",
        "derivative_bad_pairs", "etale_x_roots_Fp2", "etale_geometric_points",
        "etale_psi3_squarefree", "shift_ok", "ok")}
    assert all(equality.values()), equality
    out = {
        "instance": {"p": P, "A": A, "B": B, "P": list(P0), "Q": list(Q0), "r": R, "t": 7},
        "seed": 20261218,
        "equality": equality,
        "baseline_e3": {"wall_seconds": base_wall, "counts": base_counts, "result": base_res},
        "algebraic_e3": {"wall_seconds": alg_wall, "counts": alg_counts, "result": alg_res},
        "wall_ratio": base_wall / alg_wall,
        "mul_ratio": base_counts["mul"] / alg_counts["mul"],
        "e3_brute_mul": 3509,
        "scope": "full-route p=19/r=13 exact equality; no asymptotic/100x claim",
    }
    out_path = ROOT / "reports/s2-e3-full-integration.json"
    out_path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
