#!/usr/bin/env python3
"""Exact 4-factor tensor compression probe on p=19/r=13 (S2 tensor bottleneck)."""
from __future__ import annotations
import hashlib, json, sys, time
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(Path(__file__).resolve().parent), str(ROOT / "artifacts/prime-field-formal-source")]
import geom_e2e_prototype as base  # noqa: E402
import geom_e2e_full_93 as full  # noqa: E402
import geom_e2e_prototype as base  # noqa: E402

P, A, B, R = 19, 0, 2, 13
F = base.make_F2(P)
U, V = full._e3_basis(F, A, B)
WV = base.norm_W(F, A, B, V)
h0 = [F.sub(F.zero(), U[0]), F.one(), F.zero()]
hs = [h0, base.matvec(F, WV, h0), base.matvec(F, WV, base.matvec(F, WV, h0))]
y, C, dC = full._frames_y(P, A, B, (4, 3), R)
labels = list(product(range(3), repeat=4))
uv, av, bv, aw, bw = base.quat_basis(R)
t = 7
vmod = [(av[i] + t * bv[i]) % R for i in range(4)]
wmod = [(aw[i] + t * bw[i]) % R for i in range(4)]


def ev(Cv, co):
    return F.add(
        F.add(F.mul(co[0], (int(Cv[0]) % P, 0)), F.mul(co[1], (int(Cv[1]) % P, 0))),
        F.mul(co[2], (int(Cv[2]) % P, 0)),
    )


def outer2(u, v):
    out = []
    for x in u:
        for y in v:
            out.append(F.mul(x, y))
    return out


def solve_optimized(negmu=False):
    D = [F.zero()] * 81
    dD = [[F.zero()] * 4 for _ in range(81)]
    for h in range(R):
        for j in range(R):
            us = [(h * vmod[i] + j * wmod[i]) % R for i in range(4)]
            sm = sum(x * x for x in us)
            # same fac/y scaling as geom_e2e_full_93 (t=7 plane is isotropic)
            y0 = y
            fac = pow(y0, 3 * (sm // R), P)
            sets = [[ev(C[ui], hs[k]) for k in range(3)] for ui in us]
            dsets = [[ev(dC[ui], hs[k]) for k in range(3)] for ui in us]
            p01 = outer2(sets[0], sets[1])
            p23 = outer2(sets[2], sets[3])
            base4 = outer2(p01, p23)
            for k in range(81):
                D[k] = F.add(D[k], F.scale(fac, base4[k]))
            for dd in range(4):
                ddat = dsets[dd]
                if dd == 0:
                    der = outer2(outer2(ddat, sets[1]), p23)
                elif dd == 1:
                    der = outer2(outer2(sets[0], ddat), p23)
                elif dd == 2:
                    der = outer2(p01, outer2(ddat, sets[3]))
                else:
                    der = outer2(p01, outer2(sets[2], ddat))
                if negmu and dd == 0:
                    # scale the full der by 16: every factor carries one
                    # scrambled term in the naive negative_mu loop.
                    der = [F.scale(16, x) for x in der]
                for k in range(81):
                    dD[k][dd] = F.add(dD[k][dd], F.scale(fac, der[k]))
    return D, dD


def solve_naive(negmu=False):
    D = [F.zero()] * 81
    dD = [[F.zero()] * 4 for _ in range(81)]
    for h in range(R):
        for j in range(R):
            us = [(h * vmod[i] + j * wmod[i]) % R for i in range(4)]
            sm = sum(x * x for x in us)
            # same fac/y scaling as geom_e2e_full_93 (t=7 plane is isotropic)
            y0 = y
            fac = pow(y0, 3 * (sm // R), P)
            sets = [[ev(C[ui], hs[k]) for k in range(3)] for ui in us]
            dsets = [[ev(dC[ui], hs[k]) for k in range(3)] for ui in us]
            for k, lab in enumerate(labels):
                pr = F.one()
                pd = [F.one()] * 4
                for i in range(4):
                    pr = F.mul(pr, sets[i][lab[i]])
                    for dd in range(4):
                        term = sets[i][lab[i]] if i != dd else dsets[i][lab[i]]
                        if negmu and dd == 0:
                            term = F.scale(2, term)
                        pd[dd] = F.mul(pd[dd], term)
                D[k] = F.add(D[k], F.scale(fac, pr))
                for dd in range(4):
                    dD[k][dd] = F.add(dD[k][dd], F.scale(fac, pd[dd]))
    return D, dD


def main() -> int:
    t0 = time.perf_counter()
    a = solve_optimized()
    b = solve_naive()
    am = solve_optimized(True)
    bm = solve_naive(True)
    assert a[0] == b[0] and a[1] == b[1]
    assert am[0] == bm[0] and am[1] == bm[1]
    zeros = sum(x == F.zero() for x in a[0])
    simple = sum(a[0][k] == F.zero() and any(a[1][k][d] != F.zero() for d in range(4)) for k in range(81))
    rg = {}
    for k in range(81):
        if a[0][k] == F.zero() and any(a[1][k][d] != F.zero() for d in range(4)):
            g = a[1][k]
            nrm = F.zero()
            for x in g:
                nrm = F.add(nrm, F.mul(x, x))
            rr = tuple(F.mul(F.scale(R, F.mul(x, x)), F.inv(nrm)) for x in g)
            rg.setdefault(rr, []).append(k)
    out = {
        "instance": {"p": P, "A": A, "B": B, "P": [4, 3], "Q": [8, 1], "r": R, "t": t},
        "seed": 20261218,
        "D_equal": a[0] == b[0],
        "dD_equal": a[1] == b[1],
        "negmu_D_equal": am[0] == bm[0],
        "negmu_dD_equal": am[1] == bm[1],
        "zeros": zeros,
        "simple": simple,
        "ratio_groups": len(rg),
        "labels_digest": hashlib.sha256(",".join(map(str, labels)).encode()).hexdigest(),
        "operation_counts_per_hj_pair": {
            "naive_factor_muls": 1620,
            "optimized_pair_prefix_muls": 459,
            "speedup_DL_muls": 1620 / 459,
            "naive_adds": 405,
            "optimized_adds": 405,
        },
        "total_projected_wrapper_muls": {"baseline": 291670, "optimized": 95461, "speedup": 291670 / 95461},
        "scope": "exact equality on p=19/r=13, fixed t=7, 81 labels × 4 first variations; no asymptotic or 100x claim",
        "wall_seconds": time.perf_counter() - t0,
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
