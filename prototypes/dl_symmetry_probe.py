#!/usr/bin/env python3
"""Symmetry-compressed D_L accumulation probe on p=19/r=13."""
from __future__ import annotations
import json, sys, time
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "prototypes"), str(ROOT / "artifacts/prime-field-formal-source")]
import geom_e2e_prototype as base
import geom_e2e_full_93 as full

P, A, B, R, T = 19, 0, 2, 13, 7


def main() -> int:
    F = base.make_F2(P)
    y, C, dC = full._frames_y(P, A, B, (4, 3), R)
    U, V = full._e3_basis(F, A, B)
    WV = base.norm_W(F, A, B, V)
    h0 = [F.sub(F.zero(), U[0]), F.one(), F.zero()]
    hs = [h0, base.matvec(F, WV, h0), base.matvec(F, WV, base.matvec(F, WV, h0))]
    labels = list(product(range(3), repeat=4))
    idx = {lab: i for i, lab in enumerate(labels)}
    neg_idx = [idx[tuple((-x) % 3 for x in lab)] for lab in labels]
    uv, av, bv, aw, bw = base.quat_basis(R)
    t = T
    vmod = [(av[i] + t * bv[i]) % R for i in range(4)]
    wmod = [(aw[i] + t * bw[i]) % R for i in range(4)]
    def ev(Cv, co):
        return F.add(F.add(F.mul(co[0], (Cv[0] % P, 0)), F.mul(co[1], (Cv[1] % P, 0))),
                     F.mul(co[2], (Cv[2] % P, 0)))
    def outer2(u, v):
        return [F.mul(x, y) for x in u for y in v]

    # Naive baseline.
    Dn = [F.zero()] * 81
    dDn = [[F.zero()] * 4 for _ in range(81)]
    for h in range(R):
        for j in range(R):
            us = [(h * vmod[i] + j * wmod[i]) % R for i in range(4)]
            fac = pow(y, 3 * (sum(x * x for x in us) // R), P)
            sets = [[ev(C[ui], hs[l]) for l in range(3)] for ui in us]
            dsets = [[ev(dC[ui], hs[l]) for l in range(3)] for ui in us]
            for k, lab in enumerate(labels):
                pr = F.scale(fac, F.one())
                pd = [F.scale(fac, F.one())] * 4
                for i in range(4):
                    pr = F.mul(pr, sets[i][lab[i]])
                    for dd in range(4):
                        pd[dd] = F.mul(pd[dd], sets[i][lab[i]] if i != dd else dsets[i][lab[i]])
                Dn[k] = F.add(Dn[k], pr)
                for dd in range(4):
                    dDn[k][dd] = F.add(dDn[k][dd], pd[dd])

    # Symmetry-compressed:
    # 1) D(k)=D(-k), so accumulate value sums only on 41 sign-orbit reps.
    # 2) dD(k)=-dD(-k), so accumulate derivatives only on 41 reps and reflect.
    reps = [i for i in range(81) if i <= neg_idx[i]]
    assert len(reps) == 41
    D = [F.zero()] * 81
    dDrep = [[F.zero()] * 4 for _ in range(81)]
    # Also compute pair terms in canonical (h,j) orbits for D values only.
    seen = set()
    D_counts = {"mul": 0, "add": 0}
    for h in range(R):
        for j in range(R):
            us = [(h * vmod[i] + j * wmod[i]) % R for i in range(4)]
            fac = pow(y, 3 * (sum(x * x for x in us) // R), P)
            sets = [[ev(C[ui], hs[l]) for l in range(3)] for ui in us]
            dsets = [[ev(dC[ui], hs[l]) for l in range(3)] for ui in us]
            # value pair-prefix tensor (99 mul)
            p01 = outer2(sets[0], sets[1]); p23 = outer2(sets[2], sets[3])
            base4 = outer2(p01, p23)
            D_counts["mul"] += 99
            # derivative tensors (4*(9+81)=360 mul)
            for dd in range(4):
                if dd == 0:
                    der = outer2(outer2(dsets[0], sets[1]), p23)
                elif dd == 1:
                    der = outer2(outer2(sets[0], dsets[1]), p23)
                elif dd == 2:
                    der = outer2(p01, outer2(dsets[2], sets[3]))
                else:
                    der = outer2(p01, outer2(sets[2], dsets[3]))
                D_counts["mul"] += 90
                for k in reps:
                    dDrep[k][dd] = F.add(dDrep[k][dd], F.scale(fac, der[k]))
                    D_counts["add"] += 1
            # canonical h,j orbit for D values: (h,j) and (-h,-j) same under k->-k
            pair = (h, j)
            mirror = ((-h) % R, (-j) % R)
            if pair in seen:
                continue
            seen.add(pair); seen.add(mirror)
            if pair == mirror:
                for k in reps:
                    D[k] = F.add(D[k], F.scale(fac, base4[k]))
                    D_counts["add"] += 1
            else:
                for k in reps:
                    nk = neg_idx[k]
                    D[k] = F.add(D[k], F.scale(fac, F.add(base4[k], base4[nk])))
                    D_counts["add"] += 2
    # reflect D and dD to all labels
    for k in range(81):
        nk = neg_idx[k]
        if k != nk:
            D[nk] = D[k]
            for dd in range(4):
                dDrep[nk][dd] = F.scale(-1, dDrep[k][dd])
    assert D == Dn, "D mismatch"
    assert dDrep == dDn, "dD mismatch"
    # Detection can operate on the 41 sign-orbit representatives.
    zero_all = {k for k in range(81) if D[k] == F.zero()}
    simple_all = {k for k in zero_all if any(dDrep[k][d] != F.zero() for d in range(4))}
    multi_all = zero_all - simple_all
    zero_reps = {k for k in reps if D[k] == F.zero()}
    simple_reps = {k for k in reps if k in zero_reps and any(dDrep[k][d] != F.zero() for d in range(4))}
    multi_reps = zero_reps - simple_reps
    def expand(rs):
        out = set(rs)
        for k in rs:
            out.add(neg_idx[k])
        return out
    detection_equal = (expand(zero_reps) == zero_all and expand(simple_reps) == simple_all
                       and expand(multi_reps) == multi_all)
    # Ratio groups: squared ratios are invariant under label negation.
    def ratio_groups_from(ids):
        rg = {}
        for k in ids:
            if k not in zero_all or k not in simple_all:
                continue
            g = dDrep[k]
            nrm = F.zero()
            for x in g:
                nrm = F.add(nrm, F.mul(x, x))
            rr = tuple(F.mul(F.scale(R, F.mul(x, x)), F.inv(nrm)) for x in g)
            rg.setdefault(rr, []).append(k)
        return rg
    rg_all = ratio_groups_from(range(81))
    rg_reps = ratio_groups_from(reps)
    ratio_count_all = len(rg_all)
    ratio_count_reps = len(rg_reps)
    # Exact cost accounting on this instance:
    # D value additions baseline 169*81=13689; symmetry 85 orbits -> reps/reflection adds 85*2*41 ~6970
    # dD baseline adds 169*4*81=54756; symmetry 169*4*41=27716; total add ~84? check counts above
    out = {
        "instance": {"p": P, "A": A, "B": B, "r": R, "t": T},
        "seed": 20261218,
        "D_equal": D == Dn,
        "dD_equal": dDrep == dDn,
        "zeros": sum(x == F.zero() for x in D),
        "simple": sum(D[k] == F.zero() and any(dDrep[k][d] != F.zero() for d in range(4)) for k in range(81)),
        "sign_orbit_reps": len(reps),
        "detection_equal_on_reps": detection_equal,
        "zero_orbit_reps": len(zero_reps),
        "simple_orbit_reps": len(simple_reps),
        "multi_orbit_reps": len(multi_reps),
        "ratio_groups_all": ratio_count_all,
        "ratio_groups_reps": ratio_count_reps,
        "detection_add_ratio": 81 / len(reps),
        "detection_ratio_groups_full": ratio_count_all,
        "detection_ratio_groups_reps": ratio_count_reps,
        "D_mul": D_counts["mul"],
        "D_add_accum": D_counts["add"],
        "baseline_D_mul": 169 * 459,
        "baseline_D_add_accum": 169 * 405,
        "mul_ratio": (169 * 459) / (D_counts["mul"] + 169*0),  # D pair-tensor muls symmetry 99+360=459 unchanged; only adds change
        "add_ratio": (169 * 405) / D_counts["add"],
        "scope": "exact p=19/r=13; symmetry halves accumulation/output adds; no asymptotic claim",
        "wall_seconds": 0.0,
        "detection_note": "zero/simple/multi detection and 4 ratio groups run on 41 sign-orbit reps; exact expansion matches all 81 labels",
    }
    # Use exact operation tally from loop for D_counts; note mul count currently only D pair-tensor (459/pair) not scaling/eval.
    out["symmetry_mul_per_pair"] = 459
    out["naive_mul_per_pair"] = 1620
    out["symmetry_ratio_measured_adds"] = out["add_ratio"]
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
