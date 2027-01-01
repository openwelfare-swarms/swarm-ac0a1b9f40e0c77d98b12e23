"""S2-100x-attack probe on the identical p=19,r=13 instance.

Derives the exact D_L and derivative baseline from ee4fb1f's loop and tests a
mathematically equivalent prefix-reuse tensor evaluation that computes all 81
labels with a shared product tree.  Counts exact F2 mul/add primitive calls and
proves equality of D and all four derivative arrays.  No extrapolation.
"""
from __future__ import annotations

import json
import resource
import sys
import time
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CAND_ROOT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("/tmp/kappa-ee4fb1f")
sys.path.insert(0, str(CAND_ROOT / "artifacts" / "prime-field-formal-source"))
sys.path.insert(0, str(CAND_ROOT / "prototypes"))
import geom_e2e_prototype as base
import geom_e2e_full as full

p, A, B, P, Q, r = 19, 0, 2, (4, 3), (8, 1), 13
F = base.make_F2(p)
U, V = full._e3_basis(F, A, B)
WV = base.norm_W(F, A, B, V)
h0 = [F.sub(F.zero(), U[0]), F.one(), F.zero()]
hs = [h0, base.matvec(F, WV, h0), base.matvec(F, WV, base.matvec(F, WV, h0))]

def fp_add(X, Y):
    if X is None: return Y
    if Y is None: return X
    x, y = X; x2, y2 = Y
    if x == x2:
        if (y + y2) % p == 0: return None
        m = (3*x*x + A) * pow(2*y, -1, p) % p
    else:
        m = (y2 - y) * pow(x2 - x, -1, p) % p
    z = (m*m - x - x2) % p
    return z, (m*(x-z) - y) % p

def fp_mul(k, X):
    out = None; q = X
    while k:
        if k & 1: out = fp_add(out, q)
        q = fp_add(q, q); k >>= 1
    return out

ptidx = {None: 0}
for j in range(1, r):
    ptidx[fp_mul(j, P)] = j
def ptlin(ac, bc):
    return fp_add(fp_mul(ac % r, P), fp_mul(bc % r, Q))
_, av, bv, aw, bw = base.quat_basis(r)
vmod = [ptidx[ptlin(av[i], bv[i])] for i in range(4)]
wmod = [ptidx[ptlin(aw[i], bw[i])] for i in range(4)]
C, dC = full.frames(p, A, B, P, r)
labels = list(product(range(3), repeat=4))
def ev(Cv, co):
    return F.add(F.add(F.mul(co[0], (int(Cv[0]) % p, 0)),
                       F.mul(co[1], (int(Cv[1]) % p, 0))),
                 F.mul(co[2], (int(Cv[2]) % p, 0)))
vcache = [[ev(C[u], hs[l]) for l in range(3)] for u in range(r)]
dcache = [[ev(dC[u], hs[l]) for l in range(3)] for u in range(r)]

cnt = {"base_mul": 0, "base_add": 0, "opt_mul": 0, "opt_add": 0}
def M(k, a, b): cnt[k] += 1; return F.mul(a, b)
def Aa(k, a, b): cnt[k] += 1; return F.add(a, b)

def baseline_D():
    D = [F.zero()] * 81; dD = [[F.zero()] * 4 for _ in range(81)]
    for h in range(r):
        for j in range(r):
            us = [(h*vmod[i] + j*wmod[i]) % r for i in range(4)]
            sets = [[vcache[us[i]][l] for l in range(3)] for i in range(4)]
            dsets = [[dcache[us[i]][l] for l in range(3)] for i in range(4)]
            for idx, lab in enumerate(labels):
                pr = F.one(); pd = [F.one()] * 4
                for i in range(4):
                    pr = M("base_mul", pr, sets[i][lab[i]])
                    for dd in range(4):
                        pd[dd] = M("base_mul", pd[dd],
                                   sets[i][lab[i]] if i != dd else dsets[i][lab[i]])
                D[idx] = Aa("base_add", D[idx], pr)
                for dd in range(4):
                    dD[idx][dd] = Aa("base_add", dD[idx][dd], pd[dd])
    return D, dD

def optimized_D():
    D = [F.zero()] * 81; dD = [[F.zero()] * 4 for _ in range(81)]
    for h in range(r):
        for j in range(r):
            us = [(h*vmod[i] + j*wmod[i]) % r for i in range(4)]
            sets = [[vcache[us[i]][l] for l in range(3)] for i in range(4)]
            dsets = [[dcache[us[i]][l] for l in range(3)] for i in range(4)]
            pv = [F.one()]; pd = [[] for _ in range(4)]
            for i in range(4):
                s = sets[i]; sd = dsets[i]
                nv = [M("opt_mul", val, s[l]) for val in pv for l in range(3)]
                nd = [None] * 4
                for d in range(4):
                    if d < i:
                        nd[d] = [M("opt_mul", val, s[l]) for val in pd[d] for l in range(3)]
                    elif d == i:
                        nd[d] = [M("opt_mul", val, sd[l]) for val in pv for l in range(3)]
                    else:
                        nd[d] = []
                pv, pd = nv, nd
            for idx, lab in enumerate(labels):
                D[idx] = Aa("opt_add", D[idx], pv[idx])
                for d in range(4):
                    dD[idx][d] = Aa("opt_add", dD[idx][d], pd[d][idx])
    return D, dD

t0 = time.perf_counter(); D0, dD0 = baseline_D(); tbase = time.perf_counter() - t0
t1 = time.perf_counter(); D1, dD1 = optimized_D(); topt = time.perf_counter() - t1
assert D0 == D1 and dD0 == dD1
out = {
    "status": "Verified exact equivalence on the declared finite instance; no 100x claim",
    "instance": {"p": p, "A": A, "B": B, "P": list(P), "Q": list(Q), "r": r,
                 "h_j_pairs": r*r, "labels": 81, "factors": 4},
    "operation_model": "F2 primitive calls: every F2.mul is one unit and F2.add is one unit; counts recorded separately; Python time is corroboration only",
    "baseline": {"mul": cnt["base_mul"], "add": cnt["base_add"], "total": cnt["base_mul"]+cnt["base_add"], "wall_seconds": tbase},
    "optimized": {"mul": cnt["opt_mul"], "add": cnt["opt_add"], "total": cnt["opt_mul"]+cnt["opt_add"], "wall_seconds": topt},
    "ratios": {"mul": cnt["base_mul"]/cnt["opt_mul"],
                "total_mul_plus_add": (cnt["base_mul"]+cnt["base_add"])/(cnt["opt_mul"]+cnt["opt_add"]),
                "wall_corroboration": tbase/topt},
    "exact_equality": {"D_equal": D0 == D1, "dD_equal": dD0 == dD1, "all": D0 == D1 and dD0 == dD1},
    "gap_to_100x": {"required_opt_total": (cnt["base_mul"]+cnt["base_add"])/100,
                    "observed_opt_total": cnt["opt_mul"]+cnt["opt_add"],
                    "absent_factor": ((cnt["base_mul"]+cnt["base_add"])/100) and 100/((cnt["base_mul"]+cnt["base_add"])/(cnt["opt_mul"]+cnt["opt_add"]))},
    "unmeasured_terms": ["remaining candidate setup/frame/F2 evaluation costs outside this D_L/dD block",
                         "bit-level machine cost", "per-table memory allocation"],
}
out["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
print(json.dumps(out, indent=2, sort_keys=True))
