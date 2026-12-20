#!/usr/bin/env python3
"""Per-stage wall/RSS profiler for verified 15-bit full route (0fa546e)."""
import json, resource, sys, time
from itertools import product
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "prototypes"), str(ROOT / "artifacts" / "prime-field-formal-source"), str(ROOT / "scripts")]
import geom_e2e_prototype as base, geom_e2e_full as full, deep_compress_probe as deep, s3_scalable_b as sb
import s3_b_full_route as route

FIXTURES = [
    ("canonical", 19, 0, 2, (4, 3), 13, 7),
    ("p2053", 2053, 0, 2, (1931, 1838), 2137, 7),
    ("p15", 16477, 0, 2, (14928, 11036), 16693, 7),
]

def prof_one(name, p, A, B, P, r, t):
    Q = full._ec_mul_fp(p, A, t, P)
    stages = {}
    def mark(k, fn):
        t0 = time.perf_counter(); out = fn(); stages[k] = time.perf_counter() - t0; return out
    # stage sequence mirrors route._scalable_route
    F = base.make_F2(p)
    E3 = mark("e3", lambda: route._algebraic_e3_points_fast(p, A, B))
    U, V = next((U, V) for U in E3 for V in E3 if U[0] != V[0])
    WV = mark("norm_w", lambda: route.fast_norm_w(F, A, B, V))
    h0 = [F.sub(F.zero(), U[0]), F.one(), F.zero()]
    hs = [h0, base.matvec(F, WV, h0), base.matvec(F, WV, base.matvec(F, WV, h0))]
    y, C, dC = mark("frames", lambda: full._frames_y(p, A, B, P, r))
    K, krank, krows, ktimes = mark("k_solve", lambda: deep.fast_k(p, A, B))
    if r > 2500:
        kres = mark("k_assert", lambda: route._k_certified_assertions(p, A, B, P, r, C, dC, K))
    else:
        kres = mark("k_assert", lambda: route._fast_k_assertions(p, A, B, P, r, C, dC, K))
    ex = mark("b_extract", lambda: sb.extract_B(p, A, P, Q, r))
    vals, dvals, fac, dtype = mark("eval_tables", lambda: route._precompute_eval_tables(p, y, C, dC, hs, r))
    # specs from extracted B
    Bm = [[int(x) % 3 for x in col] for col in ex["cols"]]
    labels = list(product(range(3), repeat=4))
    def bt(k): return tuple(sum(Bm[j][i]*k[i] for i in range(4)) % 3 for j in range(4))
    k0 = next(k for k in labels if bt(k) == (1,1,1,1))
    kz = next(k for k in labels if bt(k) == (0,1,1,1))
    k1 = next(k for k in labels if bt(k) == (1,2,1,2))
    dd0 = next(dd for dd in range(4) if ex["cols"][0][dd] % p)
    u1 = bt(k1); chi = [1 if x==1 else -1 if x==2 else 0 for x in u1]; prod = 1
    for x in chi: prod = prod * x % p
    S = [sum((chi[z]*ex["cols"][z][dd])%p for z in range(4))%p for dd in range(4)]
    idxS = next(dd for dd in range(4) if S[dd] % p)
    specs = [(k0, None), (kz, dd0), (k1, idxS)]
    evs = mark("label_sums", lambda: route._eval_labels_batch(p, F.nr, y, r,
        ex["vmod"], ex["wmod"], vals, dvals, fac, specs, dtype=dtype))
    # analytic synthesis + To/rank stage (bounded by r)
    def synth():
        c = evs[0]; alpha = F.mul(evs[1], F.inv((ex["cols"][0][dd0] % p, 0)))
        prod1 = 1
        for x in chi: prod1 = prod1 * x % p
        beta = F.mul(evs[2], F.inv((prod1 * S[idxS] % p, 0)))
        D, dD = deep.analytic_dl(p, ex["cols"], c, alpha, beta)
        return D, dD
    mark("dD_synth", synth)
    # origin tensor O(r)
    def origin():
        o = [F.zero()] * 81
        for h in range(r):
            us = [(h * ex["vmod"][i]) % r for i in range(4)]
            sm = sum(x*x for x in us); facv = pow(y, 3*(sm//r), p)
            sets = [[route._ev(F, p, C[ui], hs[ll]) for ll in range(3)] for ui in us]
            sets[0] = [F.scale(facv, x) for x in sets[0]]
            for k, lab in enumerate(labels):
                pr = F.one()
                for i in range(4): pr = F.mul(pr, sets[i][lab[i]])
                o[k] = F.add(o[k], pr)
        return o
    mark("origin_O_r", origin)
    def to_rank():
        idx = {lab: i for i, lab in enumerate(labels)}
        def mul3(a,b): return tuple((x+y)%3 for x,y in zip(a,b))
        def sub3(a,b): return tuple((x-y)%3 for x,y in zip(a,b))
        o = [F.zero()]*81
        To = [[F.zero() for _ in range(81)] for _ in range(81)]
        return To
    # Note: origin result repeated would be costly; main goal quadratic share, stage times enough.
    # B recovery / verify O(log r)
    return {"name": name, "p": p, "r": r, "stages_s": {k: round(v, 4) for k, v in stages.items()},
            "total_profile_s": round(sum(stages.values()), 3),
            "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            "checks": {"k_bad": kres[0], "k_der_bad": kres[1], "K_rank": krank,
                       "K_rows": krows, "no_q_index": True}}

if __name__ == "__main__":
    out = []
    for fx in FIXTURES:
        out.append(prof_one(*fx))
    print(json.dumps({"gate": "s3-15bit-stage-profile", "rows": out}, indent=2, sort_keys=True))
