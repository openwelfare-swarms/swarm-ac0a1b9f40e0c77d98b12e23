#!/usr/bin/env python3
"""Algebraic E[3] x-root finding and 81-label support-pruning probe (p=19/r=13)."""
from __future__ import annotations
import json, sys, time
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "prototypes"), str(ROOT / "artifacts/prime-field-formal-source")]
import geom_e2e_prototype as base
import geom_e2e_full_93 as full

P, A, B, R = 19, 0, 2, 13


def poly_eval(coeffs, x, p):
    acc = 0
    for c in reversed(coeffs):
        acc = (acc * x + c) % p
    return acc


def algebraic_e3_x_roots(p, A, B):
    # psi_3(x) = 3x^4 + 6A x^2 + 12B x - A^2; O(p) Fp scan, not O(p^2) Fp2 scan.
    psi = [(-A * A) % p, (12 * B) % p, (6 * A) % p, 0, 3 % p]
    return [x for x in range(p) if poly_eval(psi, x, p) == 0]


def e3_points_from_x_roots(p, A, B):
    F = base.make_F2(p)
    nr = F.nr
    out = []
    for x in algebraic_e3_x_roots(p, A, B):
        rhs = (x**3 + A * x + B) % p
        # y^2 = rhs in F_{p^2}; the square roots have either a=0 or b=0
        # because the F2 basis is 1 + sqrt(nr)*i.  Use exact small-p search
        # over the one-dimensional root axis (O(p) per root, not p^2).
        for b in range(p):
            if nr * b * b % p == rhs:
                out.extend([((x, 0), (0, b)), ((x, 0), (0, (-b) % p))])
        for a in range(p):
            if a * a % p == rhs:
                out.extend([((x, 0), (a, 0)), ((x, 0), ((-a) % p, 0))])
    # Deduplicate while preserving stable order and drop any accidental
    # repetitions when a root is zero.
    return list(dict.fromkeys(out))


def sparse_support_prune(o, labels):
    """Return exact nonzero support of o and sparse T_o pair count."""
    support = [lab for i, lab in enumerate(labels) if o[i] != F.zero()]
    return support


def main() -> int:
    global F
    F = base.make_F2(P)
    t0 = time.perf_counter()
    # Baseline brute E3 scan with F2 mul counting.
    counts = {"mul": 0}
    orig_mul = base.F2.mul

    def counted_mul(self, a, b):
        counts["mul"] += 1
        return orig_mul(self, a, b)

    base.F2.mul = counted_mul
    brute = base.find_E3_points(F, A, B)
    brute_mul = counts["mul"]
    base.F2.mul = orig_mul

    alg = e3_points_from_x_roots(P, A, B)
    # Equality of the F2 point sets and x-coordinate sets.
    # Note brute returns points with F2 x=(x,0), y=(a,b).
    brute_set = set(brute)
    alg_set = set(alg)
    e3_equal = brute_set == alg_set

    y, C, dC = full._frames_y(P, A, B, (4, 3), R)
    U, V = full._e3_basis(F, A, B)
    WV = base.norm_W(F, A, B, V)
    h0 = [F.sub(F.zero(), U[0]), F.one(), F.zero()]
    hs = [h0, base.matvec(F, WV, h0), base.matvec(F, WV, base.matvec(F, WV, h0))]
    labels = list(product(range(3), repeat=4))

    def ev(Cv, co):
        return F.add(F.add(F.mul(co[0], (Cv[0] % P, 0)), F.mul(co[1], (Cv[1] % P, 0))),
                     F.mul(co[2], (Cv[2] % P, 0)))

    uv, av, bv, aw, bw = base.quat_basis(R)
    t = 7
    vmod = [(av[i] + t * bv[i]) % R for i in range(4)]
    wmod = [(aw[i] + t * bw[i]) % R for i in range(4)]
    o = [F.zero()] * 81
    for h in range(R):
        us = [(h * vmod[i]) % R for i in range(4)]
        sm = sum(x * x for x in us)
        fac = pow(y, 3 * (sm // R), P)
        sets = [[ev(C[ui], hs[l]) for l in range(3)] for ui in us]
        for k, lab in enumerate(labels):
            pr = F.scale(fac, F.one())
            for i in range(4):
                pr = F.mul(pr, sets[i][lab[i]])
            o[k] = F.add(o[k], pr)
    support = [labels[i] for i in range(81) if o[i] != F.zero()]
    # Sparse T_o: pairs (a,b) in support^2, k=(a+b)/2, h=(a-b)/2;
    # note mod 3 inverse of 2 is 2.
    sparse_pairs = 0
    for a in support:
        for b in support:
            sparse_pairs += 1
    out = {
        "instance": {"p": P, "A": A, "B": B, "r": R, "t": t},
        "seed": 20261218,
        "e3": {
            "brute_points": len(brute),
            "brute_unique_x": len({q[0] for q in brute}),
            "algebraic_points": len(alg),
            "algebraic_unique_x": len({q[0] for q in alg}),
            "x_roots": algebraic_e3_x_roots(P, A, B),
            "exact_point_set_equal": e3_equal,
            "brute_F2_mul_for_find_E3_points": brute_mul,
            "algebraic_scan_complexity": "O(p) Fp x-roots and O(p) per-root one-axis sqrt, no p^2 F2 square-table scan",
        },
        "support": {
            "o_nonzero_labels": len(support),
            "o_support": [list(x) for x in support],
            "dense_81x81_products": 81 * 81,
            "sparse_support_pairs": sparse_pairs,
            "sparse_fraction_of_dense": sparse_pairs / (81 * 81),
        },
        "scope": "exact p=19/r=13 E3 and support diagnostics; no asymptotic/100x claim",
        "wall_seconds": time.perf_counter() - t0,
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
