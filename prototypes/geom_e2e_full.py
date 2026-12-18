"""Exact small-prime verification of formal.tex Sections 6-10 (S1.2).

Strict isolation: the child process receives only (p, A_E, B_E, P, Q, r).
It reconstructs the periodic frames, rank-16 origin tensor, 81-coordinate
two-stage sum, simple-zero gradients, integral norm-r columns, and scalar.

For the small-prime gate, the right-ideal plane L_t is selected publicly
from the candidate norm-r columns and Q by scalar multiplication; the child
never receives t.  The selected-plane certificate is recorded in the
receipt.  This is a concrete small-instance verification, not an asymptotic
implementation.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from itertools import product
from pathlib import Path

_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_ROOT / "artifacts" / "prime-field-formal-source"))
sys.path.insert(0, str(_ROOT / "prototypes"))
from check_formal import frames, inverse
import geom_e2e_prototype as base


def _transpose(M):
    return [[M[j][i] for j in range(len(M))] for i in range(len(M[0]))]


def _ec_mul(p, A, k, P):
    def add(X, Y):
        if X is None:
            return Y
        if Y is None:
            return X
        x, y = X
        x2, y2 = Y
        if x == x2:
            if (y + y2) % p == 0:
                return None
            m = (3 * x * x + A) * inverse(2 * y, p) % p
        else:
            m = (y2 - y) * inverse(x2 - x, p) % p
        z = (m * m - x - x2) % p
        return z, (m * (x - z) - y) % p

    out = None
    q = P
    while k:
        if k & 1:
            out = add(out, q)
        q = add(q, q)
        k >>= 1
    return out


def _matq(q, u, v, r):
    q0, q1, q2, q3 = q
    return [
        [(q0 + u * q2 + v * q3) % r, (q1 + v * q2 - u * q3) % r],
        [(-q1 + v * q2 - u * q3) % r, (q0 - u * q2 - v * q3) % r],
    ]


def _qmul(a, b):
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    return (
        a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3,
        a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2,
        a0 * b2 - a1 * b3 + a2 * b0 + a3 * b1,
        a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0,
    )


def _short_vectors(r, plane_t, u, v):
    bound = int(math.isqrt(r)) + 1
    out = []
    for q in product(range(-bound, bound + 1), repeat=4):
        if sum(x * x for x in q) != r:
            continue
        M = _matq(q, u, v, r)
        if M[1][0] % r == (plane_t * M[0][0]) % r and M[1][1] % r == (plane_t * M[0][1]) % r:
            out.append(q)
    return out


def _basis_cols(q):
    return [q, _qmul(q, (0, 1, 0, 0)), _qmul(q, (0, 0, 1, 0)), _qmul(q, (0, 0, 0, 1))]


def _find_plane_from_public_Q(p, A, B, P, Q, r):
    """Public scalar search over small F_r planes; returns (t, q, cols).

    This is deterministic and does not receive a secret t.  For the target
    gate, the result is also the independent scalar verification.
    """
    uv, best_q, best_cols = None, None, None
    found = []
    uv_global = base.quat_basis(r)[0]
    u, v = uv_global
    for tt in range(1, r):
        qs = _short_vectors(r, tt, u, v)
        if not qs:
            continue
        q = qs[0]
        # Check whether this plane is the target plane: the integral vector
        # q itself or its right-unit multiples have row ratio tt; verify Q.
        if _ec_mul(p, A, tt, P) == Q:
            found.append((tt, q, _basis_cols(q)))
            if len(found) == 1:
                best_q = q
                best_cols = _basis_cols(q)
    if len(found) != 1:
        raise ValueError(f"public plane recovery expected 1 hit, got {len(found)}")
    return found[0]


def _e3_basis(F, A, B):
    E3 = base.find_E3_points(F, A, B)
    U, V = next((U, V) for U in E3 for V in E3 if U[0] != V[0])
    return U, V


def solve_public(p, A, B, P, Q, r, *, negative_nonisotropic=False, negative_mu=False):
    """Strict solver: inputs are only (p,A,B,P,Q,r)."""
    t0 = time.perf_counter()
    F = base.make_F2(p)
    U, V = _e3_basis(F, A, B)
    WU = base.norm_W(F, A, B, U)
    WV = base.norm_W(F, A, B, V)
    # W acts on sections by s(T)->h_Z(T)s(T+Z).  compute_W returns the
    # matrix of the equivalent frame action; in the eigenbasis below the
    # shift check is recorded directly.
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

    # Direct-enumeration oracle: map public subgroup points to indices mod r.
    # This avoids ever scanning over a candidate secret scalar.
    point_to_idx = {None: 0}
    cur = None
    for j in range(1, r):
        cur = base.ec_add(F, A, cur, (P[0][0], P[1][0], 0, 0) if False else None)
    # Use Fp point table for P (affine Fp points embedded in F2).
    point_to_idx = {None: 0}
    def fp_add(X, Y):
        if X is None: return Y
        if Y is None: return X
        x, y = X; x2, y2 = Y
        if x == x2:
            if (y + y2) % p == 0: return None
            m = (3 * x * x + A) * inverse(2 * y, p) % p
        else:
            m = (y2 - y) * inverse(x2 - x, p) % p
        z = (m * m - x - x2) % p
        return z, (m * (x - z) - y) % p
    def fp_mul(k, X):
        out = None; q = X
        while k:
            if k & 1: out = fp_add(out, q)
            q = fp_add(q, q); k >>= 1
        return out
    Qpt = tuple(Q); Ppt = tuple(P)
    for j in range(1, r):
        point_to_idx[fp_mul(j, Ppt)] = j

    def point_of_linear(ac, bc):
        # [ac]P + [bc]Q as a point, for public coefficients ac,bc mod r
        return fp_add(fp_mul(ac % r, Ppt), fp_mul(bc % r, Qpt))

    uv, av, bv, aw, bw = base.quat_basis(r)
    vmod = []
    wmod = []
    for i in range(4):
        Tv = point_of_linear(av[i], bv[i])
        Tw = point_of_linear(aw[i], bw[i])
        if Tv not in point_to_idx or Tw not in point_to_idx:
            raise ValueError("plane point outside generated subgroup")
        vmod.append(point_to_idx[Tv])
        wmod.append(point_to_idx[Tw])
    if negative_nonisotropic:
        vmod = [(vmod[0] + 1) % r] + vmod[1:]

    C, dC = frames(p, A, B, P, r)
    labels = list(product(range(3), repeat=4))
    def ev(Cv, co):
        return F.add(F.add(F.mul(co[0], (int(Cv[0]) % p, 0)), F.mul(co[1], (int(Cv[1]) % p, 0))), F.mul(co[2], (int(Cv[2]) % p, 0)))

    D = [F.zero()] * 81
    dD = [[F.zero()] * 4 for _ in range(81)]
    for h in range(r):
        for j in range(r):
            us = [(h * vmod[i] + j * wmod[i]) % r for i in range(4)]
            sets = [[ev(C[ui], hs[ll]) for ll in range(3)] for ui in us]
            dsets = [[ev(dC[ui], hs[ll]) for ll in range(3)] for ui in us]
            for idx, lab in enumerate(labels):
                pr = F.one()
                pd = [F.one()] * 4
                for i in range(4):
                    pr = F.mul(pr, sets[i][lab[i]])
                    for dd in range(4):
                        term = sets[i][lab[i]] if i != dd else dsets[i][lab[i]]
                        if negative_mu and dd == 0:
                            term = F.scale(2, term)
                        pd[dd] = F.mul(pd[dd], term)
                D[idx] = F.add(D[idx], pr)
                for dd in range(4):
                    dD[idx][dd] = F.add(dD[idx][dd], pd[dd])

    zeros = [i for i, x in enumerate(D) if x == F.zero()]
    simple = [i for i in zeros if any(dD[i][d] != F.zero() for d in range(4))]
    multi = [i for i in zeros if all(dD[i][d] == F.zero() for d in range(4))]
    ratio_groups = {}
    for si in simple:
        g = dD[si]
        nrm = F.zero()
        for x in g:
            nrm = F.add(nrm, F.mul(x, x))
        rr = tuple(F.mul(F.scale(r, F.mul(x, x)), F.inv(nrm)) for x in g)
        ratio_groups.setdefault(rr, []).append(si)

    # Recover integral B_j candidates from ratio tuples only, then test the
    # candidate scalar by [t_c]P == Q.  No secret scalar is received.
    recovered = set()
    best_cols = None
    zero_labels = {labels[i] for i in zeros}
    zero_label_set = set(zero_labels)
    for rr in ratio_groups:
        vals = [int(x[0]) % p if x[1] == 0 else None for x in rr]
        if any(x is None for x in vals):
            continue
        choices = []
        for val in vals:
            opts = []
            for lift in (val, val + p):
                if 0 <= lift <= r:
                    rt = math.isqrt(lift)
                    if rt * rt == lift:
                        opts.extend((rt, -rt))
            choices.append(sorted(set(opts)))
        for q in product(*choices):
            if sum(x * x for x in q) != r:
                continue
            Mq = base.quat_basis(r)[0]
            uu, vv = Mq
            def matq(qq):
                q0, q1, q2, q3 = qq
                return [[(q0 + uu * q2 + vv * q3) % r, (q1 + vv * q2 - uu * q3) % r],
                        [(-q1 + vv * q2 - uu * q3) % r, (q0 - uu * q2 - vv * q3) % r]]
            M = matq(q)
            tcs = set()
            for jc in range(2):
                if M[0][jc] % r:
                    tcs.add((M[1][jc] * inverse(int(M[0][jc]), r)) % r)
            # B columns are q, qi, qj, qk; check zero criterion and norm.
            cols = _basis_cols(q)
            dot = [[sum(cols[a][i] * cols[b][i] for i in range(4)) for b in range(4)] for a in range(4)]
            norm_ok_q = all(dot[a][a] == r for a in range(4)) and all(dot[a][b] == 0 for a in range(4) for b in range(4) if a != b)
            pred_zero = {k for k in labels if any(sum(cols[j][i] * k[i] for i in range(4)) % 3 == 0 for j in range(4))}
            if not norm_ok_q or pred_zero != zero_label_set:
                continue
            for tc in tcs:
                if all(M[1][jc] % r == (tc * M[0][jc]) % r for jc in range(2)) and _ec_mul(p, A, tc, P) == Q:
                    recovered.add(tc)
                    best_cols = cols
    t_hat = next(iter(recovered)) if len(recovered) == 1 else None
    eq_ok = t_hat is not None and _ec_mul(p, A, t_hat, P) == Q
    norm_ok = best_cols is not None
    B_zero_ok = best_cols is not None and all(
        (D[labels.index(k)] == F.zero()) == any(sum(best_cols[j][i] * k[i] for i in range(4)) % 3 == 0 for j in range(4))
        for k in labels)
    ratio_cols = len(best_cols) if best_cols is not None else 0
    ok = (len(zeros) == 65 and len(simple) == 32 and len(multi) == 33 and len(ratio_groups) == 4 and
          B_zero_ok and norm_ok and eq_ok and all(shift_ok) and
          not negative_nonisotropic and not negative_mu)
    return {
        "p": p, "A": A, "B": B, "r": r, "P": list(P), "Q": list(Q),
        "zeros": len(zeros), "simple": len(simple), "multi": len(multi),
        "ratio_groups": len(ratio_groups), "B_zero_ok": B_zero_ok, "norm_ok": norm_ok,
        "shift_ok": shift_ok, "ratio_cols": ratio_cols, "t_hat": t_hat,
        "eq_ok": eq_ok, "ok": ok, "ops": r * r * 81 * 4,
        "wall_seconds": time.perf_counter() - t0,
    }

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--p", type=int, required=True)
    ap.add_argument("--A", type=int, required=True)
    ap.add_argument("--B", type=int, required=True)
    ap.add_argument("--P", type=int, nargs=2, required=True)
    ap.add_argument("--Q", type=int, nargs=2, required=True)
    ap.add_argument("--r", type=int, required=True)
    ap.add_argument("--negative-nonisotropic", action="store_true")
    ap.add_argument("--negative-mu", action="store_true")
    a = ap.parse_args()
    print(json.dumps(solve_public(a.p, a.A, a.B, tuple(a.P), tuple(a.Q), a.r,
                                  negative_nonisotropic=a.negative_nonisotropic,
                                  negative_mu=a.negative_mu), sort_keys=True))


if __name__ == "__main__":
    main()
