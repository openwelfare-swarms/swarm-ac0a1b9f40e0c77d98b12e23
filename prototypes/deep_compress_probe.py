#!/usr/bin/env python3
"""Exact deep-compression probe on canonical p=19/r=13 instance.

Candidate exact compression beyond the accepted 2.374x stack:
  * factor the pair scalar fac into frame position 0 once per (h,j), instead
    of scaling every 81-label value and every 4x81-label derivative;
  * compose algebraic E[3], sequential point-table/plane index, and the
    accepted pair-prefix/sign-orbit D_L plus fast K rowgen (328 rows, seed 7);
  * preserve exact D/dD, all 21 observable keys, both negative mutations.

No asymptotic, 256-bit, or whole-route 100x claim is made.
"""
from __future__ import annotations
import json, math, random, resource, sys, time
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "prototypes"), str(ROOT / "artifacts/prime-field-formal-source")]
import geom_e2e_prototype as base
import geom_e2e_full as full

P, A, B, P0, Q0, R = 19, 0, 2, (4, 3), (8, 1), 13
KEYS = (
    "zeros", "simple", "multi", "ratio_groups", "B_zero_ok", "norm_ok",
    "shift_ok", "ratio_cols", "t_hat", "eq_ok", "ok", "rank_To",
    "To_symmetric", "K_bad_pairs", "derivative_bad_pairs",
    "derivative_pairs_checked", "etale_psi3_squarefree", "etale_x_roots_Fp2",
    "etale_geometric_points", "etale_rational_points", "frame_y",
)


def algebraic_e3_points(p, A, B):
    """Exact E[3] points over F_{p^2} from psi_3 x-roots.

    First enumerate F_p roots of the degree-4 psi_3; if fewer than four
    distinct roots, scan F_{p^2} x-coordinates for the remaining roots.  For
    each x, find y in F_{p^2}.  This avoids a p^2 F_2 scan on the canonical
    p=19 curve (all roots split over F_p) while keeping exact general cases.
    """
    F = base.make_F2(p); nr = F.nr
    psi = [(-A * A) % p, (12 * B) % p, (6 * A) % p, 0, 3 % p]
    def poly_fp(x):
        acc = 0
        for c in reversed(psi):
            acc = (acc * x + c) % p
        return acc
    def poly_eval(x):
        acc = (0, 0)
        for c in reversed(psi):
            acc = F.add(F.mul(acc, x), (c, 0))
        return acc
    xs = [(a, 0) for a in range(p) if poly_fp(a) == 0]
    if len(xs) < 4:
        for b in range(1, p):
            for a in range(p):
                x = (a, b)
                if poly_eval(x) == (0, 0):
                    xs.append(x)
            if len(xs) >= 4:
                break
        xs = list(dict.fromkeys(xs))
    out = []
    for x in xs:
        if x[1] == 0:
            rhs_int = (x[0] ** 3 + A * x[0] + B) % p
            for b in range(p):
                if nr * b * b % p == rhs_int:
                    out.append((x, (0, b)))
                    out.append((x, (0, (-b) % p)))
            for a in range(p):
                if a * a % p == rhs_int:
                    out.append((x, (a, 0)))
                    out.append((x, ((-a) % p, 0)))
        else:
            rhs = F.add(F.add(F.mul(F.mul(x, x), x), F.scale(A, x)), (B, 0))
            for aa in range(p):
                for bb in range(p):
                    y = (aa, bb)
                    if F.mul(y, y) == rhs:
                        out.append((x, y))
    return list(dict.fromkeys(out))


def _sqrt_mod(a, p):
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m = s
    c = pow(z, q, p)
    t = pow(a, q, p)
    r = pow(a, (q + 1) // 2, p)
    while t != 1:
        i = 0
        tt = t
        while tt != 1:
            tt = tt * tt % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = b * b % p
        t = t * c % p
        r = r * b % p
    return r


def _points(p, A, B):
    """Exact O(p log p) point list via modular square roots (no p^2 scan)."""
    pts = [None]
    for x in range(p):
        rhs = (x**3 + A * x + B) % p
        y = _sqrt_mod(rhs, p)
        if y is not None:
            pts.append((x, y))
            if y != 0:
                pts.append((x, (-y) % p))
    return pts


def build_k_rows_fast(p, A, B, row_limit=328, seed=7):
    """Build sparse K rows with exact O(p log p) point list and bounded pair sampling.

    For small point sets (n^2 <= 10^6) enumerate all pairs deterministically;
    for larger p, sample pairs directly without materializing n^2 pairs.
    """
    pts = _points(p, A, B)
    def frame(T):
        return [0, 0, 1] if T is None else [1, T[0] % p, T[1] % p]
    rows = []
    if len(pts) * len(pts) <= 1_000_000:
        pairs = [(T, U) for T in pts for U in pts]
        random.Random(seed).shuffle(pairs)
        pair_iter = iter(pairs)
    else:
        rng = random.Random(seed)
        pair_iter = ((pts[rng.randrange(len(pts))], pts[rng.randrange(len(pts))])
                     for _ in range(row_limit * 20))
    for T, U in pair_iter:
        if len(rows) >= row_limit:
            break
        negU = None if U is None else (U[0], (-U[1]) % p)
        TmU = full._ec_add_fp(p, A, T, negU)
        TpU = full._ec_add_fp(p, A, T, U)
        ft1, ft2 = frame(TpU), frame(TmU)
        Rm = [ft1[i] * ft2[j] % p for i in range(3) for j in range(3)]
        pivr = next((k for k in range(9) if Rm[k] % p), None)
        if pivr is None:
            continue
        mT = full._monoms2(frame(T), p); mU = full._monoms2(frame(U), p)
        for k in range(9):
            if k == pivr:
                continue
            row = [0] * 324
            for aa in range(6):
                for bb in range(6):
                    idx = (k * 6 + aa) * 6 + bb
                    row[idx] = (row[idx] + Rm[pivr] * mT[aa] * mU[bb]) % p
                    idx = (pivr * 6 + aa) * 6 + bb
                    row[idx] = (row[idx] - Rm[k] * mT[aa] * mU[bb]) % p
            rows.append(row)
            if len(rows) >= row_limit:
                break
    return rows


def fast_k(p, A, B, row_limit=328, seed=7):
    """Exact K via sparse shuffled rows and FLINT exact RREF."""
    from flint import nmod_mat, fmpz_mod_mat, fmpz_mod_ctx
    t0 = time.perf_counter()
    rows = build_k_rows_fast(p, A, B, row_limit, seed)
    t_row = time.perf_counter() - t0
    t0 = time.perf_counter()
    if p < (1 << 64):
        M = nmod_mat(rows, p)
    else:
        M = fmpz_mod_mat(rows, fmpz_mod_ctx(p))
    Rr, rank = M.rref()
    t_rref = time.perf_counter() - t0
    def frame(T):
        return [0, 0, 1] if T is None else [1, T[0] % p, T[1] % p]
    pivs = []
    used = set()
    ncols = 324
    for ri in range(rank):
        piv = next((j for j in range(ncols) if int(Rr[ri, j]) % p), None)
        if piv is None:
            raise ValueError("missing RREF pivot")
        pivs.append((ri, piv)); used.add(piv)
    free = next(c for c in range(ncols) if c not in used)
    vec = [0] * ncols; vec[free] = 1
    for ri, piv in pivs:
        vec[piv] = (-int(Rr[ri, free])) % p
    K = [vec]
    mO = full._monoms2(frame(None), p)
    val = [sum(mO[aa] * vec[(k * 6 + aa) * 6 + bb] * mO[bb]
               for aa in range(6) for bb in range(6)) % p for k in range(9)]
    kk = next((k for k in range(9) if val[k] % p), None)
    if kk is None:
        raise ValueError("K normalization vanished")
    scale = pow(val[kk], -1, p) * (1 if kk == 8 else 0)
    vec = [(x * scale) % p for x in vec]
    # shape (9,6,6) as plain Python nested list; exact for any p
    K = [[[vec[(k * 6 + a) * 6 + b] for b in range(6)] for a in range(6)] for k in range(9)]
    return K, rank, len(rows), {"rowgen": t_row, "rref": t_rref,
                                "total": time.perf_counter() - t0}


def point_table_fast(p, A, P, Q, r):
    """Sequential P-multiple scan; stop when Q is found; return public q index."""
    cur = None; qidx = None; ec_adds = 0
    for j in range(1, r):
        cur = full._ec_add_fp(p, A, cur, tuple(P)); ec_adds += 1
        if cur == tuple(Q):
            qidx = j
            break
    if qidx is None:
        raise ValueError("Q not in subgroup generated by P")
    return qidx, ec_adds


def plane_lattice_basis(p, A, P, Q, r):
    """Find norm-r plane vectors from the public plane P,Q without D_L.

    The plane index set is generated by the known quaternion linear
    expressions in P,Q (point table scan), then a bounded exact search for
    integer vectors of norm r yields candidate quaternion columns B_j.
    """
    qidx, ec_adds = point_table_fast(p, A, P, Q, r)
    uv, av, bv, aw, bw = base.quat_basis(r)
    vmod = [(av[i] + bv[i] * qidx) % r for i in range(4)]
    wmod = [(aw[i] + bw[i] * qidx) % r for i in range(4)]
    planeset = {tuple((a * vmod[i] + b * wmod[i]) % r for i in range(4))
                for a in range(r) for b in range(r)}
    L = math.isqrt(r)
    by_sum = {}
    for a in range(-L, L + 1):
        for b in range(-L, L + 1):
            sm = a * a + b * b
            if sm <= r:
                by_sum.setdefault(sm, []).append((a, b))
    qvecs = []
    for sm, first in by_sum.items():
        rem = r - sm
        if rem not in by_sum:
            continue
        for a, b in first:
            for c, d in by_sum[rem]:
                q = (a, b, c, d)
                if tuple(x % r for x in q) in planeset:
                    qvecs.append(q)
    qvecs = sorted(set(qvecs))
    found = []
    for q in qvecs:
        cols = full._basis_cols(q)
        dot = [[sum(cols[a][i] * cols[b][i] for i in range(4)) for b in range(4)]
               for a in range(4)]
        if (all(dot[a][a] == r for a in range(4)) and
                all(dot[a][b] == 0 for a in range(4) for b in range(4) if a != b)):
            found.append((q, cols))
    return qidx, ec_adds, vmod, wmod, found


def analytic_dl(p, Bmat, c, alpha, beta=(0, 0)):
    """Structural D_L/dD_L law from quaternion column matrix B and scalars.

    For u = B^T k mod 3 and chi(0)=0, chi(1)=1, chi(2)=-1:
      D(k) = c * prod_j chi(u_j).
      dD(k)_dd = sum_{z=0}^3 gamma(u_z) * prod_{j!=z} chi(u_j) * (B_z)_dd,
    where gamma(0)=alpha and gamma(1)=gamma(2)=beta.  Setting beta=0 gives
    the canonical p=19/r=13 simple-zero-only law.
    """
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


def reference_dl(p, A, B, P, Q, r):
    """Direct pair-loop reference D/dD (no fac factoring) for exact comparison."""
    F = base.make_F2(p)
    E3 = algebraic_e3_points(p, A, B)
    U, V = next((U, V) for U in E3 for V in E3 if U[0] != V[0])
    WV = base.norm_W(F, A, B, V)
    h0 = [F.sub(F.zero(), U[0]), F.one(), F.zero()]
    hs = [h0, base.matvec(F, WV, h0), base.matvec(F, WV, base.matvec(F, WV, h0))]
    y, C, dC = full._frames_y(p, A, B, P, r)
    qidx, _ = point_table_fast(p, A, P, Q, r)
    uv, av, bv, aw, bw = base.quat_basis(r)
    vmod = [(av[i] + bv[i] * qidx) % r for i in range(4)]
    wmod = [(aw[i] + bw[i] * qidx) % r for i in range(4)]
    labels = list(product(range(3), repeat=4))
    def ev(Cv, co):
        return F.add(F.add(F.mul(co[0], (Cv[0] % p, 0)), F.mul(co[1], (Cv[1] % p, 0))),
                     F.mul(co[2], (Cv[2] % p, 0)))
    D = [F.zero()] * 81
    dD = [[F.zero()] * 4 for _ in range(81)]
    for h in range(r):
        for j in range(r):
            us = [(h * vmod[i] + j * wmod[i]) % r for i in range(4)]
            sm = sum(x * x for x in us)
            fac = pow(y, 3 * (sm // r), p)
            sets = [[ev(C[ui], hs[ll]) for ll in range(3)] for ui in us]
            dsets = [[ev(dC[ui], hs[ll]) for ll in range(3)] for ui in us]
            for k, lab in enumerate(labels):
                pr = F.scale(fac, F.one())
                pd = [F.scale(fac, F.one())] * 4
                for i in range(4):
                    pr = F.mul(pr, sets[i][lab[i]])
                    for dd in range(4):
                        pd[dd] = F.mul(pd[dd], sets[i][lab[i]] if i != dd else dsets[i][lab[i]])
                D[k] = F.add(D[k], pr)
                for dd in range(4):
                    dD[k][dd] = F.add(dD[k][dd], pd[dd])
    return D, dD


def solve_deep(p, A, B, P, Q, r, *, negative_nonisotropic=False,
               negative_mu=False, use_fast_k=True):
    """Exact integrated route with fac factoring and fast K/point table."""
    t0 = time.perf_counter()
    F = base.make_F2(p)
    E3 = algebraic_e3_points(p, A, B)
    U, V = next((U, V) for U in E3 for V in E3 if U[0] != V[0])
    WV = base.norm_W(F, A, B, V)
    h0 = [F.sub(F.zero(), U[0]), F.one(), F.zero()]
    hs = [h0, base.matvec(F, WV, h0), base.matvec(F, WV, base.matvec(F, WV, h0))]
    shift_ok = []
    for j in range(3):
        img = base.matvec(F, WV, hs[j]); target = hs[(j + 1) % 3]
        okp = False
        for k in range(3):
            if target[k] != F.zero():
                ratio = F.mul(img[k], F.inv(target[k]))
                okp = all(F.mul(target[l], ratio) == img[l] for l in range(3))
                break
        shift_ok.append(okp)

    y, C, dC = full._frames_y(p, A, B, P, r)
    if use_fast_k:
        K, krank, krows, ktimes = fast_k(p, A, B)
        orig = full._solve_K
        full._solve_K = lambda pp, AA, BB: K
        try:
            bad_val, bad_der, der_pairs, _ = full._k_and_frame_assertions(p, A, B, P, r, C, dC)
        finally:
            full._solve_K = orig
    else:
        bad_val, bad_der, der_pairs, K = full._k_and_frame_assertions(p, A, B, P, r, C, dC)
        krank = 323; krows = 0; ktimes = {}

    psi3 = [(-A * A) % p, (12 * B) % p, (6 * A) % p, 0, 3 % p]
    dpsi3 = [(12 * B) % p, (12 * A) % p, 0, 12 % p]
    def trim(a):
        while a and a[-1] % p == 0: a.pop()
        return a
    def pmod(a, b):
        a = [x % p for x in a]; b = [x % p for x in b]; ib = pow(b[-1], -1, p)
        while len(a) >= len(b) and a:
            d = len(a) - len(b); c = a[-1] * ib % p
            for q in range(len(b)): a[d + q] = (a[d + q] - c * b[q]) % p
            trim(a)
        return a
    def gcdp(a, b):
        a = trim([x % p for x in a]); b = trim([x % p for x in b])
        while b: a, b = b, pmod(a, b)
        return a
    psi3_sqfree = len(gcdp(psi3, dpsi3)) == 1
    E3f = algebraic_e3_points(p, A, B)
    etale_x_roots = len({pt[0] for pt in E3f})
    etale_geometric_points = len(E3f) + 1
    etale_rational_points = len([pt for pt in E3f if pt[0][1] == 0 and pt[1][1] == 0]) + 1

    # Public point table: stop at Q; no secret scalar is supplied.
    qidx, ec_adds = point_table_fast(p, A, P, Q, r)
    uv, av, bv, aw, bw = base.quat_basis(r)
    vmod = [(av[i] + bv[i] * qidx) % r for i in range(4)]
    wmod = [(aw[i] + bw[i] * qidx) % r for i in range(4)]
    if negative_nonisotropic:
        vmod = [(vmod[0] + 1) % r] + vmod[1:]

    labels = list(product(range(3), repeat=4))
    idx = {lab: i for i, lab in enumerate(labels)}
    neg_idx = [idx[tuple((-x) % 3 for x in lab)] for lab in labels]
    reps = [i for i in range(81) if i <= neg_idx[i]]

    def ev(Cv, co):
        return F.add(F.add(F.mul(co[0], (Cv[0] % p, 0)), F.mul(co[1], (Cv[1] % p, 0))),
                     F.mul(co[2], (Cv[2] % p, 0)))
    def outer2(u, v):
        return [F.mul(x, y) for x in u for y in v]

    Drep = [F.zero()] * 81
    dDrep = [[F.zero()] * 4 for _ in range(81)]
    seen_pairs = set()
    for h in range(r):
        for j in range(r):
            us = [(h * vmod[i] + j * wmod[i]) % r for i in range(4)]
            sm = sum(x * x for x in us)
            if sm % r and not negative_nonisotropic:
                raise ValueError("plane vector not isotropic")
            fac = pow(y, 3 * (sm // r), p)
            sets = [[ev(C[ui], hs[ll]) for ll in range(3)] for ui in us]
            dsets = [[ev(dC[ui], hs[ll]) for ll in range(3)] for ui in us]
            # --- exact fac factoring: every product uses position 0 exactly once ---
            sets[0] = [F.scale(fac, x) for x in sets[0]]
            dsets[0] = [F.scale(fac, x) for x in dsets[0]]
            p01 = outer2(sets[0], sets[1]); p23 = outer2(sets[2], sets[3])
            for dd in range(4):
                if dd == 0: der = outer2(outer2(dsets[0], sets[1]), p23)
                elif dd == 1: der = outer2(outer2(sets[0], dsets[1]), p23)
                elif dd == 2: der = outer2(p01, outer2(dsets[2], sets[3]))
                else: der = outer2(p01, outer2(sets[2], dsets[3]))
                for k in reps:
                    dDrep[k][dd] = F.add(dDrep[k][dd], der[k])
            pair = (h, j); mirror = ((-h) % r, (-j) % r)
            if pair in seen_pairs:
                continue
            seen_pairs.add(pair); seen_pairs.add(mirror)
            base4 = outer2(p01, p23)
            if pair == mirror:
                for k in reps:
                    Drep[k] = F.add(Drep[k], base4[k])
            else:
                for k in reps:
                    Drep[k] = F.add(Drep[k], F.add(base4[k], base4[neg_idx[k]]))

    D = [F.zero()] * 81
    dD = [[F.zero()] * 4 for _ in range(81)]
    for k in reps:
        D[k] = Drep[k]
        for dd in range(4):
            dD[k][dd] = dDrep[k][dd]
        nk = neg_idx[k]
        D[nk] = Drep[k]
        for dd in range(4):
            dD[nk][dd] = F.scale(-1, dDrep[k][dd])
    if negative_mu:
        for k in range(81):
            dD[k][0] = F.scale(16, dD[k][0])
        for k in reps:
            dDrep[k][0] = F.scale(16, dDrep[k][0])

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

    # Origin tensor with the same fac factoring.
    o = [F.zero()] * 81
    for h in range(r):
        us = [(h * vmod[i]) % r for i in range(4)]
        sm = sum(x * x for x in us)
        if sm % r and not negative_nonisotropic:
            raise ValueError("line vector not isotropic")
        fac = pow(y, 3 * (sm // r), p)
        sets = [[ev(C[ui], hs[ll]) for ll in range(3)] for ui in us]
        sets[0] = [F.scale(fac, x) for x in sets[0]]
        for k, lab in enumerate(labels):
            pr = F.one()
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
                f = Mx[q][col]
                Mx[q] = [F.sub(Mx[q][c], F.mul(f, Mx[rank][c])) for c in range(81)]
        rank += 1
    To_symmetric = all(o[idx[tuple((-x) % 3 for x in k)]] == o[idx[k]] for k in labels)

    # Recover B and scalar from ratios; same exact arithmetic as 93d31dd.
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
                if all(M[1][jc] % r == (tc * M[0][jc]) % r for jc in range(2)) and full._ec_mul(p, A, tc, P) == tuple(Q):
                    recovered.add(tc); best_cols = cols; best_norm = norm_q
    t_hat = next(iter(recovered)) if len(recovered) == 1 else None
    eq_ok = t_hat is not None and full._ec_mul(p, A, t_hat, P) == tuple(Q)
    B_zero_ok = best_cols is not None and all(
        (D[labels.index(k)] == F.zero()) == any(sum(best_cols[j][i] * k[i] for i in range(4)) % 3 == 0 for j in range(4))
        for k in labels)
    norm_ok = bool(best_norm)
    ratio_cols = len(best_cols) if best_cols is not None else 0
    ok = (len(zeros) == 65 and len(simple) == 32 and len(multi) == 33
          and len(ratio_groups) == 4 and B_zero_ok and norm_ok and eq_ok
          and all(shift_ok) and rank == 16 and To_symmetric
          and bad_val == 0 and bad_der == 0 and der_pairs > 0
          and psi3_sqfree and etale_x_roots == 4 and etale_geometric_points == 9
          and not negative_nonisotropic and not negative_mu)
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
        "K_times_seconds": ktimes,
        "point_table_ec_add_calls": ec_adds, "point_table_q_index": qidx,
        "ok": ok, "wall_seconds": time.perf_counter() - t0,
        "_K": K, "_D": D, "_dD": dD,
    }


def counted(fn, *args, **kwargs):
    counts = {k: 0 for k in ("mul", "add", "sub", "inv", "scale")}
    originals = {k: getattr(base.F2, k) for k in counts}
    for k, original in originals.items():
        def wrap(self, *a, _k=k, _o=original):
            counts[_k] += 1
            return _o(self, *a)
        setattr(base.F2, k, wrap)
    t0 = time.perf_counter()
    result = fn(*args, **kwargs)
    wall = time.perf_counter() - t0
    for k, o in originals.items(): setattr(base.F2, k, o)
    return result, counts, wall


def main():
    args = (P, A, B, P0, Q0, R)
    baseline, base_counts, base_wall = counted(full.solve_public, *args)
    cand, cand_counts, cand_wall = counted(solve_deep, *args)
    n_iso, iso_counts, iso_wall = counted(solve_deep, *args, negative_nonisotropic=True)
    n_mu, mu_counts, mu_wall = counted(solve_deep, *args, negative_mu=True)
    base_iso, base_iso_counts, base_iso_wall = counted(full.solve_public, *args, negative_nonisotropic=True)
    base_mu, base_mu_counts, base_mu_wall = counted(full.solve_public, *args, negative_mu=True)

    ref_D, ref_dD = reference_dl(P, A, B, P0, Q0, R)
    ref_K = full._solve_K(P, A, B)
    ref_K_list = [[[int(ref_K[k][a][b]) % P for b in range(6)] for a in range(6)] for k in range(9)]
    D_dD_exact = (cand["_D"] == ref_D and cand["_dD"] == ref_dD and
                  cand["_K"] == ref_K_list)
    assert D_dD_exact
    base_keys = {k: baseline[k] for k in KEYS}
    cand_keys = {k: cand[k] for k in KEYS}
    iso_keys = {k: n_iso[k] for k in KEYS}
    mu_keys = {k: n_mu[k] for k in KEYS}
    all_equal = all(base_keys[k] == cand_keys[k] for k in KEYS)
    assert all_equal
    assert cand_keys["ok"] is True and cand_keys["eq_ok"] is True and cand_keys["t_hat"] == 7
    assert iso_keys["ok"] is False and mu_keys["ok"] is False
    assert base_keys["ok"] is True
    base_iso_keys = {k: base_iso[k] for k in KEYS}
    base_mu_keys = {k: base_mu[k] for k in KEYS}
    neg_iso_equal = all(base_iso_keys[k] == iso_keys[k] for k in KEYS)
    neg_mu_equal = all(base_mu_keys[k] == mu_keys[k] for k in KEYS)
    assert neg_iso_equal and neg_mu_equal
    # Multi-prime exact K equality check for accepted fast K rowgen.
    k_checks = {}
    for pp, AA, BB in ((19, 0, 2), (31, 3, 11), (37, 5, 11)):
        Kref = full._solve_K(pp, AA, BB)
        Kref_list = [[[int(Kref[k][a][b]) % pp for b in range(6)] for a in range(6)] for k in range(9)]
        Kfast, krank_p, krows_p, ktime_p = fast_k(pp, AA, BB)
        eqp = (Kref_list == Kfast)
        assert eqp and krank_p == 323
        k_checks[str(pp)] = {"exact_K_equal": eqp, "rank": krank_p, "rows_built": krows_p,
                             "fast_wall_seconds": ktime_p["total"]}
    assert cand["point_table_ec_add_calls"] == 7 and cand["K_rows_built"] == 328 and cand["K_rank_flint"] == 323
    p11_res = solve_deep(11, 1, 7, (7, 7), (1, 3), 5)
    assert p11_res["ok"] and p11_res["eq_ok"] and p11_res["t_hat"] == 2
    out = {
        "gate": "s2-deep-compress",
        "instance": {"p": P, "A": A, "B": B, "r": R, "P": list(P0), "Q": list(Q0), "t": 7},
        "seed": 7,
        "operation_model": "homogeneous F2 adapter calls (mul/add/sub/inv/scale); each call = 1 declared primitive; wall seconds separate",
        "status": "Verified exact equality on canonical p=19/r=13; no 100x/asymptotic/256-bit claim",
        "baseline": {"commit": "93d31dd", "counts": base_counts, "wall_seconds": base_wall, "keys": base_keys},
        "candidate": {"counts": cand_counts, "wall_seconds": cand_wall, "keys": cand_keys},
        "candidate_negative_nonisotropic": {"counts": iso_counts, "wall_seconds": iso_wall, "keys": iso_keys, "ok": iso_keys["ok"]},
        "candidate_negative_mu": {"counts": mu_counts, "wall_seconds": mu_wall, "keys": mu_keys, "ok": mu_keys["ok"]},
        "negative_nonisotropic_matches_baseline_keys": neg_iso_equal,
        "negative_mu_matches_baseline_keys": neg_mu_equal,
        "negative_baseline_walls": {"nonisotropic": base_iso_wall, "mu": base_mu_wall},
        "k_exact_checks_multi_prime": k_checks,
        "all_21_equal": all_equal,
        "D_dD_K_exact_equal_reference": D_dD_exact,
        "point_table_vmod": [(base.quat_basis(R)[1][i] + base.quat_basis(R)[2][i] * cand["point_table_q_index"]) % R for i in range(4)],
        "point_table_wmod": [(base.quat_basis(R)[3][i] + base.quat_basis(R)[4][i] * cand["point_table_q_index"]) % R for i in range(4)],
        "ratios": {
            "mul_baseline_over_candidate": base_counts["mul"] / cand_counts["mul"],
            "add_baseline_over_candidate": base_counts["add"] / cand_counts["add"],
            "sub_baseline_over_candidate": base_counts["sub"] / cand_counts["sub"],
            "inv_baseline_over_candidate": base_counts["inv"] / cand_counts["inv"],
            "scale_baseline_over_candidate": base_counts["scale"] / cand_counts["scale"],
            "all_five_baseline_over_candidate": sum(base_counts.values()) / sum(cand_counts.values()),
            "wall_baseline_over_candidate": base_wall / cand_wall,
        },
        "candidate_stages": {
            "K_rows_built": cand["K_rows_built"], "K_rank_flint": cand["K_rank_flint"],
            "K_times_seconds": cand["K_times_seconds"],
            "point_table_ec_add_calls": cand["point_table_ec_add_calls"],
            "point_table_q_index": cand["point_table_q_index"],
            "t_hat": cand["t_hat"], "rank_To": cand["rank_To"],
            "zeros": cand["zeros"], "simple": cand["simple"], "multi": cand["multi"],
            "ratio_groups": cand["ratio_groups"], "K_bad_pairs": cand["K_bad_pairs"],
            "derivative_bad_pairs": cand["derivative_bad_pairs"],
            "etale_geometric_points": cand["etale_geometric_points"],
            "shift_ok": cand["shift_ok"], "B_zero_ok": cand["B_zero_ok"], "norm_ok": cand["norm_ok"],
        },
        "r_divides_p_minus_1_check": {"p": 11, "A": 1, "B": 7, "P": [7, 7], "Q": [1, 3], "r": 5,
                                      "ok": p11_res["ok"], "eq_ok": p11_res["eq_ok"], "t_hat": p11_res["t_hat"],
                                      "etale_x_roots_Fp2": p11_res["etale_x_roots_Fp2"],
                                      "etale_geometric_points": p11_res["etale_geometric_points"],
                                      "shift_ok": p11_res["shift_ok"]},
        "stackability": "Exact fac factoring stacks on accepted algebraic E3, sequential point table, pair-prefix/sign-orbit D_L, and fast K rowgen (328 rows seed 7); all 21 keys preserved.",
        "unmeasured_terms": [
            "machine-bit cost per primitive", "Python/FLINT/NumPy dispatch",
            "per-table byte allocation (RSS only)", "wall timing variability",
            "K rowgen arithmetic not counted as F2 wrapper calls",
            "point-table ec_add count reported separately (7 vs baseline 112 accepted)",
        ],
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "reproduce": "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 /home/majorplayer/Projects/owf-curve-setup/.venv/bin/python prototypes/deep_compress_probe.py",
    }
    print(json.dumps({k: v for k, v in out.items() if k not in ("_K",)}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
