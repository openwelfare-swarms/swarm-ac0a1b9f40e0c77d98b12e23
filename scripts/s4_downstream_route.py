#!/usr/bin/env python3
"""Optimized downstream route for the ebdde44/4db063b route seam.

The upstream route is kept exact; this module changes only downstream
implementation choices:

* K RREF normalization scans pivot columns once instead of rescanning 324
  columns for every one of the 323 rows;
* K value/derivative coherence is evaluated as factored matrix products and a
  vectorized Fp2 derivative check (same pair counts and exact results);
* the 4D plane lattice basis is built directly from a nonzero plane minor,
  avoiding SymPy HNF; the exact LLL + Fincke-Pohst norm-r search is unchanged;
* the origin/To/rank stage reuses the already-computed O(r) frame/value tables
  and vectorizes the 81x81 Fp2 rank computation.

The public boundary and all 21 observable outputs are unchanged.
"""
from __future__ import annotations

import sys
import time
from itertools import product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [
    str(ROOT / "prototypes"),
    str(ROOT / "artifacts" / "prime-field-formal-source"),
    str(ROOT / "scripts"),
]

import deep_compress_probe as deep
import geom_e2e_full as full
import geom_e2e_prototype as base
import s3_b_full_route as route
import s3_scalable_b as sb
import s4_k4_stream_noquadratic as stream


def fast_k_opt(p, A, B, row_limit=328, seed=7):
    """Exact fast_k with a single-pass RREF pivot scan."""
    from flint import nmod_mat, fmpz_mod_mat, fmpz_mod_ctx

    t0 = time.perf_counter()
    rows = deep.build_k_rows_fast(p, A, B, row_limit, seed)
    t_row = time.perf_counter() - t0
    t0 = time.perf_counter()
    M = nmod_mat(rows, p) if p < (1 << 64) else fmpz_mod_mat(rows, fmpz_mod_ctx(p))
    Rr, rank = M.rref()
    t_rref = time.perf_counter() - t0
    t0 = time.perf_counter()
    pivs = []
    used = set()
    start = 0
    ncols = 324
    for ri in range(rank):
        piv = next((j for j in range(start, ncols) if int(Rr[ri, j]) % p), None)
        if piv is None:
            raise ValueError("missing RREF pivot")
        pivs.append((ri, piv))
        used.add(piv)
        start = piv + 1
    free = next((c for c in range(ncols) if c not in used), None)
    if free is None:
        raise ValueError("K nullspace vanished")
    vec = [0] * ncols
    vec[free] = 1
    for ri, piv in pivs:
        vec[piv] = (-int(Rr[ri, free])) % p
    mO = full._monoms2([0, 0, 1], p)
    val = [
        sum(
            mO[aa] * vec[(k * 6 + aa) * 6 + bb] * mO[bb]
            for aa in range(6) for bb in range(6)
        ) % p
        for k in range(9)
    ]
    kk = next((k for k in range(9) if val[k] % p), None)
    if kk is None:
        raise ValueError("K normalization vanished")
    scale = pow(val[kk], -1, p) * (1 if kk == 8 else 0)
    vec = [(x * scale) % p for x in vec]
    K = [
        [[vec[(k * 6 + a) * 6 + b] for b in range(6)] for a in range(6)]
        for k in range(9)
    ]
    return K, rank, len(rows), {
        "rowgen": t_row, "rref": t_rref,
        "total": time.perf_counter() - t0,
    }


def fast_k_assertions_opt(p, A, B, P, r, C, dC, K, chunk=64):
    """Exact K value/derivative coherence with factored matrix products.

    The derivative-pair count and bad-pair semantics are identical to
    ``s3_b_full_route._fast_k_assertions``; no check is dropped.
    """
    safe = (p ** 3) * 6 < (1 << 63)
    dtype = np.int64 if safe else object
    Carr = np.array(C, dtype=dtype) % p
    M = np.array([full._monoms2(x, p) for x in C], dtype=dtype)
    Karr = np.array(K, dtype=dtype) % p
    I = np.arange(r, dtype=np.int64)
    bad_val = 0
    for i0 in range(0, r, chunk):
        i1 = min(r, i0 + chunk)
        ii = np.arange(i0, i1, dtype=np.int64)[:, None]
        jj = I[None, :]
        Mi = M[i0:i1]
        # (Mi @ K) @ M^T: same tensor contraction, factored once per chunk.
        MK = np.einsum("ia,kab->ikb", Mi, Karr, optimize=False) % p
        V = np.einsum("ikb,jb->ijk", MK, M, optimize=False) % p
        Ref = (
            Carr[(ii + jj) % r][:, :, :, None]
            * Carr[(ii - jj) % r][:, :, None, :]
        ).reshape(i1 - i0, r, 9) % p
        nz = Ref != 0
        any_nz = nz.any(axis=-1)
        piv = nz.argmax(axis=-1)
        rp = np.take_along_axis(Ref, piv[..., None], axis=-1)[..., 0]
        vp = np.take_along_axis(V, piv[..., None], axis=-1)[..., 0]
        prop = (Ref * vp[..., None] - V * rp[..., None]) % p
        bad_val += int(np.sum((~any_nz) | np.any(prop != 0, axis=-1)))

    Cdual, dCdual = full._dual_frame_derivatives(p, A, B, P, r)
    CD = np.array(Cdual, dtype=dtype) % p
    dCD = np.array(dCdual, dtype=dtype) % p
    MD = np.array([full._monoms2(x, p) for x in Cdual], dtype=dtype)
    dMD = np.array(
        [full._dmonoms2(Cdual[i], dCdual[i], p) for i in range(r)],
        dtype=dtype,
    )
    if p <= 200000:
        inv_table = np.zeros(p, dtype=dtype)
        for x in range(1, p):
            inv_table[x] = pow(x, -1, p)
    else:
        inv_table = None
    bad_der = 0
    der_pairs = 0
    for i0 in range(0, r, chunk):
        i1 = min(r, i0 + chunk)
        ii = np.arange(i0, i1, dtype=np.int64)[:, None]
        jj = I[None, :]
        Mdi = MD[i0:i1]
        dMdi = dMD[i0:i1]
        MKD = np.einsum("ia,kab->ikb", Mdi, Karr, optimize=False) % p
        dMKD = np.einsum("ia,kab->ikb", dMdi, Karr, optimize=False) % p
        VD = np.einsum("ikb,jb->ijk", MKD, MD, optimize=False) % p
        dVD = (
            np.einsum("ikb,jb->ijk", dMKD, MD, optimize=False)
            + np.einsum("ikb,jb->ijk", MKD, dMD, optimize=False)
        ) % p
        mask = (ii + jj < r) & (ii >= jj)
        si, sj = np.nonzero(mask)
        ai = i0 + si
        bj = sj
        refp = (
            CD[ai + bj, :, None] * CD[ai - bj, None, :]
        ).reshape(-1, 9) % p
        drefp = (
            dCD[ai + bj, :, None] * CD[ai - bj, None, :]
            + CD[ai + bj, :, None] * dCD[ai - bj, None, :]
        ).reshape(-1, 9) % p
        vp = VD[si, bj]
        dvp = dVD[si, bj]
        der_pairs += len(ai)
        nz = refp != 0
        any_nz = nz.any(axis=1)
        piv = nz.argmax(axis=1)
        rp = np.take_along_axis(refp, piv[:, None], axis=1)[:, 0]
        vpiv = np.take_along_axis(vp, piv[:, None], axis=1)[:, 0]
        dvpiv = np.take_along_axis(dvp, piv[:, None], axis=1)[:, 0]
        drefpiv = np.take_along_axis(drefp, piv[:, None], axis=1)[:, 0]
        if inv_table is not None:
            inv = inv_table[rp]
            sval = (vpiv * inv) % p
            ds = ((dvpiv - sval * drefpiv) % p * inv) % p
            props = (
                dvp - sval[:, None] * drefp - ds[:, None] * refp
            ) % p
        else:
            # Large-p fallback retains exactness without a p-entry table.
            sval = np.empty_like(vpiv)
            ds = np.empty_like(vpiv)
            props = np.empty_like(dvp)
            for z in range(len(ai)):
                if not any_nz[z]:
                    sval[z] = 0
                    ds[z] = 0
                    props[z] = 0
                    continue
                iv = pow(int(rp[z]), -1, p)
                sval[z] = int(vpiv[z]) * iv % p
                ds[z] = (
                    (int(dvpiv[z]) - int(sval[z]) * int(drefpiv[z])) % p
                    * iv % p
                )
                props[z] = (
                    dvp[z] - int(sval[z]) * drefp[z]
                    - int(ds[z]) * refp[z]
                ) % p
        bad_der += int(np.sum((~any_nz) | np.any(props != 0, axis=1)))
    return bad_val, bad_der, der_pairs, K


def plane_lattice_basis_opt(vmod, wmod, r):
    """Direct integer basis of {z: z mod r in span(vmod,wmod)} + exact LLL."""
    v = [int(x) % r for x in vmod]
    w = [int(x) % r for x in wmod]
    pair = None
    for k in range(4):
        for l in range(k + 1, 4):
            det = (v[k] * w[l] - v[l] * w[k]) % r
            if det:
                pair = (k, l, det)
                break
        if pair is not None:
            break
    if pair is None:
        raise ValueError("plane rank deficient")
    k, l, det = pair
    inv = pow(det, -1, r)
    rem = [x for x in range(4) if x not in (k, l)]
    i, j = rem
    cik = ((w[l] * v[i] - v[l] * w[i]) * inv) % r
    cil = ((v[k] * w[i] - w[k] * v[i]) * inv) % r
    cjk = ((w[l] * v[j] - v[l] * w[j]) * inv) % r
    cjl = ((v[k] * w[j] - w[k] * v[j]) * inv) % r
    Bk = [0, 0, 0, 0]; Bk[k] = 1; Bk[i] = cik; Bk[j] = cjk
    Bl = [0, 0, 0, 0]; Bl[l] = 1; Bl[i] = cil; Bl[j] = cjl
    Bi = [0, 0, 0, 0]; Bi[i] = r
    Bj = [0, 0, 0, 0]; Bj[j] = r
    bases = [Bk, Bl, Bi, Bj]
    # A norm-ordered initial basis starts closer to the reduced basis while
    # remaining an exact basis of the same lattice.
    bases.sort(key=sb.norm2)
    return sb.lll_reduce(bases)


def extract_B_opt(p, A, P, Q, r):
    """Same public B extraction with direct lattice basis, no SymPy HNF."""
    t0 = time.perf_counter()
    ec_add_calls = 0
    orig_ec_add = full._ec_add_fp

    def counted_ec_add(pp, AA, X, Y):
        nonlocal ec_add_calls
        ec_add_calls += 1
        return orig_ec_add(pp, AA, X, Y)

    full._ec_add_fp = counted_ec_add
    try:
        table, ec_adds = sb.build_p_table(p, A, P, r)
        vmod, wmod = sb.plane_mods(p, A, P, Q, r, table)
    finally:
        full._ec_add_fp = orig_ec_add
    basis, lll_steps = plane_lattice_basis_opt(vmod, wmod, r)
    candidates = sb.norm_r_vectors(basis, r)
    if not candidates:
        raise ValueError("no norm-r vector found in plane lattice")
    q = candidates[0]
    cols, orth_ok = sb.B_from_q(q)
    if not orth_ok or sb.norm2(q) != r:
        raise ValueError("quaternion columns are not orthogonal of norm r")
    plane_witness = sb.plane_membership_witness(q, vmod, wmod, r)
    q_in_plane = plane_witness is not None
    return {
        "table": table, "ec_adds": ec_adds, "ec_add_calls": ec_add_calls,
        "vmod": vmod, "wmod": wmod,
        "basis": basis, "lll_steps": lll_steps, "q": q, "cols": cols,
        "orth_ok": orth_ok, "q_in_plane": q_in_plane,
        "plane_witness": plane_witness,
        "wall_seconds": time.perf_counter() - t0,
    }


def _mul2_array(a, b, nr, p):
    return np.stack([
        (a[..., 0] * b[..., 0] + nr * a[..., 1] * b[..., 1]) % p,
        (a[..., 0] * b[..., 1] + a[..., 1] * b[..., 0]) % p,
    ], axis=-1)


def _code(labels):
    return labels[..., 0] * 27 + labels[..., 1] * 9 + labels[..., 2] * 3 + labels[..., 3]


def origin_to_rank_opt(F, p, labels, idx, vmod, wmod, r, y, vals, fac_table):
    """Vectorized exact origin sum, To matrix, Fp2 rank and symmetry check."""
    nr = int(F.nr)
    safe = (p ** 3) * 8 < (1 << 63)
    dtype = np.int64 if safe else object
    vals_arr = np.asarray(vals, dtype=dtype) % p
    vmod = np.asarray(vmod, dtype=np.int64) % r
    H = np.arange(r, dtype=np.int64)
    us = (H[:, None] * vmod[None, :]) % r
    sm = np.sum(us * us, axis=1, dtype=np.int64)
    qidx = sm // r
    fac = np.asarray([int(fac_table[int(q)]) % p for q in qidx], dtype=dtype)
    sets = vals_arr[us, :, :]  # (r, 4, 3, 2)
    sets = sets.copy()
    sets[:, 0, :, :] = (sets[:, 0, :, :] * fac[:, None, None]) % p
    L = np.asarray(labels, dtype=np.int64)  # (81, 4)
    prod = sets[:, 0, L[:, 0], :]
    for i in range(1, 4):
        prod = _mul2_array(prod, sets[:, i, L[:, i], :], nr, p)
    o = np.sum(prod, axis=0, dtype=dtype) % p

    code_to_idx = np.zeros(81, dtype=np.int64)
    for i, lab in enumerate(labels):
        code_to_idx[int(_code(np.asarray(lab, dtype=np.int64)))] = i
    add_lab = (L[:, None, :] + L[None, :, :]) % 3
    sub_lab = (L[:, None, :] - L[None, :, :]) % 3
    add_idx = code_to_idx[_code(add_lab)]
    sub_idx = code_to_idx[_code(sub_lab)]
    A = o[add_idx]
    B = o[sub_idx]
    To = _mul2_array(A, B, nr, p)

    neg_lab = (-L) % 3
    neg_idx = code_to_idx[_code(neg_lab)]
    To_symmetric = bool(np.array_equal(o[neg_idx], o))

    Mx = To.copy()
    rank = 0
    for col in range(81):
        nz = np.flatnonzero(np.any(Mx[rank:, col, :] != 0, axis=1))
        if len(nz) == 0:
            continue
        piv = rank + int(nz[0])
        if piv != rank:
            Mx[[rank, piv]] = Mx[[piv, rank]]
        inv = F.inv((int(Mx[rank, col, 0]), int(Mx[rank, col, 1])))
        inv_a = np.asarray(inv, dtype=dtype)
        Mx[rank] = _mul2_array(inv_a[None, :], Mx[rank], nr, p)
        f = Mx[:, col, :].copy()
        prod = _mul2_array(f[:, None, :], Mx[rank][None, :, :], nr, p)
        Mx = (Mx - prod) % p
        rank += 1
    return rank, To_symmetric


def scalable_route_opt(
    p, A, B, P, Q, r, *, negative_nonisotropic=False,
    negative_mu=False, fit_beta=True, fast_norm_w=None,
    use_vectorized_origin=True,
):
    """Exact public route with optimized downstream stages."""
    t0 = time.perf_counter()
    F = base.make_F2(p)
    old_norm = base.norm_W
    if fast_norm_w is not None:
        base.norm_W = fast_norm_w
    try:
        E3 = route._algebraic_e3_points_fast(p, A, B)
        U, V = next((U, V) for U in E3 for V in E3 if U[0] != V[0])
        WV = base.norm_W(F, A, B, V)
        h0 = [F.sub(F.zero(), U[0]), F.one(), F.zero()]
        hs = [
            h0,
            base.matvec(F, WV, h0),
            base.matvec(F, WV, base.matvec(F, WV, h0)),
        ]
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
        K, krank, krows, ktimes = fast_k_opt(p, A, B)
        orig_K = full._solve_K
        full._solve_K = lambda pp, AA, BB: K
        try:
            if r > 2500:
                bad_val, bad_der, der_pairs, _ = route._k_certified_assertions(
                    p, A, B, P, r, C, dC, K
                )
                k_certificate = True
            else:
                bad_val, bad_der, der_pairs, _ = fast_k_assertions_opt(
                    p, A, B, P, r, C, dC, K
                )
                k_certificate = False
        finally:
            full._solve_K = orig_K

        psi3 = [(-A * A) % p, (12 * B) % p, (6 * A) % p, 0, 3 % p]
        dpsi3 = [(12 * B) % p, (12 * A) % p, 0, 12 % p]

        def trim(a):
            while a and a[-1] % p == 0:
                a.pop()
            return a

        def pmod(a, b):
            a = [x % p for x in a]
            b = [x % p for x in b]
            ib = pow(b[-1], -1, p)
            while len(a) >= len(b) and a:
                d = len(a) - len(b)
                cc = a[-1] * ib % p
                for q in range(len(b)):
                    a[d + q] = (a[d + q] - cc * b[q]) % p
                trim(a)
            return a

        def gcdp(a, b):
            a = trim([x % p for x in a])
            b = trim([x % p for x in b])
            while b:
                a, b = b, pmod(a, b)
            return a

        psi3_sqfree = len(gcdp(psi3, dpsi3)) == 1
        E3f = route._algebraic_e3_points_fast(p, A, B)
        etale_x_roots = len({pt[0] for pt in E3f})
        etale_geometric_points = len(E3f) + 1
        etale_rational_points = len(
            [pt for pt in E3f if pt[0][1] == 0 and pt[1][1] == 0]
        ) + 1

        ex = extract_B_opt(p, A, P, Q, r)
        vmod = ex["vmod"][:]
        wmod = ex["wmod"][:]
        if negative_nonisotropic:
            vmod = [(vmod[0] + 1) % r] + vmod[1:]
        qvec, cols = ex["q"], ex["cols"]
        Bm = [[int(x) % 3 for x in col] for col in cols]
        labels = list(product(range(3), repeat=4))
        idx = {lab: i for i, lab in enumerate(labels)}

        def solve_Bt(target):
            for k in labels:
                u = tuple(
                    sum(Bm[j][i] * k[i] for i in range(4)) % 3
                    for j in range(4)
                )
                if u == target:
                    return k
            raise ValueError("B mod 3 not invertible")

        k0 = solve_Bt((1, 1, 1, 1))
        kz = solve_Bt((0, 1, 1, 1))
        dd0 = next(dd for dd in range(4) if cols[0][dd] % p != 0)
        if fit_beta:
            k1 = solve_Bt((1, 2, 1, 2))
            u1 = [sum(Bm[j][i] * k1[i] for i in range(4)) % 3 for j in range(4)]
            chi1 = [1 if x == 1 else (-1 if x == 2 else 0) for x in u1]
            prod1 = 1
            for x in chi1:
                prod1 = prod1 * x % p
            S = [
                sum((chi1[zz] * (cols[zz][dd] % p)) % p for zz in range(4)) % p
                for dd in range(4)
            ]
            idxS = next(dd for dd in range(4) if S[dd] % p)
            specs = [(k0, None), (kz, dd0), (k1, idxS)]
        else:
            specs = [(k0, None), (kz, dd0)]
        vals, dvals, fac_table, dtype = route._precompute_eval_tables(
            p, y, C, dC, hs, r
        )
        # Reuse the route's already-computed public B extraction and hs setup
        # if the active provider is the fast support contraction.  This is an
        # exact cache of the same deterministic public objects; no input is
        # approximated and non-support providers simply ignore it.
        hsv = np.array(
            [[[int(hs[l][m][c]) for c in range(2)] for m in range(3)]
             for l in range(3)],
            dtype=int,
        ) % p
        orig_extract = sb.extract_B
        orig_setup = stream._setup_hs_fast
        sb.extract_B = lambda p_, A_, P_, Q_, r_: ex
        stream._setup_hs_fast = lambda p_, A_, B_: (
            F, hs, hsv, "e3_points", len(E3)
        )
        try:
            evs = route._eval_labels_batch(
                p, F.nr, y, r, vmod, wmod, vals, dvals, fac_table, specs,
                dtype=dtype,
            )
        finally:
            sb.extract_B = orig_extract
            stream._setup_hs_fast = orig_setup
        c = evs[0]
        gcomp = evs[1]
        alpha = F.mul(gcomp, F.inv((cols[0][dd0] % p, 0)))
        if fit_beta:
            g1 = evs[2]
            prod1 = 1
            for x in chi1:
                prod1 = prod1 * x % p
            beta = F.mul(g1, F.inv((prod1 * S[idxS] % p, 0)))
        else:
            beta = F.zero()
        D, dD = deep.analytic_dl(p, cols, c, alpha, beta)
        if negative_mu:
            for k in range(81):
                dD[k][0] = F.scale(16, dD[k][0])

        zero = [i for i, x in enumerate(D) if x == F.zero()]
        simple = [i for i in zero if any(dD[i][dd] != F.zero() for dd in range(4))]
        multi = [i for i in zero if all(dD[i][dd] == F.zero() for dd in range(4))]
        ratio_groups = {}
        for si in simple:
            g = dD[si]
            nrm = F.zero()
            for x in g:
                nrm = F.add(nrm, F.mul(x, x))
            rr = tuple(
                F.mul(F.scale(r, F.mul(x, x)), F.inv(nrm)) for x in g
            )
            ratio_groups.setdefault(rr, []).append(si)

        if use_vectorized_origin:
            rank, To_symmetric = origin_to_rank_opt(
                F, p, labels, idx, vmod, wmod, r, y, vals, fac_table
            )
        else:
            o = [F.zero()] * 81
            for h in range(r):
                us = [(h * vmod[i]) % r for i in range(4)]
                sm = sum(x * x for x in us)
                fac = pow(y, 3 * (sm // r), p)
                sets = [
                    [route._ev(F, p, C[ui], hs[ll]) for ll in range(3)]
                    for ui in us
                ]
                sets[0] = [F.scale(fac, x) for x in sets[0]]
                for k, lab in enumerate(labels):
                    pr = F.one()
                    for i in range(4):
                        pr = F.mul(pr, sets[i][lab[i]])
                    o[k] = F.add(o[k], pr)

            def mul3(a, b):
                return tuple((x + yy) % 3 for x, yy in zip(a, b))

            def sub3(a, b):
                return tuple((x - yy) % 3 for x, yy in zip(a, b))

            To = [
                [F.mul(o[idx[mul3(k, hh)]], o[idx[sub3(k, hh)]])
                 for hh in labels]
                for k in labels
            ]
            Mx = [row[:] for row in To]
            rank = 0
            for col in range(81):
                piv = next(
                    (q for q in range(rank, 81) if Mx[q][col] != F.zero()),
                    None,
                )
                if piv is None:
                    continue
                Mx[rank], Mx[piv] = Mx[piv], Mx[rank]
                iv = F.inv(Mx[rank][col])
                Mx[rank] = [F.mul(iv, x) for x in Mx[rank]]
                for q in range(81):
                    if q != rank and Mx[q][col] != F.zero():
                        f = Mx[q][col]
                        Mx[q] = [
                            F.sub(Mx[q][c], F.mul(f, Mx[rank][c]))
                            for c in range(81)
                        ]
                rank += 1
            To_symmetric = all(
                o[idx[tuple((-x) % 3 for x in k)]] == o[idx[k]] for k in labels
            )

        uu, vv = base.quat_basis(r)[0]
        M = [
            [
                (qvec[0] + uu * qvec[2] + vv * qvec[3]) % r,
                (qvec[1] + vv * qvec[2] - uu * qvec[3]) % r,
            ],
            [
                (-qvec[1] + vv * qvec[2] - uu * qvec[3]) % r,
                (qvec[0] - uu * qvec[2] - vv * qvec[3]) % r,
            ],
        ]
        tcs = set()
        for jc in range(2):
            if M[0][jc] % r:
                tcs.add(M[1][jc] * full.inverse(int(M[0][jc]), r) % r)
        rec = {
            tc for tc in tcs
            if all(M[1][jc] % r == (tc * M[0][jc]) % r for jc in range(2))
            and full._ec_mul(p, A, tc, P) == tuple(Q)
        }
        t_hat = next(iter(rec)) if len(rec) == 1 else None
        eq_ok = t_hat is not None and full._ec_mul(p, A, t_hat, P) == tuple(Q)
        B_zero_ok = all(
            (D[idx[k]] == F.zero())
            == any(
                sum(cols[j][i] * k[i] for i in range(4)) % 3 == 0
                for j in range(4)
            )
            for k in labels
        )
        norm_ok = all(
            sum(cols[j][i] ** 2 for i in range(4)) == r for j in range(4)
        ) and all(
            sum(cols[j][i] * cols[l][i] for i in range(4)) == 0
            for j in range(4) for l in range(4) if j != l
        )
        ratio_cols = len(cols)
        ok = (
            len(zero) == 65 and len(simple) == 32 and len(multi) == 33
            and len(ratio_groups) == 4 and B_zero_ok and norm_ok and eq_ok
            and all(shift_ok) and rank == 16 and To_symmetric
            and bad_val == 0 and bad_der == 0 and der_pairs > 0
            and psi3_sqfree and etale_x_roots == 4
            and etale_geometric_points == 9
            and not negative_nonisotropic and not negative_mu
        )
        return {
            "p": p, "A": A, "B": B, "r": r, "P": list(P), "Q": list(Q),
            "zeros": len(zero), "simple": len(simple), "multi": len(multi),
            "ratio_groups": len(ratio_groups), "B_zero_ok": B_zero_ok,
            "norm_ok": norm_ok, "shift_ok": shift_ok, "ratio_cols": ratio_cols,
            "t_hat": t_hat, "eq_ok": eq_ok, "rank_To": rank,
            "To_symmetric": To_symmetric, "K_bad_pairs": bad_val,
            "derivative_bad_pairs": bad_der,
            "derivative_pairs_checked": der_pairs,
            "etale_psi3_squarefree": psi3_sqfree,
            "etale_x_roots_Fp2": etale_x_roots,
            "etale_geometric_points": etale_geometric_points,
            "etale_rational_points": etale_rational_points, "frame_y": y,
            "K_rank_flint": krank, "K_rows_built": krows,
            "K_certificate": bool(k_certificate),
            "K_times_seconds": ktimes,
            "point_table_ec_add_calls": ex["ec_adds"],
            "point_table_q_index": None,
            "B_extract": {
                "q": list(qvec), "basis": ex["basis"],
                "lll_steps": ex["lll_steps"],
                "plane_witness": ex["plane_witness"],
                "q_in_plane": ex["q_in_plane"],
                "ec_add_calls_total": ex["ec_add_calls"],
            },
            "ok": ok, "wall_seconds": time.perf_counter() - t0,
            "_K": K, "_D": D, "_dD": dD, "_c": c,
            "_alpha": alpha, "_beta": beta,
        }
    finally:
        base.norm_W = old_norm


def public_route_opt(p, A, B, P, Q, r, **kw):
    return scalable_route_opt(p, A, B, P, Q, r, **kw)
