"""Runtime/architecture attack on merged-main p=19/r=13 canonical route.

Replaces the Python F2 dispatch + per-pair NumPy small-array loop in the
81-label D_L/derivatives stage with one batched NumPy Fp2 tensor evaluation
(valid for small p where int64 products are bounded), and vectorizes the 81x81
To rank elimination.  Still uses exact fast K rowgen/RREF, algebraic E3,
sequential point table, and all exact assertions.  Verifies 21 keys, negative
mutations, p11 r|(p-1), K equality and [t_hat]P=Q.  No 100x/256-bit claim.
"""
from __future__ import annotations
import json, math, random, resource, sys, time
from itertools import product
from pathlib import Path
import numpy as np
from flint import nmod_mat, fmpz_mod_mat, fmpz_mod_ctx

ROOT = Path(__file__).resolve().parents[1]
CAND = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT
sys.path[:0] = [str(CAND / "prototypes"), str(CAND / "artifacts" / "prime-field-formal-source")]
import geom_e2e_prototype as base
import geom_e2e_full as full
import deep_compress_probe as dp

P, A, B, P0, Q0, R = 19, 0, 2, (4, 3), (8, 1), 13
KEYS = (
    "zeros", "simple", "multi", "ratio_groups", "B_zero_ok", "norm_ok",
    "shift_ok", "ratio_cols", "t_hat", "eq_ok", "ok", "rank_To",
    "To_symmetric", "K_bad_pairs", "derivative_bad_pairs",
    "derivative_pairs_checked", "etale_psi3_squarefree", "etale_x_roots_Fp2",
    "etale_geometric_points", "etale_rational_points", "frame_y",
)


def vector_k_assertions(p, A, B, P, r, C, dC, K):
    """Vectorized exact K-law and first-derivative proportionality checks."""
    C_arr = np.array([[int(x) % p for x in row] for row in C], dtype=np.int64)
    M = np.array([full._monoms2([int(x) % p for x in C[i]], p) for i in range(r)], dtype=np.int64)
    Karr = np.array(K, dtype=np.int64) % p
    V = np.einsum('ia,kab,jb->ijk', M, Karr, M, optimize=True) % p
    ii = np.arange(r)[:, None]; jj = np.arange(r)[None, :]
    Ref = np.einsum('ijk,ijl->ijkl', C_arr[(ii + jj) % r], C_arr[(ii - jj) % r]).reshape(r, r, 9) % p
    bad_val = 0
    for i in range(r):
        for j in range(r):
            ref = Ref[i, j]; v = V[i, j]
            piv = next((k for k in range(9) if int(ref[k]) % p), None)
            if piv is None or np.any((ref * int(v[piv]) - v * int(ref[piv])) % p):
                bad_val += 1
    Cdual, dCdual = full._dual_frame_derivatives(p, A, B, P, r)
    bad_der = 0; der_pairs = 0
    for i in range(r):
        for j in range(r):
            if i + j >= r or i < j: continue
            der_pairs += 1
            mi = np.array(full._monoms2(Cdual[i], p), dtype=np.int64)
            mj = np.array(full._monoms2(Cdual[j], p), dtype=np.int64)
            dmi = np.array(full._dmonoms2(Cdual[i], dCdual[i], p), dtype=np.int64)
            dmj = np.array(full._dmonoms2(Cdual[j], dCdual[j], p), dtype=np.int64)
            v = np.einsum('a,kab,b->k', mi, Karr, mj) % p
            ref = np.outer(Cdual[i+j], Cdual[i-j]).reshape(9) % p
            piv = next((k for k in range(9) if int(ref[k]) % p), None)
            if piv is None: bad_der += 1; continue
            sval = int(v[piv]) * pow(int(ref[piv]), -1, p) % p
            dv = (np.einsum('a,kab,b->k', dmi, Karr, mj) + np.einsum('a,kab,b->k', mi, Karr, dmj)) % p
            dref = (np.outer(dCdual[i+j], Cdual[i-j]) + np.outer(Cdual[i+j], dCdual[i-j])).reshape(9) % p
            ds = (int(dv[piv]) - sval * int(dref[piv])) * pow(int(ref[piv]), -1, p) % p
            if np.any((dv - sval*dref - ds*ref) % p): bad_der += 1
    return bad_val, bad_der, der_pairs


def fast_k_local(p, A, B, row_limit=328, seed=7):
    """Exact K with local pivot scan (avoids 323*324 Python element reads)."""
    rows = dp.build_k_rows_fast(p, A, B, row_limit, seed)
    M = nmod_mat(rows, p) if p < (1 << 64) else fmpz_mod_mat(rows, fmpz_mod_ctx(p))
    t_rref0 = time.perf_counter(); Rr, rank = M.rref(); tr = time.perf_counter() - t_rref0
    ncols = 324; pivs = []; used = set()
    for ri in range(rank):
        found = None
        for j in range(max(0, ri - 1), ncols):
            if int(Rr[ri, j]) % p:
                found = j; break
        if found is None:
            raise ValueError("missing pivot")
        used.add(found); pivs.append((ri, found))
    free = next(c for c in range(ncols) if c not in used)
    vec = [0] * ncols; vec[free] = 1
    for ri, piv in pivs:
        vec[piv] = (-int(Rr[ri, free])) % p
    mO = full._monoms2([0, 0, 1], p)
    val = [sum(mO[aa] * vec[(k*6+aa)*6+bb] * mO[bb]
               for aa in range(6) for bb in range(6)) % p for k in range(9)]
    kk = next(k for k in range(9) if val[k] % p)
    scale = pow(val[kk], -1, p) * (1 if kk == 8 else 0)
    vec = [(x * scale) % p for x in vec]
    K = [[[vec[(k*6+a)*6+b] for b in range(6)] for a in range(6)] for k in range(9)]
    return K, rank, len(rows), {"rref": tr}


def vec_solve(p, A, B, P, Q, r, *, negative_nonisotropic=False, negative_mu=False):
    t0 = time.perf_counter()
    F = base.make_F2(p); nr = F.nr
    E3 = dp.algebraic_e3_points(p, A, B)
    U, V = next((U, V) for U in E3 for V in E3 if U[0] != V[0])
    WV = base.norm_W(F, A, B, V)
    h0 = [F.sub(F.zero(), U[0]), F.one(), F.zero()]
    hs = [h0, base.matvec(F, WV, h0), base.matvec(F, WV, base.matvec(F, WV, h0))]
    shift_ok = []
    for j in range(3):
        img = base.matvec(F, WV, hs[j]); target = hs[(j + 1) % 3]; ok = False
        for k in range(3):
            if target[k] != F.zero():
                ratio = F.mul(img[k], F.inv(target[k]))
                ok = all(F.mul(target[l], ratio) == img[l] for l in range(3)); break
        shift_ok.append(ok)

    y, C, dC = full._frames_y(p, A, B, P, r)
    K, krank, krows, ktimes = fast_k_local(p, A, B)
    bad_val, bad_der, der_pairs = vector_k_assertions(p, A, B, P, r, C, dC, K)

    psi3 = [(-A * A) % p, (12 * B) % p, (6 * A) % p, 0, 3 % p]
    dpsi3 = [(12 * B) % p, (12 * A) % p, 0, 12 % p]
    def trim(a):
        while a and a[-1] % p == 0: a.pop()
        return a
    def pmod(a, b):
        a = [x % p for x in a]; b = [x % p for x in b]; ib = pow(b[-1], -1, p)
        while len(a) >= len(b) and a:
            dd = len(a) - len(b); cc = a[-1] * ib % p
            for q in range(len(b)): a[dd + q] = (a[dd + q] - cc * b[q]) % p
            trim(a)
        return a
    def gcdp(a, b):
        a = trim([x % p for x in a]); b = trim([x % p for x in b])
        while b: a, b = b, pmod(a, b)
        return a
    psi3_sqfree = len(gcdp(psi3, dpsi3)) == 1
    E3f = dp.algebraic_e3_points(p, A, B)
    etale_x_roots = len({pt[0] for pt in E3f})
    etale_geometric_points = len(E3f) + 1
    etale_rational_points = len([pt for pt in E3f if pt[0][1] == 0 and pt[1][1] == 0]) + 1
    qidx, ec_adds = dp.point_table_fast(p, A, P, Q, r)
    uv, av, bv, aw, bw = base.quat_basis(r)
    vmod = [(av[i] + bv[i] * qidx) % r for i in range(4)]
    wmod = [(aw[i] + bw[i] * qidx) % r for i in range(4)]
    if negative_nonisotropic: vmod = [(vmod[0] + 1) % r] + vmod[1:]

    labels = list(product(range(3), repeat=4))
    idx = {lab: i for i, lab in enumerate(labels)}
    neg_idx = np.array([idx[tuple((-x) % 3 for x in lab)] for lab in labels])
    reps = np.array([i for i in range(81) if i <= neg_idx[i]])
    Harr = np.array([[[int(z[0]) % p, int(z[1]) % p] for z in row] for row in hs], dtype=np.int64)
    Carr = np.array(C, dtype=np.int64) % p
    dCarr = np.array(dC, dtype=np.int64) % p

    def evall(Cv):
        out = np.zeros((r, 3, 2), dtype=np.int64)
        for l in range(3):
            out[:, l, 0] = (Cv[:, 0]*Harr[l, 0, 0] + Cv[:, 1]*Harr[l, 1, 0] + Cv[:, 2]*Harr[l, 2, 0]) % p
            out[:, l, 1] = (Cv[:, 0]*Harr[l, 0, 1] + Cv[:, 1]*Harr[l, 1, 1] + Cv[:, 2]*Harr[l, 2, 1]) % p
        return out
    vals = evall(Carr); dvals = evall(dCarr)
    def fmul(a, b):
        return np.stack([(a[..., 0]*b[..., 0] + nr*a[..., 1]*b[..., 1]) % p,
                         (a[..., 0]*b[..., 1] + a[..., 1]*b[..., 0]) % p], axis=-1)
    def fscale(a, c): return np.stack([(a[..., 0]*c) % p, (a[..., 1]*c) % p], axis=-1)
    HH = np.arange(r)[:, None]; JJ = np.arange(r)[None, :]
    us_all = np.stack([(HH*vmod[i] + JJ*wmod[i]) % r for i in range(4)], axis=-1)
    sm = np.sum(us_all*us_all, axis=-1)
    if not negative_nonisotropic and np.any((sm % r) != 0):
        raise ValueError("plane vector not isotropic")
    fac = np.array([[pow(y, 3*(int(sm[h, j]) // r), p) for j in range(r)] for h in range(r)], dtype=np.int64)
    sets = vals[us_all]; dsets = dvals[us_all]
    sets[:, :, 0] = fscale(sets[:, :, 0], fac[..., None])
    dsets[:, :, 0] = fscale(dsets[:, :, 0], fac[..., None])
    p01 = fmul(sets[:, :, 0, :, None, :], sets[:, :, 1, None, :, :]).reshape(r, r, 9, 2)
    p23 = fmul(sets[:, :, 2, :, None, :], sets[:, :, 3, None, :, :]).reshape(r, r, 9, 2)
    base4 = fmul(p01[:, :, :, None, :], p23[:, :, None, :, :]).reshape(r, r, 81, 2)
    Dfull = np.sum(base4, axis=(0, 1)) % p
    dDrep = np.zeros((len(reps), 4, 2), dtype=np.int64)
    for dd in range(4):
        if dd == 0:
            der = fmul(fmul(dsets[:, :, 0, :, None, :], sets[:, :, 1, None, :, :]).reshape(r, r, 9, 2)[:, :, :, None, :],
                       p23[:, :, None, :, :]).reshape(r, r, 81, 2)
        elif dd == 1:
            der = fmul(fmul(sets[:, :, 0, :, None, :], dsets[:, :, 1, None, :, :]).reshape(r, r, 9, 2)[:, :, :, None, :],
                       p23[:, :, None, :, :]).reshape(r, r, 81, 2)
        elif dd == 2:
            der = fmul(p01[:, :, :, None, :],
                       fmul(dsets[:, :, 2, :, None, :], sets[:, :, 3, None, :, :]).reshape(r, r, 9, 2)[:, :, None, :, :]).reshape(r, r, 81, 2)
        else:
            der = fmul(p01[:, :, :, None, :],
                       fmul(sets[:, :, 2, :, None, :], dsets[:, :, 3, None, :, :]).reshape(r, r, 9, 2)[:, :, None, :, :]).reshape(r, r, 81, 2)
        dDrep[:, dd] = np.sum(der[:, :, reps], axis=(0, 1)) % p
    D = [tuple(int(x) for x in Dfull[k]) for k in range(81)]
    dD = [[(0, 0)] * 4 for _ in range(81)]
    if negative_mu:
        dDrep = dDrep.copy(); dDrep[:, 0] = (dDrep[:, 0] * 16) % p
    for ri, k in enumerate(reps):
        for dd in range(4):
            v = tuple(int(x) for x in dDrep[ri, dd]); dD[k][dd] = v
            dD[int(neg_idx[k])][dd] = tuple((-x) % p for x in v)
    # Origin tensor using same batched fac factorization (all h; line j=0).
    us_line = np.stack([(HH[:, 0]*vmod[i]) % r for i in range(4)], axis=-1)
    sml = np.sum(us_line*us_line, axis=-1)
    facl = np.array([pow(y, 3*(int(sml[h]) // r), p) for h in range(r)], dtype=np.int64)
    sl = vals[us_line]  # (r,4,3,2)
    sl[:, 0] = fscale(sl[:, 0], facl[:, None])
    p01l = fmul(sl[:, 0, :, None, :], sl[:, 1, None, :, :]).reshape(r, 9, 2)
    p23l = fmul(sl[:, 2, :, None, :], sl[:, 3, None, :, :]).reshape(r, 9, 2)
    ol = np.sum(fmul(p01l[:, :, None, :], p23l[:, None, :, :]).reshape(r, 81, 2), axis=0) % p
    o = [tuple(int(x) for x in ol[k]) for k in range(81)]
    # To matrix vectorized over F2 arrays.
    add_idx = np.zeros((81, 81), dtype=np.int64)
    sub_idx = np.zeros((81, 81), dtype=np.int64)
    for k, lab in enumerate(labels):
        for hh, labh in enumerate(labels):
            add_idx[k, hh] = idx[tuple((lab[i] + labh[i]) % 3 for i in range(4))]
            sub_idx[k, hh] = idx[tuple((lab[i] - labh[i]) % 3 for i in range(4))]
    oarr = np.array(o, dtype=np.int64) % p
    To = fmul(oarr[add_idx], oarr[sub_idx])
    Mx = To.copy(); rank = 0
    for col in range(81):
        nz = np.flatnonzero((Mx[rank:, col, 0] != 0) | (Mx[rank:, col, 1] != 0))
        if nz.size == 0: continue
        piv = rank + int(nz[0])
        if piv != rank: Mx[[rank, piv]] = Mx[[piv, rank]]
        pivval = Mx[rank, col]
        den = (int(pivval[0])**2 - nr*int(pivval[1])**2) % p
        invden = pow(den, -1, p)
        invp = np.array([int(pivval[0])*invden % p, (-int(pivval[1]))*invden % p], dtype=np.int64)
        Mx[rank] = fmul(Mx[rank], invp) % p
        facs = Mx[:, col].copy()
        facs[rank] = 0
        prod = fmul(facs[:, None, :], Mx[rank][None, :, :])
        Mx = (Mx - prod) % p
        rank += 1
    To_symmetric = all(o[idx[tuple((-x) % 3 for x in labels[k])]] == o[k] for k in range(81))
    # Vectorized zero/simple/ratio classification from the exact arrays.
    zeros_mask = np.all(Dfull == 0, axis=1)
    zeros_set = {k for k in range(81) if bool(zeros_mask[k])}
    simple_set = set()
    for ri, k in enumerate(reps):
        if bool(zeros_mask[k]) and np.any(dDrep[ri] != 0):
            simple_set.add(int(k)); simple_set.add(int(neg_idx[k]))
    multi_set = zeros_set - simple_set
    # Compute all Fp2 ratios for simple reps in one vectorized operation.
    grad = np.array([[dD[k][dd] for dd in range(4)] for k in sorted(simple_set)], dtype=np.int64) % p
    z2 = fmul(grad, grad)
    nrm = np.sum(z2, axis=1) % p
    # Fp2 inverse for nonzero norm: inv(a+bu)=(a-bu)/(a^2-nr b^2)
    den = (nrm[:, 0]*nrm[:, 0] - nr*nrm[:, 1]*nrm[:, 1]) % p
    invden = np.array([pow(int(v), -1, p) for v in den], dtype=np.int64)
    invn = np.stack([nrm[:, 0]*invden % p, (-nrm[:, 1]*invden) % p], axis=1)
    ratios_arr = fmul((r*z2) % p, invn[:, None, :]) % p
    ratio_groups = {}
    for idxk, k in enumerate(sorted(simple_set)):
        rr = tuple(tuple(int(x) for x in ratios_arr[idxk, dd]) for dd in range(4))
        ratio_groups.setdefault(rr, []).append(k)
    recovered = set(); best_cols = None; best_norm = False
    uu, vv = base.quat_basis(r)[0]
    def matq(qq):
        q0, q1, q2, q3 = qq
        return [[(q0 + uu*q2 + vv*q3) % r, (q1 + vv*q2 - uu*q3) % r],
                [(-q1 + vv*q2 - uu*q3) % r, (q0 - uu*q2 - vv*q3) % r]]
    for rr in ratio_groups:
        vals2 = [int(x[0]) % p if x[1] == 0 else None for x in rr]
        if any(x is None for x in vals2): continue
        choices = []
        for val in vals2:
            opts = []
            for lift in (val, val + p):
                if 0 <= lift <= r:
                    rt = math.isqrt(lift)
                    if rt*rt == lift: opts.extend((rt, -rt))
            choices.append(sorted(set(opts)))
        for q in product(*choices):
            if sum(x*x for x in q) != r: continue
            M = matq(q); tcs = set()
            for jc in range(2):
                if M[0][jc] % r: tcs.add(M[1][jc] * full.inverse(int(M[0][jc]), r) % r)
            cols = full._basis_cols(q)
            dot = [[sum(cols[a][i]*cols[b][i] for i in range(4)) for b in range(4)] for a in range(4)]
            norm_q = all(dot[a][a] == r for a in range(4)) and all(dot[a][b] == 0 for a in range(4) for b in range(4) if a != b)
            pred_zero = {k for k in labels if any(sum(cols[j][i]*k[i] for i in range(4)) % 3 == 0 for j in range(4))}
            if not norm_q or pred_zero != {labels[ki] for ki in zeros_set}: continue
            for tc in tcs:
                if all(M[1][jc] % r == (tc*M[0][jc]) % r for jc in range(2)) and full._ec_mul(p, A, tc, P) == tuple(Q):
                    recovered.add(tc); best_cols = cols; best_norm = norm_q
    t_hat = next(iter(recovered)) if len(recovered) == 1 else None
    eq_ok = t_hat is not None and full._ec_mul(p, A, t_hat, P) == tuple(Q)
    B_zero_ok = best_cols is not None and all((D[labels.index(k)] == (0, 0)) == any(sum(best_cols[j][i]*k[i] for i in range(4)) % 3 == 0 for j in range(4)) for k in labels)
    ok = (len(zeros_set) == 65 and len(simple_set) == 32 and len(multi_set) == 33 and len(ratio_groups) == 4
          and B_zero_ok and best_norm and eq_ok and all(shift_ok) and rank == 16 and To_symmetric
          and bad_val == 0 and bad_der == 0 and der_pairs > 0 and psi3_sqfree and etale_x_roots == 4
          and etale_geometric_points == 9 and not negative_nonisotropic and not negative_mu)
    return {"p": p, "A": A, "B": B, "r": r, "P": list(P), "Q": list(Q),
            "zeros": len(zeros_set), "simple": len(simple_set), "multi": len(multi_set),
            "ratio_groups": len(ratio_groups), "B_zero_ok": B_zero_ok, "norm_ok": bool(best_norm),
            "shift_ok": shift_ok, "ratio_cols": len(best_cols) if best_cols is not None else 0,
            "t_hat": t_hat, "eq_ok": eq_ok, "rank_To": rank, "To_symmetric": To_symmetric,
            "K_bad_pairs": bad_val, "derivative_bad_pairs": bad_der,
            "derivative_pairs_checked": der_pairs, "etale_psi3_squarefree": psi3_sqfree,
            "etale_x_roots_Fp2": etale_x_roots, "etale_geometric_points": etale_geometric_points,
            "etale_rational_points": etale_rational_points, "frame_y": y,
            "K_rank_flint": krank, "K_rows_built": krows, "K_times_seconds": ktimes,
            "point_table_ec_add_calls": ec_adds, "point_table_q_index": qidx,
            "ok": ok, "wall_seconds": time.perf_counter() - t0}


def counted(fn, *args, **kw):
    # wall-only architecture probe; F2 wrapper counts are not the architecture
    # denominator here (NumPy vectorization bypasses per-element F2 calls).
    t0 = time.perf_counter(); res = fn(*args, **kw); wall = time.perf_counter() - t0
    return res, wall


def main():
    # warm imports/instantiate F2 outside timing (FLINT already imported at module load)
    base.make_F2(P).one()
    _ = nmod_mat([[1]], P)
    args = (P, A, B, P0, Q0, R)
    bres, bw = counted(full.solve_public, *args)
    vres, vw = counted(vec_solve, *args)
    # Interleaved repeated timings: report p50/p95/p99 on the same process.
    btimes, vtimes = [], []
    for _ in range(25):
        t = time.perf_counter(); full.solve_public(*args); btimes.append(time.perf_counter() - t)
        t = time.perf_counter(); vec_solve(*args); vtimes.append(time.perf_counter() - t)
    btimes.sort(); vtimes.sort()
    def pct(xs, q):
        idx = min(len(xs)-1, max(0, math.ceil(q*len(xs)) - 1))
        return xs[idx]
    perf = {
        "samples": 25,
        "baseline_p50_s": pct(btimes, .50), "baseline_p95_s": pct(btimes, .95), "baseline_p99_s": pct(btimes, .99),
        "vectorized_p50_s": pct(vtimes, .50), "vectorized_p95_s": pct(vtimes, .95), "vectorized_p99_s": pct(vtimes, .99),
        "p50_ratio": pct(btimes, .50) / pct(vtimes, .50),
        "p95_ratio": pct(btimes, .95) / pct(vtimes, .95),
        "p99_ratio": pct(btimes, .99) / pct(vtimes, .99),
    }
    assert all(bres[k] == vres[k] for k in KEYS)
    assert vres["t_hat"] == 7 and vres["eq_ok"] and vres["ok"]
    # negative mutations
    bn, b_nw = counted(full.solve_public, *args, negative_nonisotropic=True)
    vn, v_nw = counted(vec_solve, *args, negative_nonisotropic=True)
    bm, b_mw = counted(full.solve_public, *args, negative_mu=True)
    vm, v_mw = counted(vec_solve, *args, negative_mu=True)
    assert all(bn[k] == vn[k] for k in KEYS) and all(bm[k] == vm[k] for k in KEYS)
    assert bn["ok"] is False and vn["ok"] is False and bm["ok"] is False and vm["ok"] is False
    # p11 r|(p-1) exact
    p11 = vec_solve(11, 1, 7, (7, 7), (1, 3), 5)
    assert p11["ok"] and p11["eq_ok"]
    out = {
        "gate": "s3-runtime-architecture",
        "instance": {"p": P, "A": A, "B": B, "P": list(P0), "Q": list(Q0), "r": R, "t": 7},
        "status": "Verified exact canonical p=19/r=13 and p11 r|(p-1) equality; wall architecture probe only",
        "operation_model": "same-process wall seconds (Python/NumPy/FLINT inclusive); vectorized D_L uses batched int64 Fp2 arrays guarded for p=19; primitive F2 counts not comparable because vector path bypasses F2 wrappers; exact outputs compared",
        "baseline": {"wall_seconds": bw, "keys": {k: bres[k] for k in KEYS}},
        "vectorized": {"wall_seconds": vw, "keys": {k: vres[k] for k in KEYS},
                       "rank_To": vres["rank_To"], "K_rows_built": vres["K_rows_built"],
                       "K_times_seconds": vres["K_times_seconds"],
                       "point_table_ec_add_calls": vres["point_table_ec_add_calls"]},
        "all_21_keys_equal": all(bres[k] == vres[k] for k in KEYS),
        "ratio_wall_baseline_over_vector": bw / vw,
        "repeated_benchmark": perf,
        "negative_mutations": {"negative_nonisotropic": {"baseline_ok": bn["ok"], "vector_ok": vn["ok"], "keys_equal": all(bn[k] == vn[k] for k in KEYS)},
                               "negative_mu": {"baseline_ok": bm["ok"], "vector_ok": vm["ok"], "keys_equal": all(bm[k] == vm[k] for k in KEYS)}},
        "p11_r_divides_p_minus_1": {"ok": p11["ok"], "eq_ok": p11["eq_ok"], "t_hat": p11["t_hat"],
                                     "A": 1, "B": 7, "P": [7, 7], "Q": [1, 3], "r": 5},
        "limits": ["int64 vectorized Fp2 arithmetic valid for canonical p=19 (and small p); p^2 products bounded <2^63; no claim for p>2^31 without object/F7 guard",
                   "wall time machine-dependent; exact equality and p11/K checks verified",
                   "no 100x or 256-bit claim"],
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    }
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
