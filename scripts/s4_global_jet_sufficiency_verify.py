#!/usr/bin/env python3
"""Independent verification of global jet sufficiency, transposed contraction and H ladder."""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
import os
import platform
import resource
import subprocess
import sys
import tempfile
import time
from itertools import combinations, product
from pathlib import Path

import numpy as np
from flint import nmod_mat

ROOT = Path(__file__).resolve().parent.parent
BRINE_COMMIT = "fc9d8c52bcc4daf63d7dd68ff8b26e9664bfa4d0"
SABLE_COMMIT = "9e292a6af0329146efd330162634e38955b55aba"
# Set after Wren publishes the commit.
WREN_COMMIT = "d98a5b784775dce17f28f92674772f378722a350"

ACCEPTED_SHA = {
    "s4_k4_cp_term_compression.py": "e53a0ee7e94242441609112eda36330051d7d9b472d11daa8c95afe8fc4ce0fb",
    "s4_k4_jet_contraction_fusion.py": "39f47407146de95f282d72a4b84f02431d535ddd3b91ed2a3856007d3ab78303",
    "s4_jet_direct_output_contraction.py": "d2bc1e5efb5c55c056a819a7412779a518ec3524be1490f7920e53495bdd22cc",
    "check_formal.py": "39043baa746db8a3e0921603735b1e6fe252eb78a9cf14ccff4b992d1ebf1cd7",
    "s4_delta_optimized_circuit.py": "f5ccb6679a4b2bc9f43aa845903d6da852fccf89e7774640c1a3a0646451d7a1",
}

PHI_DIM = 46
J_DIM = 33
O_DIM = 405
RAW_SLICE = slice(1, 13)
REG_IDX = 13
REGW_SLICE = slice(14, 26)
PURE_START = 26
W_FIRST_COLS = (1, 4, 7, 10)  # raw W_f[0] for f=0,1,2,3
MASKS = ((0, 0), (0, 1), (1, 0), (1, 1))
CURVES = [
    {"name": "canonical_p19_r13", "p": 19, "A": 0, "B": 2, "P": (4, 3), "r": 13, "t": 7},
    {"name": "larger_p37_r31", "p": 37, "A": 5, "B": 11, "P": (0, 14), "r": 31, "t": 12},
    {"name": "larger_p67_r73", "p": 67, "A": 0, "B": 2, "P": (2, 12), "r": 73, "t": 3},
    {"name": "larger_p313_r349", "p": 313, "A": 0, "B": 10, "P": (1, 18), "r": 349, "t": 17},
    {"name": "p15_p16477_r16693", "p": 16477, "A": 0, "B": 2, "P": (14928, 11036), "r": 16693, "t": 7},
]
H_LADDER = [4, 8, 16, 24, 32, 40]


def _sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _peak_rss_kib() -> int:
    try:
        for line in Path("/proc/self/status").read_text().splitlines():
            if line.startswith("VmHWM:"):
                return int(line.split()[1])
    except OSError:
        pass
    return int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def _norm(x):
    if isinstance(x, dict):
        return {str(k): _norm(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_norm(v) for v in x]
    if isinstance(x, np.generic):
        return int(x)
    if isinstance(x, np.ndarray):
        return _norm(x.tolist())
    return x


def _strip_timing(x):
    if isinstance(x, dict):
        return {
            k: _strip_timing(v)
            for k, v in x.items()
            if "wall" not in k and "peak_rss" not in k and "proc_vmhwm" not in k
            and "ru_maxrss" not in k
        }
    if isinstance(x, list):
        return [_strip_timing(v) for v in x]
    return x


# ---------------------------------------------------------------------------
# Independent EC / modular linear algebra / lift
# ---------------------------------------------------------------------------

def _ec_add(P, Q, p, A):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        m = (3 * x1 * x1 + A) * pow(2 * y1, -1, p) % p
    else:
        m = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (m * m - x1 - x2) % p
    return (x3, (m * (x1 - x3) - y1) % p)


def _ec_mul(k, P, p, A):
    R, Q = None, P
    while k:
        if k & 1:
            R = _ec_add(R, Q, p, A)
        Q = _ec_add(Q, Q, p, A)
        k >>= 1
    return R


def _rank_mod(M, p):
    M = np.asarray(M, dtype=np.int64) % int(p)
    if M.size == 0:
        return 0
    if M.ndim == 1:
        M = M.reshape(1, -1)
    return int(nmod_mat([[int(x) for x in row] for row in M.tolist()], int(p)).rank())


def _rref_mod(M, p):
    M = np.asarray(M, dtype=np.int64) % int(p)
    if M.size == 0:
        return np.zeros((0, M.shape[1] if M.ndim > 1 else 0), dtype=np.int64)
    if M.ndim == 1:
        M = M.reshape(1, -1)
    R, rk = nmod_mat([[int(x) for x in row] for row in M.tolist()], int(p)).rref()
    return np.array(
        [[int(R[i, j]) for j in range(M.shape[1])] for i in range(rk)],
        dtype=np.int64,
    ) % int(p)


def _nullspace_rows(M, p):
    """Return rows spanning ker(M) for M (r x c) over F_p."""
    M = np.asarray(M, dtype=np.int64) % int(p)
    if M.size == 0:
        return np.zeros((0, 0 if M.ndim < 2 else M.shape[1]), dtype=np.int64)
    if M.ndim == 1:
        M = M.reshape(1, -1)
    N, nu = nmod_mat([[int(x) for x in row] for row in M.tolist()], int(p)).nullspace()
    rows = []
    for i in range(int(nu)):
        rows.append([int(N[j, i]) for j in range(M.shape[1])])
    return np.array(rows, dtype=np.int64) % int(p)


def _kernel_test(A, B, p):
    """Rank/kernel test for O = D A on the columns of A,B."""
    A = np.asarray(A, dtype=np.int64) % int(p)
    B = np.asarray(B, dtype=np.int64) % int(p)
    rA = _rank_mod(A, p)
    rAB = _rank_mod(np.vstack([A, B]), p)
    deficit = int(rAB - rA)
    witness = None
    if deficit > 0:
        Ns = _nullspace_rows(A, p)  # rows x in ker A
        for x in Ns:
            o = (B @ x) % p
            if np.any(o):
                witness = {"x": x, "O_x": o}
                break
        assert witness is not None, "deficit without kernel witness"
    return {"rank_A": rA, "rank_stacked": rAB, "deficit": deficit, "witness": witness}


def _build_A():
    A = np.zeros((J_DIM, PHI_DIM), dtype=np.int64)
    A[0, 0] = 1
    A[1:13, REGW_SLICE] = np.eye(12, dtype=np.int64)
    A[13:33, PURE_START:46] = np.eye(20, dtype=np.int64)
    return A


def _outer_mod(a, b, p):
    a = np.asarray(a, dtype=np.int64) % int(p)
    b = np.asarray(b, dtype=np.int64) % int(p)
    return (np.multiply.outer(a, b) % int(p)).reshape(-1)


def _build_B(factor_vecs, p):
    v = [np.asarray(x, dtype=np.int64) % int(p) for x in factor_vecs]
    Vt = np.ones(1, dtype=np.int64)
    for f in range(4):
        Vt = _outer_mod(Vt, v[f], p)
    B = np.zeros((O_DIM, PHI_DIM), dtype=np.int64)
    B[:81, 0] = Vt
    for f in range(4):
        for a in range(3):
            e = np.zeros(3, dtype=np.int64)
            e[a] = 1
            T = np.ones(1, dtype=np.int64)
            for g in range(4):
                T = _outer_mod(T, e if g == f else v[g], p)
            B[81 + 81 * f : 81 + 81 * (f + 1), 1 + 3 * f + a] = T
    return B


def _phi(C, W12, p):
    C = int(C) % int(p)
    W = np.asarray(W12, dtype=np.int64) % int(p)
    ph = np.zeros(PHI_DIM, dtype=np.int64)
    ph[0] = C
    ph[RAW_SLICE] = W
    reg = C != 0
    ph[REG_IDX] = 1 if reg else 0
    if reg:
        ph[REGW_SLICE] = (W * pow(C, -1, int(p))) % int(p)
    for f in range(4):
        wf = W[3 * f : 3 * (f + 1)]
        nz = np.flatnonzero(wf)
        base = PURE_START + 5 * f
        if (not reg) and nz.size:
            s = int(wf[nz[0]]) % int(p)
            ph[base] = 1
            ph[base + 1] = s
            ph[base + 2 : base + 5] = (wf * pow(s, -1, int(p))) % int(p)
    return ph


def _exact_span_indep(Vbasis, p):
    """Exact span of phi(V) using structured regular/singular generators."""
    Vbasis = np.asarray(Vbasis, dtype=np.int64) % int(p)
    vdim = Vbasis.shape[0]
    Cvec = Vbasis[:, 0]
    meta = {"V_dim": int(vdim)}
    reg_gens, sing_gens = [], []
    z0 = None
    if vdim and np.any(Cvec):
        i0 = int(np.flatnonzero(Cvec)[0])
        inv = pow(int(Cvec[i0]), -1, p)
        z0 = (Vbasis[i0] * inv) % p
        assert z0[0] % p == 1
        w0 = z0[RAW_SLICE]
        ub = []
        for j in range(vdim):
            if j == i0:
                continue
            ub.append((Vbasis[j] - int(Vbasis[j, 0]) * z0) % p)
        Ub = np.array(ub, dtype=np.int64) if ub else np.zeros((0, 13), dtype=np.int64)
    else:
        Ub = Vbasis if vdim else np.zeros((0, 13), dtype=np.int64)
    dU = Ub.shape[0]
    meta["U_dim"] = int(dU)
    Wub = Ub[:, RAW_SLICE] if dU else np.zeros((0, 12), dtype=np.int64)
    Lw = _rref_mod(Wub, p) if dU else np.zeros((0, 12), dtype=np.int64)
    dW = Lw.shape[0]
    meta["L_W_dim"] = int(dW)
    if z0 is not None:
        w0 = z0[RAW_SLICE]
        v = np.zeros(PHI_DIM, dtype=np.int64); v[0] = 1; v[RAW_SLICE] = w0
        e = np.zeros(PHI_DIM, dtype=np.int64); e[REG_IDX] = 1; e[REGW_SLICE] = w0
        reg_gens += [v, e]
        for l in Lw:
            vs = np.zeros(PHI_DIM, dtype=np.int64); vs[RAW_SLICE] = l
            rs = np.zeros(PHI_DIM, dtype=np.int64); rs[REGW_SLICE] = l
            reg_gens += [vs, rs]
    meta["regular_generators"] = len(reg_gens)
    meta["regular_dim"] = len(_rref_mod(np.array(reg_gens), p)) if reg_gens else 0

    Lf_ranks = []
    coupled = False
    if dU and np.any(Wub):
        for f in range(4):
            Wf = Wub[:, 3 * f : 3 * (f + 1)]
            Lf = _rref_mod(Wf, p)
            rk = int(Lf.shape[0])
            Lf_ranks.append(rk)
            if rk > 1:
                coupled = True
            if rk == 1:
                q = Lf[0] % p
                ii = int(np.flatnonzero(q)[0])
                invd = pow(int(q[ii]), -1, p)
                u = (q * invd) % p
                sf = int(q[ii]) % p
                base = PURE_START + 5 * f
                Af = np.zeros(PHI_DIM, dtype=np.int64)
                Af[base] = 1
                Af[base + 2 : base + 5] = u
                Bf = np.zeros(PHI_DIM, dtype=np.int64)
                Bf[1 + 3 * f : 1 + 3 * (f + 1)] = q
                Bf[base + 1] = sf
                sing_gens += [Af, Bf]
        if sum(Lf_ranks) != dW:
            coupled = True
    else:
        Lf_ranks = [0, 0, 0, 0]
    meta["Lf_ranks"] = Lf_ranks
    meta["coupled"] = bool(coupled)
    meta["singular_generators"] = len(sing_gens)
    S_reg = _rref_mod(np.array(reg_gens), p) if reg_gens else np.zeros((0, PHI_DIM), dtype=np.int64)
    S_sing = _rref_mod(np.array(sing_gens), p) if sing_gens else np.zeros((0, PHI_DIM), dtype=np.int64)
    all_gens = reg_gens + sing_gens
    S_b = _rref_mod(np.array(all_gens), p) if all_gens else np.zeros((0, PHI_DIM), dtype=np.int64)
    meta["S_reg_dim"] = int(S_reg.shape[0])
    meta["S_sing_dim"] = int(S_sing.shape[0])
    meta["S_dim"] = int(S_b.shape[0])
    return S_b, S_reg, S_sing, meta, all_gens


# ---------------------------------------------------------------------------
# Independent canonical bucket extraction from accepted 47755f8 recurrence
# ---------------------------------------------------------------------------

def _load_ref_modules(ref_root: Path):
    sys.path[:0] = [
        str(ref_root / "prototypes"),
        str(ref_root / "scripts"),
        str(ref_root / "artifacts" / "prime-field-formal-source"),
        str(ref_root / "src"),
    ]
    import check_formal as cf_ref
    import s4_k4_cp_term_compression as jm_ref
    import s4_jet_direct_output_contraction as jd_ref
    return cf_ref, jm_ref, jd_ref


def _extract_buckets_accepted(curve, ref_mods, cutoff=16):
    cf, jm, jd = ref_mods
    p, r = int(curve["p"]), int(curve["r"])
    C_cf, _ = cf.frames(p, curve["A"], curve["B"], tuple(curve["P"]), r)
    C_cf = np.asarray(C_cf, dtype=np.int64) % p
    pack = jd._get_k_pack(p, curve["A"], curve["B"], r, C_cf)
    k_lift = pack[4]
    orig_norm = jm.normalize_jets
    calls = {}

    def norm_wrap(terms, pp):
        out = orig_norm(terms, pp)
        calls[id(out)] = (terms, out)
        return out

    orig_get = cf.get_tensor
    cf.get_tensor = lambda C, pp: k_lift
    jm.normalize_jets = norm_wrap
    try:
        rec = jm.recursion_81_jets(curve, cutoff=cutoff, validate_dense=False)
    finally:
        jm.normalize_jets = orig_norm
        cf.get_tensor = orig_get
    res = rec["res"]
    buckets_map = {}
    raw_terms_total = 0
    pure_seen = 0
    final_output = np.zeros(O_DIM, dtype=np.int64)
    mask_stats = {}
    for mask in MASKS:
        mask_entries = len(res[mask])
        mask_jets = sum(len(v["jets"]) for v in res[mask].values())
        mask_stats[str(mask)] = {"keys": int(mask_entries), "final_jets": int(mask_jets)}
        for ekey, ent in res[mask].items():
            jets = ent["jets"]
            for coef_j, facs_j in jets:
                mat = jm.materialize_jets([(coef_j, facs_j)], 81, p)
                vec = np.concatenate([np.asarray(arr, dtype=np.int64) % p for arr in mat])
                final_output = (final_output + vec) % p
            if id(jets) not in calls:
                raise RuntimeError("normalize_jets capture missing final jet list")
            raw, _ = calls[id(jets)]
            for ridx, (coef_raw, facs_raw) in enumerate(raw):
                raw_terms_total += 1
                coef0 = int(coef_raw) % p
                if coef0 == 0:
                    continue
                prod_s = 1
                vlist, wlist, zero_pos = [], [], 0
                bad = False
                for f, (v, w) in enumerate(facs_raw):
                    vv, ww, s = jm._norm_factor(v, w, p)
                    if int(s) % p == 0:
                        bad = True
                        break
                    prod_s = (prod_s * int(s)) % p
                    vlist.append(np.asarray(vv, dtype=np.int64) % p)
                    wlist.append(np.asarray(ww, dtype=np.int64) % p)
                    if not np.any(vv):
                        zero_pos += 1
                if bad:
                    continue
                if zero_pos:
                    pure_seen += 1
                c = (coef0 * prod_s) % p
                if c == 0:
                    continue
                key = tuple(v.tobytes() for v in vlist)
                W12 = np.concatenate([(c * wlist[f]) % p for f in range(4)]).astype(np.int64)
                z = np.concatenate(([c], W12)).astype(np.int64)
                ent_b = buckets_map.setdefault(
                    key, {"factor_vecs": vlist, "terms": [], "mask": mask, "entry": ekey}
                )
                ent_b["terms"].append({"z": z, "C": int(c), "W12": W12.copy()})
    buckets = []
    for key, ent in buckets_map.items():
        buckets.append({
            "factor_vecs": ent["factor_vecs"],
            "terms": ent["terms"],
            "term_count": len(ent["terms"]),
            "mask": ent["mask"],
            "entry": ent["entry"],
        })
    # Sort deterministically by (mask, entry, key hex)
    buckets.sort(key=lambda b: (
        b["mask"], b["entry"],
        hashlib.sha256(b"".join(v.tobytes() for v in b["factor_vecs"])).hexdigest(),
    ))
    summary = {
        "cutoff_H": int(cutoff),
        "final_entries": sum(len(res[m]) for m in MASKS),
        "final_jets": sum(len(v["jets"]) for m in MASKS for v in res[m].values()),
        "canonical_buckets": len(buckets),
        "singleton_buckets": sum(1 for b in buckets if b["term_count"] == 1),
        "merge_buckets": sum(1 for b in buckets if b["term_count"] > 1),
        "raw_terms": raw_terms_total,
        "pure_raw_terms_seen": int(pure_seen),
        "k_parity_vs_cf": bool(pack[5]) if pack[5] is not None else None,
        "mask_stats": mask_stats,
        "final_output_sha256": hashlib.sha256(final_output.astype("<i8").tobytes()).hexdigest(),
    }
    return buckets, summary, final_output


def _analyze_bucket_indep(bucket, p):
    A = _build_A()
    B = _build_B(bucket["factor_vecs"], p)
    zrows = np.array([t["z"] for t in bucket["terms"]], dtype=np.int64) % p
    Vbasis = _rref_mod(zrows, p)
    S_b, S_reg, S_sing, meta, gens = _exact_span_indep(Vbasis, p)
    AS = (S_b @ A.T) % p
    BS = (S_b @ B.T) % p
    kt = _kernel_test(AS.T, BS.T, p)
    witness = kt["witness"]
    witness_vec = None
    witness_ok = False
    if witness is not None:
        witness_vec = (witness["x"] @ S_b) % p
        witness_ok = bool(
            not np.any((A @ witness_vec) % p)
            and np.any((B @ witness_vec) % p)
            and np.array_equal((B @ witness_vec) % p, witness["O_x"] % p)
        )
    # Minimality/negative controls on kernel subspace using raw W_f[0] columns.
    Ns = _nullspace_rows(AS.T, p)
    raw_cols = list(W_FIRST_COLS)
    # Each raw-W feature is a linear functional on S_b.
    Lfun = S_b[:, raw_cols].T % p  # 4 x dS
    LK = (Ns @ Lfun.T) % p if Ns.size else np.zeros((0, 4), dtype=np.int64)
    rLK = _rank_mod(LK, p) if LK.size else 0
    rankAB = kt["rank_stacked"]

    def deficit_with_extra(rows):
        extra = np.asarray(rows, dtype=np.int64) % p
        if extra.size == 0:
            return int(rankAB - kt["rank_A"])
        return int(rankAB - _rank_mod(np.vstack([AS.T, extra]), p))

    all4_deficit = deficit_with_extra(Lfun)
    leave_one = [deficit_with_extra(Lfun[[j for j in range(4) if j != i]]) for i in range(4)]
    two_deficit = [deficit_with_extra(Lfun[list(pair)]) for pair in combinations(range(4), 2)]
    dep_combo = (Lfun[0] + Lfun[1] + Lfun[2]) % p
    replaced_deficit = deficit_with_extra([dep_combo, Lfun[1], Lfun[2]])
    return {
        "meta": meta,
        "rank_A": kt["rank_A"],
        "rank_stacked": rankAB,
        "deficit": kt["deficit"],
        "witness_exists": bool(witness is not None),
        "witness_A_zero": bool(witness is not None and np.all((witness["x"] @ AS) % p == 0)) if witness is not None else None,
        "witness_B_nonzero": bool(witness is not None and np.any(witness["O_x"] % p)),
        "witness_pointwise_checked": bool(witness_ok),
        "witness_feature": witness_vec,
        "generators": gens,
        "raw_W_first_cols": raw_cols,
        "raw_W_rank_on_kernel": int(rLK),
        "all4_W_deficit": all4_deficit,
        "leave_one_deficits": leave_one,
        "retain_two_deficits": two_deficit,
        "replaced_by_dependent_combo_deficit": replaced_deficit,
        "A": A,
        "B": B,
        "S_b": S_b,
        "AS": AS,
        "BS": BS,
    }


# ---------------------------------------------------------------------------
# Independent global P/A/O assembly and p19 exhaustive span check
# ---------------------------------------------------------------------------

def _phi_batch_indep(C, W12, p, invs):
    C = np.asarray(C, dtype=np.int64) % int(p)
    W = np.asarray(W12, dtype=np.int64) % int(p)
    N = C.shape[0]
    ph = np.zeros((N, PHI_DIM), dtype=np.int64)
    ph[:, 0] = C
    ph[:, RAW_SLICE] = W
    reg = C != 0
    ph[:, REG_IDX] = reg.astype(np.int64)
    invC = invs[C]
    ph[:, REGW_SLICE] = np.where(reg[:, None], (W * invC[:, None]) % int(p), 0)
    rows = np.arange(N)
    for f in range(4):
        wf = W[:, 3 * f : 3 * (f + 1)]
        nz = wf != 0
        has = (~reg) & nz.any(axis=1)
        first = np.argmax(nz, axis=1) if N else np.zeros(0, dtype=np.int64)
        s = wf[rows, first] if N else np.zeros(0, dtype=np.int64)
        invs_s = np.where(has, invs[s], 0)
        base = PURE_START + 5 * f
        ph[:, base] = has.astype(np.int64)
        ph[:, base + 1] = np.where(has, s, 0)
        ph[:, base + 2 : base + 5] = np.where(
            has[:, None], (wf * invs_s[:, None]) % int(p), 0
        )
    return ph


def _exhaustive_span_p19_indep(bucket, span_meta, p):
    """Exhaustively enumerate singular and t=1,2 regular slices for p=19."""
    if p > 19:
        return None
    invs = np.zeros(p, dtype=np.int64)
    for x in range(1, p):
        invs[x] = pow(x, -1, p)
    # Recompute Vbasis/U from bucket terms.
    zrows = np.array([t["z"] for t in bucket["terms"]], dtype=np.int64) % p
    Vbasis = _rref_mod(zrows, p)
    Cvec = Vbasis[:, 0]
    if np.any(Cvec):
        i0 = int(np.flatnonzero(Cvec)[0])
        inv = pow(int(Cvec[i0]), -1, p)
        z0 = (Vbasis[i0] * inv) % p
        ub = []
        for j in range(Vbasis.shape[0]):
            if j != i0:
                ub.append((Vbasis[j] - int(Vbasis[j, 0]) * z0) % p)
        Ub = np.array(ub, dtype=np.int64) if ub else np.zeros((0, 13), dtype=np.int64)
    else:
        z0 = None
        Ub = Vbasis
    dU = Ub.shape[0]
    pows = [p ** k for k in range(dU)]
    N = p ** dU
    idx = np.arange(N, dtype=np.int64)
    coeffs = np.stack([(idx // pows[k]) % p for k in range(dU)], axis=1) if dU else np.zeros((1, 0), dtype=np.int64)
    U0 = (coeffs @ Ub) % p if dU else np.zeros((1, 13), dtype=np.int64)
    basis = np.zeros((0, PHI_DIM), dtype=np.int64)
    # Process singular and t=1,2 regular slices in chunks.
    for t in (0, 1, 2):
        for s0 in range(0, N, 8192):
            Z = U0[s0 : s0 + 8192]
            if t:
                Z = (Z + int(t) * z0[None, :]) % p
            PH = _phi_batch_indep(Z[:, 0], Z[:, 1:13], p, invs)
            basis = _rref_mod(np.vstack([basis, PH]), p) if basis.size else _rref_mod(PH, p)
    return {
        "enumerated_points": int(3 * N),
        "exhaustive_rank": int(basis.shape[0]),
        "structured_rank": int(span_meta["S_dim"]),
        "exact_span_matches": bool(basis.shape[0] == span_meta["S_dim"]),
    }


def _global_pao_indep(analyses, p):
    """Independently assemble P,A,O and test kernel inclusions."""
    nb = len(analyses)
    Namb = nb * PHI_DIM
    # S_global = block embedding of S_b bases.
    S_rows = []
    for bi, (bucket, r) in enumerate(analyses):
        off = bi * PHI_DIM
        for row in r["S_b"]:
            v = np.zeros(Namb, dtype=np.int64)
            v[off : off + PHI_DIM] = row % p
            S_rows.append(v)
    S_global = np.array(S_rows, dtype=np.int64) % p
    rank_S = _rank_mod(S_global, p)
    # P sources: actual raw-term lifts + certified generators.
    P_rows, P_reg_rows = [], []
    raw_phis_total = 0
    gens_total = 0
    for bi, (bucket, r) in enumerate(analyses):
        off = bi * PHI_DIM
        for term in bucket["terms"]:
            ph = _phi(term["C"], term["W12"], p)
            v = np.zeros(Namb, dtype=np.int64)
            v[off : off + PHI_DIM] = ph
            P_rows.append(v); P_reg_rows.append(v)
            raw_phis_total += 1
        gens = r["generators"]
        gens_total += len(gens)
        # Regular generator count: for a bucket with C on V, regular gens = 2 + 2*dW; else 0.
        reg_n = 0
        if r["meta"]["V_dim"] and r["meta"]["L_W_dim"] is not None:
            # Recover whether V has C nonzero by checking z rows.
            if any(int(t["C"]) % p != 0 for t in bucket["terms"]):
                reg_n = 2 + 2 * int(r["meta"]["L_W_dim"])
        for gi, gv in enumerate(gens):
            v = np.zeros(Namb, dtype=np.int64)
            v[off : off + PHI_DIM] = gv % p
            P_rows.append(v)
            if gi < reg_n:
                P_reg_rows.append(v)
    P_rows = np.array(P_rows, dtype=np.int64) % p
    P_col = P_rows.T
    rank_P = _rank_mod(P_col, p)
    im_P_equals_S = bool(
        rank_P == rank_S and _rank_mod(np.vstack([P_rows, S_global]), p) == rank_S
    )
    rank_P_reg = _rank_mod(np.array(P_reg_rows, dtype=np.int64).T % p, p)
    # Output map O on ambient blocks, evaluated on P_col.
    O_mat = np.zeros((O_DIM, Namb), dtype=np.int64)
    for bi, (bucket, r) in enumerate(analyses):
        off = bi * PHI_DIM
        O_mat[:, off : off + PHI_DIM] = r["B"] % p
    O_col = (O_mat @ P_col) % p

    # Block-separated state.
    block_u_w = sum(r["AS"].shape[1] for _, r in analyses)
    block_a_w = sum(r["AS"].shape[1] for _, r in analyses) + 4 * sum(1 for _, r in analyses if r["deficit"] > 0)
    A_block_u = np.zeros((block_u_w, Namb), dtype=np.int64)
    A_block_aug = np.zeros((block_a_w, Namb), dtype=np.int64)
    off_u = off_a = 0
    for bi, (bucket, r) in enumerate(analyses):
        off = bi * PHI_DIM
        A_block_u[off_u : off_u + J_DIM, off : off + PHI_DIM] = _build_A() % p
        off_u += J_DIM
        A_block_aug[off_a : off_a + J_DIM, off : off + PHI_DIM] = _build_A() % p
        off_a += J_DIM
        if r["deficit"] > 0:
            for j, col in enumerate(W_FIRST_COLS):
                A_block_aug[off_a + j, off + col] = 1
            off_a += 4

    # Shared summed state.
    A33 = _build_A()
    A_sum_u = np.zeros((J_DIM, Namb), dtype=np.int64)
    A_sum_aug = np.zeros((J_DIM + 4, Namb), dtype=np.int64)
    for bi, (bucket, r) in enumerate(analyses):
        off = bi * PHI_DIM
        A_sum_u[:, off : off + PHI_DIM] = A33 % p
        A_sum_aug[:J_DIM, off : off + PHI_DIM] = A33 % p
        if r["deficit"] > 0:
            for j, col in enumerate(W_FIRST_COLS):
                A_sum_aug[J_DIM + j, off + col] = 1

    def assembly(A_mat):
        A_col = (A_mat @ P_col) % p
        rA = _rank_mod(A_col, p)
        rAO = _rank_mod(np.vstack([A_col, O_col]), p)
        gap = int(rAO - rA)
        rPA = _rank_mod(np.vstack([P_col, A_col]), p)
        gap_PA = int(rPA - rank_P)
        return {
            "rank_A": int(rA), "rank_A_O": int(rAO),
            "gap_A_O": gap, "gap_P_A": gap_PA,
            "witness_exists": bool(gap == 0 or (_kernel_test(A_col, O_col, p)["witness"] is not None)),
        }

    block_u = assembly(A_block_u)
    block_aug = assembly(A_block_aug)
    shared_u = assembly(A_sum_u)
    shared_aug = assembly(A_sum_aug)

    # Merge kernel output image: combined rank over shared 405 output.
    imgs = []
    local_sum = 0
    for bucket, r in analyses:
        if r["deficit"] == 0:
            continue
        AS, BS = r["AS"], r["BS"]
        Ns = _nullspace_rows(AS.T, p)
        out_rows = (Ns @ BS) % p
        rb = _rank_mod(out_rows, p)
        local_sum += rb
        img_basis = _rref_mod(out_rows, p)
        imgs.append(img_basis)
    combined = _rank_mod(np.vstack(imgs), p) if imgs else 0
    return {
        "ambient_blocks": int(nb),
        "ambient_feature_dim": int(Namb),
        "P_source_rows": int(P_rows.shape[0]),
        "raw_phis_total": int(raw_phis_total),
        "gens_total": int(gens_total),
        "P_rank": int(rank_P),
        "S_dim": int(rank_S),
        "im_P_equals_S": bool(im_P_equals_S),
        "P_reg_only_rank": int(rank_P_reg),
        "P_missing_singular_detected": bool(rank_P_reg < rank_S),
        "block_unaugmented": block_u,
        "block_augmented": block_aug,
        "shared_sum_unaugmented": shared_u,
        "shared_sum_augmented": shared_aug,
        "merge_kernel_local_sum": int(local_sum),
        "merge_kernel_combined_rank": int(combined),
        "no_cross_bucket_output_cancellation": bool(combined == local_sum == 16),
    }


def _global_output_from_buckets(buckets, analyses, p):
    total = np.zeros(O_DIM, dtype=np.int64)
    for bucket, r in zip(buckets, analyses):
        for term in bucket["terms"]:
            ph = _phi(term["C"], term["W12"], p)
            total = (total + (r["B"] @ ph)) % p
    return total


# ---------------------------------------------------------------------------
# Controls beyond the candidate's two collapse probes
# ---------------------------------------------------------------------------

def _controls_indep():
    out = {}
    # F3 x/x with zero assigned at 0: values 0,1,1; not linear.
    vals = [0, 0, 1, 1]  # f(0), f(1), f(2), f(1+2)? compute explicitly below
    f3 = [0 if x == 0 else (x * pow(x, -1, 3)) % 3 for x in range(3)]
    f3_nonlinear = bool((f3[1] + f3[2]) % 3 != f3[0])
    out["F3_x_over_x"] = {
        "values_on_0_1_2": f3,
        "nonlinear_additivity_fails": f3_nonlinear,
        "J_collision_1_2": bool(f3[1] == f3[2]),
        "O_distinct_1_2": bool(1 != 2),
    }
    # Z/4 *2 vs identity: J(0)=J(2)=0 but O(0)=0,O(2)=2.
    z4 = [((2 * x) % 4, x % 4) for x in range(4)]
    out["Z4_times_2"] = {
        "values_x0..3": z4,
        "collision_at_0_2": bool(z4[0][0] == z4[2][0]),
        "O_distinct_at_0_2": bool(z4[0][1] != z4[2][1]),
    }
    # Field rank criterion sanity: O factors through J iff ker J subset ker O.
    A = np.array([[1, 0, 1]], dtype=np.int64)  # rank 1 map F_5^3 -> F_5
    B_bad = np.array([[0, 1, 0]], dtype=np.int64)  # not in row(A)
    kt = _kernel_test(A, B_bad, 5)
    out["field_rank_control"] = {
        "consistent_deficit": _kernel_test(A, np.array([[1, 0, 1]], dtype=np.int64), 5)["deficit"],
        "inconsistent_deficit": kt["deficit"],
        "inconsistent_witness": kt["witness"] is not None,
    }
    return out


# ---------------------------------------------------------------------------
# Wren audit: exact 46-lift, local/global ranks, minimality, controls
# ---------------------------------------------------------------------------

def _block_gap_subset(analyses, p):
    """Compute block-separated state / shared 405 output gap for a subset."""
    Dtot = sum(r["AS"].shape[0] for _, r in analyses)
    w_u = sum(r["AS"].shape[1] for _, r in analyses)
    MA = np.zeros((Dtot, w_u), dtype=np.int64)
    MB = np.zeros((Dtot, O_DIM), dtype=np.int64)
    off = col = 0
    for _, r in analyses:
        d, w = r["AS"].shape
        MA[off : off + d, col : col + w] = r["AS"]
        MB[off : off + d, :] = r["BS"]
        off += d; col += w
    rA = _rank_mod(MA, p)
    rAB = _rank_mod(np.hstack([MA, MB]), p)
    return {"buckets": len(analyses), "S_dim": int(Dtot), "rank_A": int(rA),
            "rank_stacked_A_B": int(rAB), "deficit": int(rAB - rA)}


def _load_wren_module(wren_root: Path):
    sys.path[:0] = [
        str(wren_root / "prototypes"), str(wren_root / "scripts"),
        str(wren_root / "artifacts" / "prime-field-formal-source"), str(wren_root / "src"),
    ]
    path = wren_root / "scripts" / "s4_global_jet_sufficiency.py"
    spec = importlib.util.spec_from_file_location("s4_global_jet_sufficiency_cand", path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


def _audit_wren(wren_root: Path, ref_mods, wren_commit: str | None):
    cand_json_path = wren_root / "reports" / "s4-global-jet-sufficiency.json"
    cand_script_path = wren_root / "scripts" / "s4_global_jet_sufficiency.py"
    rep = json.loads(cand_json_path.read_text())
    checks = {}
    checks["script_hash_exact"] = bool(_sha256(cand_script_path) == rep.get("script_sha256"))
    wren_mod = _load_wren_module(wren_root)

    # Independent module-level checks against our implementations.
    checks["build_A_exact"] = bool(np.array_equal(wren_mod.build_A(), _build_A()))
    test_pairs = [(1, [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12]),
                  (0, [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]),
                  (0, [0, 0, 0, 5, 0, 0, 0, 0, 2, 0, 0, 0]),
                  (7, [3, 1, 4, 1, 5, 9, 2, 6, 5, 3, 5, 8])]
    checks["phi_matches_random_and_pure"] = bool(all(
        np.array_equal(wren_mod.phi_from_CW(C, np.array(W, dtype=np.int64) % 19, 19),
                       _phi(C, np.array(W, dtype=np.int64) % 19, 19))
        for C, W in test_pairs
    ))
    wren_controls = wren_mod.run_controls()
    our_controls = _controls_indep()
    checks["controls_F3_Z4_exact"] = bool(
        wren_controls["F3_x_over_x"]["J"] == [1, 1]
        and wren_controls["F3_x_over_x"]["O"] == [1, 2]
        and wren_controls["F3_x_over_x"]["recovery_fails"]
        and wren_controls["Z4_times_2"]["J"] == [0, 0]
        and wren_controls["Z4_times_2"]["O"] == [0, 2]
        and wren_controls["Z4_times_2"]["recovery_fails"]
        and our_controls["F3_x_over_x"]["nonlinear_additivity_fails"]
        and our_controls["Z4_times_2"]["collision_at_0_2"]
        and our_controls["Z4_times_2"]["O_distinct_at_0_2"]
    )

    per_curve = []
    curve_rep_by_name = {c["curve"]["name"]: c for c in rep["curves"]}
    for ci, curve in enumerate(CURVES):
        p = curve["p"]
        buckets, summary, final_output = _extract_buckets_accepted(curve, ref_mods, cutoff=16)
        analyses = [(b, _analyze_bucket_indep(b, p)) for b in buckets]
        global_pao = _global_pao_indep(analyses, p)
        c_rep = curve_rep_by_name.get(curve["name"])
        if c_rep is None:
            per_curve.append({"curve": curve["name"], "missing_from_report": True})
            continue
        # Bucket summary comparisons.
        mask_stats_ok = True
        for m in MASKS:
            ms = c_rep["summary"]["mask_stats"][str(m)]
            if ms["keys"] != summary["mask_stats"][str(m)]["keys"] or \
               ms["final_jets"] != summary["mask_stats"][str(m)]["final_jets"]:
                mask_stats_ok = False
        summary_ok = bool(
            summary["canonical_buckets"] == c_rep["summary"]["canonical_buckets"] == 61
            and summary["singleton_buckets"] == c_rep["summary"]["singleton_buckets"] == 57
            and summary["merge_buckets"] == c_rep["summary"]["merge_buckets"] == 4
            and summary["raw_terms"] == c_rep["summary"]["raw_terms"] == 145
            and summary["final_entries"] == c_rep["summary"]["final_table_entries"] == 50
            and summary["final_jets"] == c_rep["summary"]["final_table_jets"] == 61
            and mask_stats_ok
        )
        # Merge buckets by (mask, final_entry).
        our_merge = {}
        for b, r in analyses:
            if b["term_count"] > 1:
                key = (tuple(b["mask"]), tuple(b["entry"]))
                our_merge[key] = (b, r)
        rep_merge = {}
        for mb in c_rep["merge_buckets"]:
            key = (tuple(mb["mask"]), tuple(mb["final_entry"][2:4]))
            rep_merge[key] = mb
        merge_ok = (len(our_merge) == 4 and len(rep_merge) == 4 and set(our_merge) == set(rep_merge))
        merge_detail = []
        if merge_ok:
            for key, (b, r) in our_merge.items():
                mb = rep_merge[key]
                ok = bool(
                    b["term_count"] == mb["term_count"]
                    and r["meta"]["V_dim"] == mb["V_dim"]
                    and r["meta"]["U_dim"] == mb["U_dim"]
                    and r["meta"]["L_W_dim"] == mb["L_W_dim"]
                    and r["meta"]["Lf_ranks"] == mb["Lf_ranks"]
                    and r["meta"]["S_reg_dim"] == mb["S_reg_dim"] == 10
                    and r["meta"]["S_sing_dim"] == mb["S_sing_dim"] == 8
                    and r["meta"]["S_dim"] == mb["S_dim"] == 18
                    and r["rank_A"] == mb["rank_A"]
                    and r["rank_stacked"] == mb["rank_stacked_A_B"]
                    and r["deficit"] == mb["deficit"] == 4
                    and r["witness_pointwise_checked"]
                    and mb["witness"]["J_zero"] and mb["witness"]["O_nonzero"]
                    and mb["minimal_missing_raw_W"]["greedy_selected_flat_indices"] == [0, 3, 6, 9]
                    and mb["minimal_missing_raw_W"]["augmented_deficit"] == 0
                    and mb["minimal_missing_raw_W"]["drop_any_selected_reopens_deficit"]
                    and r["all4_W_deficit"] == 0
                    and r["leave_one_deficits"] == [1, 1, 1, 1]
                    and r["replaced_by_dependent_combo_deficit"] == 1
                )
                # Independent minimality: 4-coordinate lower bound from deficit 4.
                ok = ok and bool(r["deficit"] == 4 and r["raw_W_rank_on_kernel"] == 4)
                merge_detail.append({"mask": key[0], "entry": key[1], "ok": ok,
                                     "rank_A": r["rank_A"], "rank_stacked": r["rank_stacked"]})
                if not ok:
                    merge_ok = False
        # All 61 bucket deficits / histograms.
        all_defs = [r["deficit"] for _, r in analyses]
        sing_zero = bool(all(r["deficit"] == 0 for b, r in analyses if b["term_count"] == 1))
        per_mask_ok = True
        for m in MASKS:
            sub = [(b, r) for b, r in analyses if tuple(b["mask"]) == m]
            bg = _block_gap_subset(sub, p)
            cm = c_rep["per_mask"][str(m)]["unaugmented"]
            if bg["deficit"] != cm["deficit"] or bg["rank_A"] != cm["rank_A"] or \
               bg["rank_stacked_A_B"] != cm["rank_stacked_A_B"]:
                per_mask_ok = False
        # Global direct-sum and PAO checks.
        g_rep = c_rep["global"]
        g_pao_rep = c_rep["global_PAO"]
        global_ok = bool(
            g_rep["unaugmented"]["buckets"] == 61
            and g_rep["unaugmented"]["S_dim"] == global_pao["S_dim"] == 186
            and g_rep["unaugmented"]["state_width"] == 2013
            and g_rep["unaugmented"]["rank_A"] == global_pao["block_unaugmented"]["rank_A"] == 169
            and g_rep["unaugmented"]["rank_stacked_A_B"] == global_pao["block_unaugmented"]["rank_A_O"] == 185
            and g_rep["unaugmented"]["deficit"] == global_pao["block_unaugmented"]["gap_A_O"] == 16
            and g_rep["augmented"]["state_width"] == 2029
            and g_rep["augmented"]["rank_A"] == global_pao["block_augmented"]["rank_A"] == 185
            and g_rep["augmented"]["rank_stacked_A_B"] == global_pao["block_augmented"]["rank_A_O"] == 185
            and g_rep["augmented"]["deficit"] == 0
        )
        assemblies = g_pao_rep["assemblies"]
        pao_ok = bool(
            g_pao_rep["ambient_blocks"] == 61
            and g_pao_rep["ambient_feature_dim"] == global_pao["ambient_feature_dim"] == 2806
            and g_pao_rep["P_source_rows"] == global_pao["P_source_rows"] == 331
            and g_pao_rep["P_rank"] == global_pao["P_rank"] == 186
            and g_pao_rep["S_dim"] == global_pao["S_dim"] == 186
            and g_pao_rep["im_P_equals_S"] == global_pao["im_P_equals_S"]
            and g_pao_rep["P_negative_control_reg_only_rank"] == global_pao["P_reg_only_rank"] == 154
            and g_pao_rep["P_negative_control_missing_singular_detected"]
            and assemblies["block_61jet_unaugmented"]["gap_A_O"] == global_pao["block_unaugmented"]["gap_A_O"] == 16
            and assemblies["block_61jet_unaugmented"]["gap_P_A"] == 0
            and assemblies["block_61jet_augmented"]["gap_A_O"] == 0
            and assemblies["block_61jet_augmented"]["rank_A"] == 185
            and assemblies["shared_sum_unaugmented"]["gap_A_O"] == global_pao["shared_sum_unaugmented"]["gap_A_O"] == 76
            and assemblies["shared_sum_unaugmented"]["rank_A"] == global_pao["shared_sum_unaugmented"]["rank_A"] == 29
            and assemblies["shared_sum_unaugmented"]["rank_A_O"] == global_pao["shared_sum_unaugmented"]["rank_A_O"] == 105
            and assemblies["shared_sum_augmented"]["gap_A_O"] == global_pao["shared_sum_augmented"]["gap_A_O"] == 72
            and assemblies["shared_sum_augmented"]["rank_A"] == global_pao["shared_sum_augmented"]["rank_A"] == 33
            and g_pao_rep["merge_kernel_output_image_sum_local"] == 16
            and g_pao_rep["merge_kernel_output_image_combined_rank"] == global_pao["merge_kernel_combined_rank"] == 16
            and g_pao_rep["cross_bucket_output_cancellation_block_state"] is False
        )
        # Global output aggregation matches final materialized table.
        bucket_out = _global_output_from_buckets([b for b, _ in analyses], [r for _, r in analyses], p)
        output_ok = bool(np.array_equal(bucket_out % p, final_output % p))
        # p19 exhaustive span check on all 4 merge buckets.
        exhaustive_ok = True
        exhaustive_detail = []
        if p == 19:
            for b, r in analyses:
                if b["term_count"] > 1:
                    ex = _exhaustive_span_p19_indep(b, r["meta"], p)
                    exhaustive_detail.append(ex)
                    if not ex["exact_span_matches"] or ex["exhaustive_rank"] != 18:
                        exhaustive_ok = False
            exhaustive_ok = exhaustive_ok and bool(
                c_rep["exhaustive_p19"]["all_exact_span_match"]
                and c_rep["exhaustive_p19"]["all_pointwise_J_injective"]
            )
        k_ok = bool(
            (c_rep["k_info"].get("k_d124_parity_vs_cf") is True and p <= 313)
            or (p > 313 and c_rep["k_info"].get("k_d124_parity_vs_cf") is None)
        )
        per_curve.append({
            "curve": curve["name"], "summary_ok": summary_ok, "merge_ok": merge_ok,
            "merge_detail": merge_detail, "singleton_zero": sing_zero,
            "all_deficit_hist": {str(d): all_defs.count(d) for d in sorted(set(all_defs))},
            "per_mask_ok": per_mask_ok, "global_ok": global_ok, "pao_ok": pao_ok,
            "output_ok": output_ok, "exhaustive_ok": exhaustive_ok,
            "exhaustive_detail": exhaustive_detail, "k_ok": k_ok,
            "global_pao": global_pao,
        })

    checks["all_curves_summary_exact"] = bool(all(x.get("summary_ok") for x in per_curve))
    checks["all_curves_merge_buckets_exact"] = bool(all(x.get("merge_ok") for x in per_curve))
    checks["all_singleton_deficits_zero"] = bool(all(x.get("singleton_zero") for x in per_curve))
    checks["all_curves_per_mask_exact"] = bool(all(x.get("per_mask_ok") for x in per_curve))
    checks["all_curves_global_rank_exact"] = bool(all(x.get("global_ok") for x in per_curve))
    checks["all_curves_global_PAO_exact"] = bool(all(x.get("pao_ok") for x in per_curve))
    checks["all_curves_output_aggregation_matches_final"] = bool(all(x.get("output_ok") for x in per_curve))
    checks["p19_exhaustive_390963_exact"] = bool(all(x.get("exhaustive_ok") for x in per_curve))
    checks["k_parity_scope_exact"] = bool(all(x.get("k_ok") for x in per_curve))

    return {
        "report": rep,
        "json_sha256": _sha256(cand_json_path),
        "script_sha256": _sha256(cand_script_path),
        "commit": wren_commit,
        "checks": checks,
        "per_curve": per_curve,
        "controls": {"candidate": wren_controls, "independent": our_controls},
    }


# ---------------------------------------------------------------------------
# Brine audit: transposed circuit, adjoint, span, forbidden counters
# ---------------------------------------------------------------------------

def _load_brine_module(brine_root: Path):
    sys.path[:0] = [
        str(brine_root / "prototypes"), str(brine_root / "scripts"),
        str(brine_root / "artifacts" / "prime-field-formal-source"), str(brine_root / "src"),
    ]
    path = brine_root / "scripts" / "s4_transposed_jet_contraction.py"
    spec = importlib.util.spec_from_file_location("s4_transposed_jet_contraction_cand", path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


def _brine_row_key(curve_name, H):
    return (str(curve_name), int(H))


def _brine_deep_adjoint(tj, p, A, B, P, Q, r, H, seed=991827):
    """Rebuild p19 H16 tape, reverse J, and check extra tangent directions."""
    tape, res, final_terms, pairs, bD = tj.build_torus_jets_tape(p, A, B, P, Q, r, H)
    leaf_dim = tj.assign_leaf_offsets(tape, bD)
    J, _adj = tj.reverse_tape(tape, final_terms, list(range(405)), leaf_dim)
    rng = np.random.default_rng(seed)
    active_cols = np.flatnonzero(np.any(J % p != 0, axis=0))
    inactive_cols = np.flatnonzero(~np.any(J % p != 0, axis=0))
    n_active = min(48, active_cols.size)
    n_inactive = min(48, inactive_cols.size)
    X_parts = [rng.integers(0, p, size=(32, leaf_dim), dtype=np.int64)]
    if n_active:
        idx = active_cols[:n_active]
        E = np.zeros((n_active, leaf_dim), dtype=np.int64)
        E[np.arange(n_active), idx] = 1
        X_parts.append(E)
    if n_inactive:
        idx = inactive_cols[:n_inactive]
        E = np.zeros((n_inactive, leaf_dim), dtype=np.int64)
        E[np.arange(n_inactive), idx] = 1
        X_parts.append(E)
    X = np.vstack(X_parts) % p
    Bmat = tj.forward_tangent_tape(tape, final_terms, X)
    pred = (J @ X.T) % p
    mism = int(np.count_nonzero((pred - Bmat) % p))
    return {
        "directions": int(X.shape[0]),
        "scalar_entries": int(Bmat.size),
        "mismatches": mism,
        "active_cols_checked": int(n_active),
        "inactive_cols_checked": int(n_inactive),
        "random_directions": 32,
        "all_exact": bool(mism == 0),
        "J_shape": [int(J.shape[0]), int(J.shape[1])],
        "rank_indep": _rank_mod(J % p, p),
        "J_nnz": int(np.count_nonzero(J % p)),
        "active_cols_total": int(active_cols.size),
        "inactive_cols_zero_in_J": bool(not np.any(J[:, inactive_cols] % p)),
    }


def _audit_brine(brine_root: Path, ref_mods, brine_commit: str, tj=None):
    cand_json_path = brine_root / "reports" / "s4-transposed-jet-contraction.json"
    cand_script_path = brine_root / "scripts" / "s4_transposed_jet_contraction.py"
    rep = json.loads(cand_json_path.read_text())
    checks = {}
    # Accepted reference hashes in this clean archive.
    accepted_ok = True
    for name, want in ACCEPTED_SHA.items():
        candidates = [brine_root / "scripts" / name,
                      brine_root / "artifacts" / "prime-field-formal-source" / name]
        pth = next((x for x in candidates if x.is_file()), None)
        if pth is None or _sha256(pth) != want:
            accepted_ok = False
    checks["accepted_reference_hashes"] = bool(accepted_ok)
    checks["script_hash_exact"] = bool(
        _sha256(cand_script_path) == rep.get("input_sha256", {}).get("scripts/s4_transposed_jet_contraction.py")
    )

    # Structural consistency across all 10 report rows.
    rows = { _brine_row_key(x["curve"], x["H"]): x for x in rep["rows"] }
    expected_keys = {(c["name"], H) for c in CURVES for H in (16, 40)}
    rows_ok = set(rows) == expected_keys and len(rep["rows"]) == 10
    report_row_ok = True
    for (name, H), row in rows.items():
        dim_expected = 4968 if H == 16 else 9288
        rank_expected = 147 if H == 16 else 221
        leaf_expected = 36 if H == 16 else 48
        final_expected = 13 if H == 16 else 37
        pairs_expected = 787 if H == 16 else 3355
        leaf_sum = 8 * sum(int(x["vlen"]) for x in row["leaf_schema"])
        sup = row["support"]
        ok = bool(
            row["terminal_feature_dim"] == dim_expected
            and row["rank"] == rank_expected
            and row["rank_deficiency"] == 405 - rank_expected
            and row["J_shape"] == [405, dim_expected]
            and row["J_row_rank"] == rank_expected
            and row["leaf_raw_terms"] == leaf_expected
            and leaf_sum == dim_expected
            and row["forward_jet_pair_ops"] == pairs_expected
            and row["forward_405_parity_vs_wren"] is True
            and row["forward_405_mismatches"] == 0
            and row["adjoint_checked_entries"] == (63990 if H == 16 else 95985)
            and row["adjoint_mismatches"] == 0
            and row["adjoint_all_exact"] is True
            and row["span_reconstruct_exact"] is True
            and row["negative_corrupt_terminal_feature_detected"] is True
            and sup["active_terminal_features"] == (896 if H == 16 else 3184)
            and sup["final_jet_terms"] == final_expected
            and sup["forward_jet_pair_ops"] == pairs_expected
            and sup["nonzero_jacobian_entries"] == row["J_nnz"]
            and sup["total_jacobian_entries"] == 405 * dim_expected
            and sup["memory_jacobian_bytes"] == 405 * dim_expected * 8
            and sup["dense_K4_full_apply_count"] == 0
            and sup["dense_K8_apply_count"] == 0
            and sup["reverse_new_pair_enumeration"] == 0
            and sup["reverse_row_enumeration_calls"] == 0
            and sup["reverse_orbit_visits"] == 0
            and sup["direct81_calls"] == 0
            and sup["delta_calls"] == 0
            and sup["plane_scan_points"] == 0
            and sup["active_terminal_features"] == sum(sup["active_by_mask"].values())
            and row["terminal_masks"]["all_terminal_mask_points_valid"] is True
        )
        if name == CURVES[-1]["name"]:
            ok = ok and row["direct_ball_81_parity"] is None
        else:
            ok = ok and bool(row["direct_ball_81_parity"]["all_five_channels_81_exact"])
        if not ok:
            report_row_ok = False
    checks["all_report_rows_consistent"] = bool(rows_ok and report_row_ok)

    # Normalization control and p15 fixture fields.
    nc = rep["normalization_control"]
    checks["normalization_control_reported_exact"] = bool(
        nc["all_exact"] and nc["adjoint_mismatches"] == 0
        and nc["negative_corrupt_covector_detected"]
        and set(nc["branches"]) == {"pure", "regular"}
        and nc["has_regular_merge"] and nc["has_cancelled_regular"] and nc["has_pure"]
    )
    p15f = rep["p15_bounded_fixture"]
    checks["p15_bounded_fixture_all_zero_exact"] = bool(
        p15f["all_exact"] and p15f["parity"] == [True] * 6
        and p15f["direct"] == [0] * 6 and p15f["block"] == [0] * 6
    )

    # Replay selected rows in-process and verify independently.
    if tj is None:
        tj = _load_brine_module(brine_root)
    selected = [
        ("canonical_p19_r13", 16),
        ("larger_p37_r31", 16),
        ("p15_p16477_r16693", 16),
        ("canonical_p19_r13", 40),
    ]
    curve_by_name = {c["name"]: c for c in CURVES}
    replayed = []
    replay_ok = True
    for name, H in selected:
        curve = curve_by_name[name]
        p, A, B, P, r, t = curve["p"], curve["A"], curve["B"], tuple(curve["P"]), curve["r"], curve["t"]
        Q = _ec_mul(t, P, p, A)
        res = tj.transposed_jet_contraction(p, A, B, P, Q, r, H, verify_wren_forward=True, seed=20261222)
        row = rows[(name, H)]
        J = res["_J"] % p
        rank_ind = _rank_mod(J, p)
        sup = res["support"]
        ok = bool(
            rank_ind == res["rank"] == row["rank"]
            and J.shape == tuple(row["J_shape"])
            and int(np.count_nonzero(J)) == res["J_nnz"] == row["J_nnz"]
            and res["terminal_feature_dim"] == row["terminal_feature_dim"]
            and res["leaf_raw_terms"] == row["leaf_raw_terms"]
            and res["forward_jet_pair_ops"] == row["forward_jet_pair_ops"]
            and res["forward_405_parity_vs_wren"] is True
            and res["forward_405_mismatches"] == 0
            and res["adjoint_mismatches"] == 0
            and res["adjoint_checked_entries"] == row["adjoint_checked_entries"]
            and res["span_reconstruct_exact"] is True
            and res["terminal_masks"]["all_terminal_mask_points_valid"] is True
            and sup["active_terminal_features"] == row["support"]["active_terminal_features"]
            and sup["final_jet_terms"] == row["support"]["final_jet_terms"]
            and sup["nonzero_jacobian_entries"] == int(np.count_nonzero(J))
            and sup["active_terminal_features"] == sum(sup["active_by_mask"].values())
            and sup["dense_K4_full_apply_count"] == 0
            and sup["dense_K8_apply_count"] == 0
            and sup["reverse_new_pair_enumeration"] == 0
            and sup["reverse_row_enumeration_calls"] == 0
            and sup["reverse_orbit_visits"] == 0
            and sup["direct81_calls"] == 0
            and sup["delta_calls"] == 0
            and sup["plane_scan_points"] == 0
        )
        # Independent row-space rank consistency (note recon_ok alone is tautological).
        basis_rank = _rank_mod(res["_J"] % p, p)
        ok = ok and bool(basis_rank == res["rank"])
        replayed.append({
            "curve": name, "H": H, "ok": ok,
            "rank_indep": int(rank_ind), "J_nnz": int(np.count_nonzero(J)),
            "active": int(sup["active_terminal_features"]),
            "adjoint_checked_entries": int(res["adjoint_checked_entries"]),
            "wall_seconds": float(res["wall_build_seconds"] + res["wall_reverse_seconds"] + res["wall_rank_seconds"] + res["wall_forward_verify_seconds"]),
        })
        if not ok:
            replay_ok = False
    checks["selected_rows_replayed_exact"] = bool(replay_ok)

    # Extended adjoint check on p19 H16 with independently chosen directions.
    p19 = CURVES[0]
    Q19 = _ec_mul(p19["t"], tuple(p19["P"]), p19["p"], p19["A"])
    deep = _brine_deep_adjoint(tj, p19["p"], p19["A"], p19["B"], tuple(p19["P"]), Q19, p19["r"], 16)
    checks["p19_H16_extended_adjoint_exact"] = bool(
        deep["all_exact"] and deep["rank_indep"] == 147 and deep["J_nnz"] == 74968
        and deep["active_cols_total"] == 896 and deep["inactive_cols_zero_in_J"]
    )

    return {
        "report": rep,
        "json_sha256": _sha256(cand_json_path),
        "script_sha256": _sha256(cand_script_path),
        "commit": brine_commit,
        "checks": checks,
        "replayed_rows": replayed,
        "deep_adjoint_p19_H16": deep,
        "row_count": len(rows),
        "selected_replays": [f"{a}@{b}" for a, b in selected],
        "scope_note": "Selected rows replayed independently; all 10 report rows checked structurally. span_reconstruct_exact is an RREF row-space identity, not a derivative or output-reconstruction certificate.",
    }


# ---------------------------------------------------------------------------
# Sable audit: H=4..40 ladder, transposed reconciliation, growth and schedule
# ---------------------------------------------------------------------------

def _slopes(Hs, ys):
    adj = [math.log(ys[i + 1] / ys[i]) / math.log(Hs[i + 1] / Hs[i]) for i in range(len(Hs) - 1)]
    overall = math.log(ys[-1] / ys[0]) / math.log(Hs[-1] / Hs[0])
    lx = np.log(np.asarray(Hs, dtype=float))
    ly = np.log(np.asarray(ys, dtype=float))
    ols = float(np.polyfit(lx, ly, 1)[0])
    return {"adjacent": [float(x) for x in adj], "endpoint_4_40": float(overall),
            "ols_loglog": ols, "strictly_increasing": bool(all(ys[i + 1] > ys[i] for i in range(len(ys) - 1)))}


def _channel_equiv_total(res):
    out = [0] * 5
    total_jets = 0
    for m in MASKS:
        for ent in res[m].values():
            for _, facs in ent["jets"]:
                total_jets += 1
                out[0] += 1
                for c in range(1, 5):
                    if np.any(facs[c - 1][1]):
                        out[c] += 1
    return total_jets, out


def _audit_sable(sable_root: Path, brine_root: Path, ref_mods, tj, sable_commit: str, brine_commit: str):
    cand_json_path = sable_root / "reports" / "s4-jet-support-h-ladder.json"
    cand_tool_path = sable_root / "tooling" / "s4_jet_support_h_ladder.py"
    rep = json.loads(cand_json_path.read_text())
    checks = {}
    # Artifact hashes.
    art = rep.get("artifact_sha256", {})
    art_ok = True
    for key, want in art.items():
        if key == "tool":
            pth = cand_tool_path
        elif key == "transposed_script":
            pth = brine_root / "scripts" / "s4_transposed_jet_contraction.py"
        elif key == "transposed_report_json":
            pth = brine_root / "reports" / "s4-transposed-jet-contraction.json"
        elif key == "advisor_txt":
            pth = sable_root / "reports" / "s4-jet-support-h-ladder-advisor.txt"
        else:
            pth = sable_root / key
            if not pth.is_file() and (brine_root / key).is_file():
                pth = brine_root / key
        if not pth.is_file() or _sha256(pth) != want:
            art_ok = False
    checks["artifact_hashes_exact"] = bool(art_ok)
    checks["transposed_commit_match"] = bool(str(rep.get("transposed_candidate_commit", "")).startswith(brine_commit[:7]))

    cf, jm, jd = ref_mods
    import s4_k4_jet_contraction_fusion as fusion_ref
    p19 = CURVES[0]
    Q19 = _ec_mul(p19["t"], tuple(p19["P"]), p19["p"], p19["A"])
    # Independent p19 forward ladder.
    ladder_keys, ladder_jets, ladder_ce, mask_keys, mask_jets = [], [], [], [], []
    parity_ok = True
    trans_leaf, trans_dim, trans_pairs, trans_final = [], [], [], []
    tf = {}
    for H in H_LADDER:
        # Accepted ead964e/47755f8 recurrence counts for arbitrary H.
        res, fusion_pairs, _fusion_wall = fusion_ref.build_torus_jets(
            p19["p"], p19["A"], p19["B"], tuple(p19["P"]), Q19, p19["r"], H
        )
        gk = sum(len(res[m]) for m in MASKS)
        total_jets, ce = _channel_equiv_total(res)
        ladder_keys.append(gk)
        ladder_jets.append(total_jets)
        ladder_ce.append(sum(ce))
        mask_keys.append(len(res[(0, 0)]))
        mask_jets.append(sum(len(v["jets"]) for v in res[(0, 0)].values()))
        # Accepted direct-ball parity/counts.
        db = jd.direct_ball_jet_81(p19["p"], p19["A"], p19["B"], tuple(p19["P"]), Q19, p19["r"], H)
        if not db["all_five_channels_81_exact"]:
            parity_ok = False
        # Brine tape build counts (pairs, leaf raw/dim, final terms).
        tape, res_t, final_terms, pairs, bD = tj.build_torus_jets_tape(
            p19["p"], p19["A"], p19["B"], tuple(p19["P"]), Q19, p19["r"], H
        )
        leaf_dim = tj.assign_leaf_offsets(tape, bD)
        trans_leaf.append(len(tape.leaf_records))
        trans_dim.append(int(leaf_dim))
        trans_pairs.append(int(pairs))
        trans_final.append(len(final_terms))
        tf[H] = {
            "support_keys": int(db["support_keys"]),
            "jet_terms": int(db["jet_terms"]),
            "jet_pairs": int(db["jet_pairs"]),
            "fp_mul_ops_jet_contraction": int(db["fp_mul_ops_jet_contraction"]),
            "direct_ball_points": int(db["direct_ball_points"]),
            "all_five_channels_81_exact": bool(db["all_five_channels_81_exact"]),
        }
    checks["p19_forward_ladder_independent_exact"] = bool(
        ladder_keys == [18, 29, 50, 70, 85, 107]
        and ladder_jets == [21, 37, 61, 89, 109, 137]
        and ladder_ce == [89, 163, 277, 411, 509, 645]
        and mask_keys == [3, 6, 8, 12, 15, 21]
        and mask_jets == [5, 9, 13, 21, 25, 37]
        and trans_leaf == [18, 27, 36, 36, 48, 48]
        and trans_dim == [648, 1728, 4968, 4968, 9288, 9288]
        and trans_pairs == [65, 266, 787, 1363, 2355, 3355]
        and trans_final == [5, 9, 13, 21, 25, 37]
        and parity_ok
    )
    # Compare p19 parity rows in JSON.
    rep_parity_p19 = rep["parity_all_curves"]["canonical_p19_r13"]
    parity_rows_ok = True
    for i, H in enumerate(H_LADDER):
        row = rep_parity_p19[i]
        if (row["H"] != H or row["support_keys"] != tf[H]["support_keys"]
                or row["jet_terms"] != tf[H]["jet_terms"]
                or row["jet_pairs"] != tf[H]["jet_pairs"]
                or row["fp_mul_ops_jet_contraction"] != tf[H]["fp_mul_ops_jet_contraction"]
                or row["direct_ball_points"] != tf[H]["direct_ball_points"]
                or row["all_five_channels_81_exact"] != tf[H]["all_five_channels_81_exact"]):
            parity_rows_ok = False
    checks["p19_parity_rows_match_report"] = bool(parity_rows_ok)

    # Compare global support series to report.
    inst = rep["instrumented"]
    def col(name):
        return [x[name] for x in inst]
    checks["global_series_match"] = bool(
        col("global_keys") == ladder_keys
        and col("global_jets") == ladder_jets
        and col("global_channel_equiv") == ladder_ce
        and col("mask00_keys") == mask_keys
        and col("mask00_jets") == mask_jets
        and col("generated_pairs") == trans_pairs
    )
    # Compare transposed ladder counts in report at all rungs.
    tp = rep["transposed_p19"]
    trans_rows_ok = True
    for i, H in enumerate(H_LADDER):
        row = tp[i]
        if (row["H"] != H or row["leaf_raw_terms"] != trans_leaf[i]
                or row["terminal_feature_dim"] != trans_dim[i]
                or row["forward_jet_pair_ops"] != trans_pairs[i]
                or row["final_jet_terms"] != trans_final[i]):
            trans_rows_ok = False
    checks["transposed_ladder_counts_match_report"] = bool(trans_rows_ok)

    # Cross-check H16/H40 transposed report against brine report and sable transposed rows.
    brine_rep = json.loads((brine_root / "reports" / "s4-transposed-jet-contraction.json").read_text())
    brine_rows = {(x["curve"], x["H"]): x for x in brine_rep["rows"]}
    trans_h_ok = True
    for i, H in enumerate(H_LADDER):
        row = tp[i]
        if H in (16, 40):
            br = brine_rows[("canonical_p19_r13", H)]
            if (row["J_nnz"] != br["J_nnz"] or row["rank"] != br["rank"]
                    or row["active_terminal_features"] != br["support"]["active_terminal_features"]
                    or row["leaf_raw_terms"] != br["leaf_raw_terms"]
                    or row["terminal_feature_dim"] != br["terminal_feature_dim"]
                    or row["forward_jet_pair_ops"] != br["forward_jet_pair_ops"]
                    or row["final_jet_terms"] != br["support"]["final_jet_terms"]):
                trans_h_ok = False
    checks["H16_H40_reconciles_brine_report"] = bool(trans_h_ok)

    # Growth slopes.
    series = {
        "global_keys": ladder_keys, "global_jets": ladder_jets,
        "global_channel_equiv": ladder_ce, "mask00_keys": mask_keys,
        "mask00_jets": mask_jets, "generated_pairs": trans_pairs,
    }
    slopes_ok = True
    for k, ys in series.items():
        ours = _slopes(H_LADDER, ys)
        rep_s = rep["growth"].get(k)
        if rep_s is None:
            slopes_ok = False
            continue
        if (rep_s["strictly_increasing"] != ours["strictly_increasing"]
                or abs(rep_s["endpoint_4_40"] - ours["endpoint_4_40"]) > 1e-12
                or abs(rep_s["ols_loglog"] - ours["ols_loglog"]) > 1e-12
                or any(abs(a - b) > 1e-12 for a, b in zip(rep_s["adjacent"], ours["adjacent"]))):
            slopes_ok = False
    checks["growth_slopes_match"] = bool(slopes_ok)

    # Formal schedule arithmetic and diagnostic projections.
    fs = {c["name"]: c for c in rep["formal_schedule"]}
    p15c = fs["p15"]
    b256 = fs["256-bit"]
    H_p15 = 4 * p15c["m"] * p15c["d"] * (p15c["M0prime"] ** 2)
    H_256 = 4 * b256["m"] * b256["d"] * (b256["M0prime"] ** 2)
    formal_ok = bool(
        p15c["p"] == 16477 and p15c["r"] == 16693
        and p15c["H_from_4mdM0sq"] == H_p15 == 125829120
        and abs(p15c["log2_H"] - math.log2(H_p15)) < 1e-9
        and abs(p15c["sqrt_r"] - math.sqrt(16693)) < 1e-9
        and abs(p15c["log2_sqrt_r"] - math.log2(math.sqrt(16693))) < 1e-9
        and b256["m"] == 67 and b256["d"] == 6
        and b256["M0prime"] == 2 ** 47
        and b256["r_approx"] == 2 ** 128
        and b256["H_from_4mdM0sq"] == H_256
        and abs(b256["log2_H"] - math.log2(H_256)) < 1e-9
        and b256["sqrt_r"] == 2.0 ** 64
        and abs(b256["log2_sqrt_r"] - 64.0) < 1e-9
    )
    checks["formal_schedule_arithmetic_exact"] = bool(formal_ok)

    # Diagnostic projections (using endpoint slopes and series[0]).
    alpha_j = _slopes(H_LADDER, ladder_jets)["endpoint_4_40"]
    alpha_k = _slopes(H_LADDER, ladder_keys)["endpoint_4_40"]
    alpha_p = _slopes(H_LADDER, trans_pairs)["endpoint_4_40"]
    proj = rep["diagnostic_projection"]
    proj_ok = True
    for name, Hval, sqrt_r_val in [("p15", H_p15, math.sqrt(16693)), ("256-bit", H_256, 2.0 ** 64)]:
        ratio = Hval / H_LADDER[0]
        exp_j = ladder_jets[0] * ratio ** alpha_j
        exp_k = ladder_keys[0] * ratio ** alpha_k
        exp_p = trans_pairs[0] * ratio ** alpha_p
        row = proj[name]
        if (abs(row["H"] - Hval) > 0.5 or abs(row["sqrt_r"] - sqrt_r_val) / max(1.0, sqrt_r_val) > 1e-9
                or abs(row["global_jets_projection"] - exp_j) / max(1.0, exp_j) > 1e-9
                or abs(row["global_keys_projection"] - exp_k) / max(1.0, exp_k) > 1e-9
                or abs(row["generated_pairs_projection"] - exp_p) / max(1.0, exp_p) > 1e-9
                or abs(row["global_jets_projection_over_sqrt_r"] - exp_j / sqrt_r_val) / max(1.0, exp_j / sqrt_r_val) > 1e-9):
            proj_ok = False
    checks["diagnostic_projection_arithmetic_exact"] = bool(proj_ok)

    # Stop rule / plateau facts.
    leaf_plateaus = [(tp[i]["H"], tp[i + 1]["H"], tp[i]["leaf_raw_terms"], tp[i + 1]["leaf_raw_terms"]) for i in range(5)]
    expected_plateaus = [(16, 24, 36, 36), (32, 40, 48, 48)]
    checks["leaf_plateaus_and_active_growth_exact"] = bool(
        [(a, b, c, d) for a, b, c, d in leaf_plateaus if c == d] == expected_plateaus
        and all(ladder_keys[i + 1] > ladder_keys[i] for i in range(5))
        and all(ladder_jets[i + 1] > ladder_jets[i] for i in range(5))
        and all(trans_pairs[i + 1] > trans_pairs[i] for i in range(5))
        and rep["stop_rule"]["no_plateau_through_H40"] is True
        and rep["stop_rule"]["active_J_support_no_plateau"] is True
        and rep["stop_rule"]["first_plateau_success"] is True
    )
    # Growth against target H=125,829,120: diagnostic projections exceed sqrt_r hugely.
    checks["p15_256_projection_exceeds_sqrt_r_diagnostic"] = bool(
        proj["p15"]["global_jets_projection_over_sqrt_r"] > 1e5
        and proj["256-bit"]["global_jets_projection_over_sqrt_r"] > 1e6
    )

    return {
        "report": rep,
        "json_sha256": _sha256(cand_json_path),
        "tool_sha256": _sha256(cand_tool_path),
        "commit": sable_commit,
        "checks": checks,
        "independent_ladder": {
            "H": H_LADDER, "global_keys": ladder_keys, "global_jets": ladder_jets,
            "global_channel_equiv": ladder_ce, "mask00_keys": mask_keys,
            "mask00_jets": mask_jets, "transposed_leaf_raw_terms": trans_leaf,
            "transposed_feature_dim": trans_dim, "transposed_pairs": trans_pairs,
            "transposed_final_terms": trans_final,
        },
        "scope_note": "p19 H=4..40 independently regenerated via accepted 47755f8/6837dcc and brine tape builder; H16/H40 transposed rows reconciled against independently replayed brine rows; all six curves' report parity/counts compared structurally, not all re-run.",
    }


# ---------------------------------------------------------------------------
# Aggregation and receipt
# ---------------------------------------------------------------------------

def _render_md(out):
    lines = [
        "# Independent audit: global jet sufficiency, transposed contraction, H ladder",
        "",
        f"- **Task:** `s4-global-jet-sufficiency-verify`",
        f"- **Status:** {out['status']}",
        f"- **Verified:** {out['verified']}",
        f"- **Narrowed / qualified:** {out['narrowed']}",
        "",
        "## 1. Global jet sufficiency (Wren d98a5b7)",
        "",
        f"- Commit `{out['wren']['commit']}`; JSON SHA-256 `{out['wren']['json_sha256']}`, script `{out['wren']['script_sha256']}`.",
        f"- Checks: `{json.dumps(out['wren']['checks'])}`",
        "",
        "| curve | buckets (sing/merge) | S_dim | block rankA | block rank[A;O] | block gap | aug gap | shared-sum rankA | shared-sum gap | P rank |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for x in out["wren"]["per_curve"]:
        g = x.get("global_pao")
        if not g:
            continue
        lines.append(
            f"| {x['curve']} | 61 (57/4) | {g['S_dim']} | {g['block_unaugmented']['rank_A']} | "
            f"{g['block_unaugmented']['rank_A_O']} | {g['block_unaugmented']['gap_A_O']} | "
            f"{g['block_augmented']['gap_A_O']} | {g['shared_sum_unaugmented']['rank_A']} | "
            f"{g['shared_sum_unaugmented']['gap_A_O']} | {g['P_rank']} |"
        )
    lines += [
        "",
        "- Independent p19 `phi` exhaustive slices: 390,963 points per merge bucket, exhaustive S rank 18 = structured rank 18; 57 singleton buckets deficit 0; 4 merge buckets deficit 4 each; minimal W[0,3,6,9] closes deficit, leave-one-out/retain-two/dependent-replacement deficiencies 1/2/1.",
        "- Global PAO: ambient 61x46=2806, P sources 331 (145 raw lifts + 186 generators), rank P = 186 = S_dim; regular-only control rank 154 detects missing singular branch. Block-separated state + shared 405 output gap 16 -> 0; shared state sum gap 76 -> 72 (cross-bucket cancellation counterexample). No output cancellation in block state: merge kernel image local sum 16 = combined rank 16.",
        "",
        "## 2. Transposed jet contraction (Brine fc9d8c5)",
        "",
        f"- Commit `{out['brine']['commit']}`; JSON SHA-256 `{out['brine']['json_sha256']}`, script `{out['brine']['script_sha256']}`.",
        f"- Checks: `{json.dumps(out['brine']['checks'])}`",
        f"- Selected replays: {out['brine']['selected_replays']}; all 10 report rows structurally checked.",
        f"- Replayed ranks: " + ", ".join(
            f"{r['curve']}@{r['H']}: rank={r['rank_indep']}, nnz={r['J_nnz']}, active={r['active']}"
            for r in out["brine"]["replayed_rows"]
        ),
        f"- Extended p19 H16 adjoint: {out['brine']['deep_adjoint_p19_H16']['directions']} directions, "
        f"{out['brine']['deep_adjoint_p19_H16']['scalar_entries']} scalar entries, mismatches "
        f"{out['brine']['deep_adjoint_p19_H16']['mismatches']}; active cols checked "
        f"{out['brine']['deep_adjoint_p19_H16']['active_cols_checked']}, inactive "
        f"{out['brine']['deep_adjoint_p19_H16']['inactive_cols_checked']}.",
        "- Report rows: H16/H40 rank 147/221 (<405), J shapes 405x4968 / 405x9288, J_nnz per curve, active features 896/3184, final terms 13/37, pairs 787/3355, adjoint entries 63,990/95,985 zero mismatch, forbidden counters zero, direct ball 81 exact p19..p313 (p15 n/a). `span_reconstruct_exact` is an RREF row-space identity only.",
        "",
        "## 3. Support H ladder (Sable 9e292a6)",
        "",
        f"- Commit `{out['sable']['commit']}`; JSON SHA-256 `{out['sable']['json_sha256']}`, tool `{out['sable']['tool_sha256']}`.",
        f"- Checks: `{json.dumps(out['sable']['checks'])}`",
        f"- Independent p19 ladder: `{json.dumps(out['sable']['independent_ladder'])}`",
        "- p19 H=4..40 forward counts/parity regenerated via accepted 47755f8/6837dcc; H16/H40 transposed rows reconciled against replayed brine rows; formal p15 H=125,829,120 and 256-bit H=2^104.651 arithmetic exact; diagnostic endpoint projections verified; leaf dimension plateaus at H16->24/H32->40 while active support rises; no plateau through H=40; T(H)=o(sqrt r) Blocked.",
        "",
        "## 4. Controls, advisor, receipt",
        "",
        f"- Independent controls: `{json.dumps(out['controls'])[:400]}`",
        f"- Advisor: `{out['advisor']['evidence']}` SHA-256 `{out['advisor']['sha256']}`, session `{out['advisor']['session_id']}`, model `{out['advisor']['model']}`, provider `{out['advisor']['provider']}`, clean scratch `{out['advisor']['scratch']}`.",
        f"- Formal-results preservation: `{out['formal_results_sha256']}`",
        f"- Input hashes: `{json.dumps(out['input_integrity'])}`",
        f"- Wall `{out['resource']['wall_seconds']} s`; peak RSS `{out['resource']['peak_rss_kib']}` KiB; all checks `{out['all_ok']}`.",
    ]
    return "\n".join(lines) + "\n"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--wren-root", required=True)
    ap.add_argument("--brine-root", required=True)
    ap.add_argument("--sable-root", required=True)
    ap.add_argument("--write-json", default=None)
    ap.add_argument("--write-md", default=None)
    args = ap.parse_args()
    started = time.perf_counter()
    wren_root = Path(args.wren_root).resolve()
    brine_root = Path(args.brine_root).resolve()
    sable_root = Path(args.sable_root).resolve()

    ref_mods = _load_ref_modules(brine_root)
    tj = _load_brine_module(brine_root)

    wren_res = _audit_wren(wren_root, ref_mods, WREN_COMMIT)
    brine_res = _audit_brine(brine_root, ref_mods, BRINE_COMMIT, tj=tj)
    sable_res = _audit_sable(sable_root, brine_root, ref_mods, tj, SABLE_COMMIT, BRINE_COMMIT)
    controls = _controls_indep()

    # Aggregate check map.
    checks = {}
    for prefix, d in (("wren", wren_res["checks"]), ("brine", brine_res["checks"]), ("sable", sable_res["checks"])):
        for k, v in d.items():
            checks[f"{prefix}:{k}"] = bool(v)
    all_ok = all(checks.values())

    # Inputs/integrity.
    formal_path = brine_root / "artifacts" / "prime-field-formal-source" / "formal-results.txt"
    formal_sha = _sha256(formal_path) if formal_path.is_file() else None
    input_integrity = {
        "wren_commit": wren_res["commit"],
        "brine_commit": brine_res["commit"],
        "sable_commit": sable_res["commit"],
        "wren_json": wren_res["json_sha256"],
        "wren_script": wren_res["script_sha256"],
        "brine_json": brine_res["json_sha256"],
        "brine_script": brine_res["script_sha256"],
        "sable_json": sable_res["json_sha256"],
        "sable_tool": sable_res["tool_sha256"],
        "verifier_script": _sha256(Path(__file__)),
        "advisor_file": _sha256(ROOT / "reports" / "s4_global_jet_sufficiency_verify_advisor.txt")
        if (ROOT / "reports" / "s4_global_jet_sufficiency_verify_advisor.txt").is_file() else None,
    }

    advisor_out = ROOT / "reports" / "s4_global_jet_sufficiency_verify_advisor.txt"
    advisor_prompt = ROOT / "reports" / "s4_global_jet_sufficiency_verify_advisor_prompt.txt"
    advisor = {
        "evidence": "reports/s4_global_jet_sufficiency_verify_advisor.txt",
        "sha256": _sha256(advisor_out) if advisor_out.is_file() else None,
        "prompt_sha256": _sha256(advisor_prompt) if advisor_prompt.is_file() else None,
        "session_id": "01a29cc4-5ea3-73c1-ae54-6797f18514e7",
        "model": "gpt-6.3-astra",
        "provider": "openai",
        "transport": "codex_exec_clean_scratch",
        "scratch": "/tmp/astra-global-jet-verify.SyxByQ",
        "advice": [
            "Field theorem: D J = O iff ker J subset ker O iff rank[J;O]=rank J; obstruction dim = rank[J;O]-rank J = dim O(ker J). Over Z/4 use Smith normal form / module conditions, not field rank.",
            "Lift phi and restrict to exact S=span phi(V); prove soundness (generators in S) and completeness (every branch output in span). Under rank-one/direct-sum hypotheses, at most 18 lifted generators per bucket suffice (regular t=1,2 and u basis; singular 2 per factor).",
            "Deficit 4 implies any scalar augmentation needs >=4 coordinates; W[0,3,6,9] attains it. Negative controls: leave-one-out, dependent replacement, retain two, or explicit X with JX=0, LX=I4, rank(OX)=4.",
            "Global decoder requires P:T->>S with ker P subset ker A subset ker O; local decoders do not imply global compatibility (cross-bucket cancellation example). Test assembled [P;A;O].",
            "RREF row membership for J is largely internal; rank 147/221 means linearized output relations 258/184, not unrecoverable outputs. Adjoint tested 158/237 directions; remaining independent directions 4810/9051. Need extend directions or independent reverse pass.",
            "Support: leaf-dimension plateau does not imply active support plateau; finite rungs do not establish asymptotic growth; factored circuits can have exponential support with small carry circuit.",
        ],
        "resolution": (
            "Independently rebuilt 46-feature lift, exact structured span generators, all 61 buckets and 5 global PAO assemblies on p19..p15; "
            "verified merge deficits, minimality controls and explicit witnesses; exhasutively enumerated p19 390,963 slices per merge bucket; "
            "replayed selected brine rows and extended p19 H16 adjoint with independently chosen directions; regenerated p19 H=4..40 ladder and formal schedule; recorded scope limits."
        ),
    }

    narrowed = (
        "Wren: exact 4-coordinate local minimal sufficiency on each tested lifted bucket span (deficit 4 each, 16 total); p19 exhaustive span check exact. "
        "Global block-separated 61-jet state with shared 405 output has gap 16 -> 0 after 16 raw-W coordinates and no output cancellation (kernel image rank 16 = local sum); "
        "shared state summation has gap 76 -> 72, an explicit cross-bucket cancellation counterexample. P uses generated lifted span S=span phi(V_b); equality with the exact circuit-reachable raw set is not separately proved (V_b is the span of raw bucket terms). "
        "P overlay: all 61 buckets exact on p19..p15 with fast sparse K; p15 cf-K parity skipped because r^2 arrays too large. "
        "Brine: rank J=147/221 < 405; all 405 rows lie in RREF row space (internal consistency); span_reconstruct_exact does not prove output reconstruction. "
        "Adjoint verified by candidate on 158/237 directions (63,990/95,985 scalar entries); our extended p19 H16 check covers 128 directions (32 random, 48 active unit, 48 inactive unit; 51,840 scalar entries) with 0 mismatches, not all 4,968 columns. "
        "Selected brine rows replayed (p19 H16/H40, p37 H16, p15 H16); other rows structurally checked from committed report. "
        "Sable: p19 H=4..40 independently regenerated; other five curves' parity compared structurally from report; H16/H40 transposed reconciled; finite rungs establish no asymptotic law and T(H)=o(N^{1/2}) remains Blocked. "
        "Note: 'p15' is prime p=16477/r=16693, not a field F_15. No 100x, sub-r2, Lp, rho or 256-bit claim."
    )

    verified = (
        "Wren d98a5b7: all 61 buckets on p19..p15 exact (57 singleton deficit 0, 4 merge deficit 4 each); p19 exhaustive 390,963-point slices rank 18; "
        "explicit Jv=0/Ov!=0 witnesses; W[0,3,6,9] augmentation closes deficit; leave-one-out/dependent/two-coordinate negative controls 1/1/2; "
        "global P/A/O rankP=186=S, imP=S, block gap 16->0, shared-sum gap 76->72, no block output cancellation (16=16). "
        "Brine fc9d8c5: selected row replays exact, 10/10 report rows consistent, ranks 147/221, J shapes/nnz/active counters exact, 405 forward parity true, normalization control exact, forbidden counters zero, extended p19 H16 adjoint 128 directions (32 random, 48 active unit, 48 inactive unit; 51,840 entries) 0 mismatches. "
        "Sable 9e292a6: p19 H=4..40 ladder counts/parity exact, global keys 18..107, jets 21..137, pairs 65..3355, active 216..3184, leaf dimension plateaus H16->24/H32->40, no active plateau, formal arithmetic/projections exact."
    )

    status = (
        "Verified: local minimal 4-coordinate lift sufficiency and exact global block-PAO ranks on p19..p15; "
        "Brine fc9d8c5 transposed reverse-mode selected replays + extended adjoint exact; Sable 9e292a6 H=4..40 ladder exact. "
        "No 100x/sub-r2/Lp/rho/256-bit claim."
    )

    wall = time.perf_counter() - started
    out = {
        "gate": "s4-global-jet-sufficiency-verify",
        "status": status,
        "verified": verified,
        "narrowed": narrowed,
        "all_ok": bool(all_ok),
        "checks": checks,
        "wren": wren_res,
        "brine": brine_res,
        "sable": sable_res,
        "controls": controls,
        "advisor": advisor,
        "input_integrity": input_integrity,
        "formal_results_sha256": formal_sha,
        "command": (
            "OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 "
            "python scripts/s4_global_jet_sufficiency_verify.py --wren-root <d98a5b7> "
            "--brine-root <fc9d8c5> --sable-root <9e292a6> "
            "--write-json reports/s4-global-jet-sufficiency-verify.json "
            "--write-md reports/s4-global-jet-sufficiency-verify.md"
        ),
        "environment": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "platform": platform.platform(),
        },
        "seed": "fixed candidates; extended adjoint seed 991827",
        "resource": {"wall_seconds": round(wall, 3), "peak_rss_kib": int(_peak_rss_kib())},
        "hashes": {
            "wren_json": wren_res["json_sha256"],
            "brine_json": brine_res["json_sha256"],
            "sable_json": sable_res["json_sha256"],
            "advisor": advisor["sha256"],
            "md": None,
        },
    }

    if args.write_md:
        md_path = Path(args.write_md)
        md_text = _render_md(out)
        md_path.write_text(md_text)
        out["hashes"]["md"] = hashlib.sha256(md_path.read_bytes()).hexdigest()
    if args.write_json:
        Path(args.write_json).write_text(json.dumps(_norm(out), indent=2) + "\n")

    print(json.dumps({
        "all_ok": out["all_ok"],
        "checks": out["checks"],
        "peak_rss_kib": out["resource"]["peak_rss_kib"],
        "wall_seconds": out["resource"]["wall_seconds"],
    }, indent=1))
    if not out["all_ok"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
